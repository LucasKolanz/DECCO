"""Compare CPU integration throughput in two committed DECCO revisions."""
import argparse
import csv
import datetime
import json
import math
import os
from pathlib import Path
import platform
import shutil
import statistics
import subprocess
import tempfile

import numpy as np
from run_verification_jobs import physical_cpus

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
REFERENCE = "a80e68cdd729ad377738b0f3cca3f6635c68c21e"
FLAGS = "-std=c++17 -O2 -fopenmp"
MODELS = ("linear_vdw", "welded_vdw", "quartz", "carbon", "linear_none", "welded_none")


def git(*args):
    return subprocess.check_output(["git", *args], cwd=ROOT, text=True).strip()


def export(root, revision):
    root.mkdir()
    archive = root / "source.zip"
    git("archive", "--format=zip", "-o", str(archive), revision, "Collider", "data",
        "utilities", "default_files", "timing")
    shutil.unpack_archive(archive, root)
    headers = Path("external/json/single_include")
    shutil.copytree(ROOT / headers, root / headers)


def build(root, compiler, jobs, old):
    src = root / "Collider"
    for name in ("integration_probe.cpp", "probe.mk"):
        shutil.copy2(HERE / "benchmarks" / name, src / name)
    subprocess.run(["make", "-s", "-C", str(src), "-f", "makefile", "-f", "probe.mk",
                    f"-j{jobs}", "probe", "OBJDIR=benchobj", "HDF5_TEST=0",
                    f"CXX={compiler}", f"CXXFLAGS={FLAGS}",
                    "PROBE_FLAGS=" + ("-DDECCO_REFERENCE" if old else "")], check=True)
    return src / "probe"


def cpu_order():
    allowed = os.sched_getaffinity(0)
    cpus = physical_cpus(allowed)
    # Fill one socket before crossing to the next on dual-socket machines.
    packages = {}
    for block in Path("/proc/cpuinfo").read_text().split("\n\n"):
        info = dict(line.split(":", 1) for line in block.splitlines() if ":" in line)
        info = {k.strip(): v.strip() for k, v in info.items()}
        if "processor" in info:
            packages[int(info["processor"])] = int(info.get("physical id", 0))
    return sorted(cpus, key=lambda c: (packages.get(c, 0), c))


def pair_counts(model, n):
    visits = n * (n - 1) // 2
    eligible = (n // 2)**2 if model.startswith("welded") else visits
    return visits, eligible


def sample(exe, model, n, steps, cpus, output):
    env = os.environ.copy()
    for key in ("GOMP_CPU_AFFINITY", "KMP_AFFINITY"):
        env.pop(key, None)
    env.update(OMP_NUM_THREADS=str(len(cpus)), OMP_DYNAMIC="FALSE", OMP_PROC_BIND="close",
               OMP_PLACES=",".join("{" + str(c) + "}" for c in cpus))
    output.unlink(missing_ok=True)
    subprocess.run(["taskset", "-c", ",".join(map(str, cpus)), str(exe), model,
                    str(n), str(steps), str(len(cpus)), str(output)], check=True, env=env)
    with output.open() as stream:
        elapsed = float(stream.readline())
        state = np.loadtxt(stream)
    if (not math.isfinite(elapsed) or elapsed <= 0 or state.shape != (n, 9)
            or not np.isfinite(state).all()):
        raise ValueError(f"Invalid sample for {model} N={n} from {exe}")
    return elapsed, state


def validate(actual, reference):
    # Compare like quantities in cgs. Small transverse components can be near zero.
    for offset, field in enumerate(("position", "velocity", "spin")):
        section = slice(3 * offset, 3 * offset + 3)
        expected = reference[:, section]
        scale = np.abs(expected).max()
        delta = np.abs(actual[:, section] - expected).max()
        if delta > 1e-7 * scale:
            raise ValueError(f"{field} mismatch: max delta {delta:g}, scale {scale:g}")


def summarize(model, n, steps, threads, times, single):
    visits, eligible = pair_counts(model, n)
    medians = {key: statistics.median(values) for key, values in times.items()}
    for revision, seconds in medians.items():
        if threads == 1:
            single[revision] = seconds
        speedup = single[revision] / seconds
        yield dict(model=model, particles=n, threads=threads, revision=revision,
                   steps=steps, median_seconds=seconds,
                   mad_seconds=statistics.median(abs(t-seconds) for t in times[revision]),
                   steps_per_s=steps/seconds, pair_visits_per_s=steps*visits/seconds,
                   eligible_pairs_per_s=steps*eligible/seconds, thread_speedup=speedup,
                   efficiency_pct=100*speedup/threads,
                   refactor_speedup=(medians["reference"]/seconds
                                     if revision == "candidate" and "reference" in times else ""))


def matrix(exes, sizes, threads, repeats, budget, cpus, folder, scratch):
    with (folder / "samples.csv").open("x", newline="") as raw, \
         (folder / "summary.csv").open("x", newline="") as summary:
        log = csv.writer(raw)
        log.writerow(["model", "particles", "threads", "revision", "repeat", "steps", "seconds"])
        writer = None
        for n in sizes:
            steps = min(10000, max(20, math.ceil(budget / (n*(n-1)//2))))
            for model in MODELS:
                versions = ["candidate"] if model.endswith("_none") else ["reference", "candidate"]
                single = {}
                reference = None
                for t in ([1] if model in ("quartz", "carbon") else threads):
                    times = {key: [] for key in versions}
                    print(f"N={n} {model} T={t}  ", end="", flush=True)
                    for i in range(repeats):
                        # Alternate order to reduce systematic frequency and warm-cache bias.
                        for key in (versions if i % 2 == 0 else versions[::-1]):
                            seconds, state = sample(exes[key], model, n, steps, cpus[:t], scratch)
                            if reference is None:
                                reference = state
                            validate(state, reference)
                            times[key].append(seconds)
                            log.writerow([model, n, t, key, i+1, steps, seconds])
                            raw.flush()
                    for row in summarize(model, n, steps, t, times, single):
                        if writer is None:
                            writer = csv.DictWriter(summary, fieldnames=list(row))
                            writer.writeheader()
                        writer.writerow(row)
                        summary.flush()
                        print(f"{row['revision']} {row['median_seconds']:.5f}s  ", end="")
                        if row["refactor_speedup"] != "":
                            print(f"{row['refactor_speedup']:.2f}x", end="")
                    print(flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidate", default="HEAD", help="Committed revision to benchmark")
    parser.add_argument("--sizes", type=int, nargs="+", default=[30, 300, 1000])
    parser.add_argument("--threads", type=int, nargs="+", help="OpenMP team sizes (always includes 1)")
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--pair-budget", type=int, default=4000000,
                        help="Approximate pair visits per sample, clamped to 20..10000 steps")
    parser.add_argument("-j", type=int, default=4, help="Parallel compilation jobs only")
    parser.add_argument("--output", type=Path, help="New results directory")
    args = parser.parse_args()
    if any(n < 4 or n % 2 or n > 46340 for n in args.sizes):
        parser.error("Use even particle counts from 4 through 46340")
    if min(args.j, args.repeats, args.pair_budget) < 1:
        parser.error("Jobs, repetitions and pair budget must be positive")
    cpus = cpu_order()
    requested = args.threads or [t for t in (1, 2, 4, 8, 14, 28) if t <= len(cpus)]
    threads = sorted({1, *requested})
    if threads[0] < 1 or threads[-1] > len(cpus):
        parser.error(f"Expected 1..{len(cpus)} threads on this CPU allocation")
    sizes = sorted(set(args.sizes))
    compiler = os.getenv("CXX", "g++")
    candidate = git("rev-parse", "--verify", "--end-of-options", args.candidate + "^{commit}")
    git("cat-file", "-e", REFERENCE + "^{commit}")
    now = datetime.datetime.now(datetime.timezone.utc)
    folder = args.output or Path(now.strftime("decco-benchmark-%Y%m%dT%H%M%SZ"))
    folder.mkdir(parents=True, exist_ok=False)
    metadata = dict(reference=REFERENCE, candidate=candidate, cpu_ids=cpus[:threads[-1]],
                    cpu=next((line.split(":", 1)[1].strip() for line in
                              Path("/proc/cpuinfo").read_text().splitlines()
                              if line.startswith("model name")), platform.machine()),
                    platform=platform.platform(), started=now.isoformat(), flags=FLAGS,
                    compiler=subprocess.check_output([compiler, "--version"], text=True).splitlines()[0],
                    sizes=sizes, threads=threads, repeats=args.repeats, pair_budget=args.pair_budget,
                    warmup_steps=4, complete=False)
    info = folder / "run.json"
    info.write_text(json.dumps(metadata, indent=2) + "\n")
    print(f"Output {folder.resolve()}\nReference {REFERENCE}\nCandidate {candidate}", flush=True)
    print(f"CPU IDs {cpus[:threads[-1]]}, thread counts {threads}", flush=True)
    with tempfile.TemporaryDirectory(prefix="decco-bench-") as tmp:
        exes = {}
        for name, revision in (("reference", REFERENCE), ("candidate", candidate)):
            print(f"Building {name}", flush=True)
            root = Path(tmp) / name
            export(root, revision)
            exes[name] = build(root, compiler, args.j, name == "reference")
        matrix(exes, sizes, threads, args.repeats, args.pair_budget, cpus, folder, Path(tmp)/"state")
    metadata["complete"] = True
    info.write_text(json.dumps(metadata, indent=2) + "\n")
    print(f"Results saved in {folder.resolve()}")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.CalledProcessError) as exc:
        raise SystemExit(f"Benchmark failed: {exc}")
