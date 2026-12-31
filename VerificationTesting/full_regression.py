"""Run the full legacy and v2 suites and compare both against trusted attempts."""
import argparse
import json
import math
import os
import shutil
import tempfile
from pathlib import Path
import subprocess
import sys

import compare_attempts as compare
from quick_jkr import JKR_CASES
from validation_plots import test_jobs

HERE = Path(__file__).resolve().parent
JKR = "jkrCollisionVerification"
GROWTH = {"BPCA": list(range(3, 9)), "BCCA": [4, 8]}


def cases(jobs, attempt, schema):
    suites = dict(compare.SUITES)
    if schema == "v2":
        suites[JKR] = JKR_CASES
    for suite, names in suites.items():
        for name in names:
            yield jobs / f"{suite}_{attempt}" / name, name, suite


def validate_case(folder, name, suite, schema):
    if not (folder / "timing.txt").is_file():
        raise ValueError("missing timing.txt")
    config = json.loads((folder / "input.json").read_text())
    if not isinstance(config, dict) or config.get("dataSchema", "legacy") != schema:
        raise ValueError(f"expected {schema} inputs")
    growth = suite == "growthVerification"
    expected = GROWTH[name] if growth else [30]
    duration = 2.5e-4 if growth else 8e-5
    if config.get("simTimeSeconds") != duration:
        raise ValueError(f"expected duration {duration} s")
    old = str(config.get("JKR", "false")).lower() == "true"
    pair = (config.get("contactModel", "wada" if old else "linearHysteretic"),
            config.get("attractionModel", "none" if old else "vdw"))
    if pair != (("wada", "none") if suite == JKR else ("linearHysteretic", "vdw")):
        raise ValueError(f"unexpected model pair {pair}")
    if suite == JKR and config.get("material") != name.split("_")[0]:
        raise ValueError("wrong JKR material")
    stages = compare.stage_indices(folder)
    if stages != expected:
        raise ValueError(f"expected stages {expected}, found {stages}")
    for n in stages:
        if not (folder / f"{n}_checkpoint.txt").is_file():
            raise ValueError(f"missing stage {n} checkpoint")
        constants, _, energy, steps = compare.read_stage(folder, n)
        if len(constants) != n or (steps[0] is not None) != (schema == "v2"):
            raise ValueError(f"wrong particle count or format at stage {n}")
        minimum = 11 if name.endswith("_sparse") else 51
        if len(energy) < minimum:
            raise ValueError(f"stage {n} has only {len(energy)} frames, expected at least {minimum}")
        if energy[0, 0] != 0 or not math.isclose(energy[-1, 0], duration, rel_tol=1e-3):
            raise ValueError(f"stage {n} ends at {energy[-1, 0]} s, expected {duration} s from time zero")
        if schema == "v2":
            compare.restart_rng(folder, n, len(energy), steps[-1])
    return len(stages)


def validate(jobs, attempt, schema):
    count = 0
    for folder, name, suite in cases(jobs, attempt, schema):
        try:
            count += validate_case(folder, name, suite, schema)
        except (OSError, ValueError, IndexError, KeyError, RuntimeError) as exc:
            raise ValueError(f"{folder}: {exc}") from exc
    print(f"Ready: {schema} attempt {attempt}, {count} stages", flush=True)


def inventory(jobs):
    ids = set()
    for suite in (*compare.SUITES, JKR):
        for path in jobs.glob(suite + "_*"):
            suffix = path.name.rsplit("_", 1)[-1]
            if suffix.isdecimal():
                ids.add(int(suffix))
    return sorted(ids)


def comparisons(legacy_base, v2_base, legacy, v2):
    return [(legacy_base, legacy, ["--skip-jkr"]),
            (v2_base, v2, []),
            (legacy, v2, ["--skip-jkr", "--allow-v2-final"])]


REFERENCE = "a80e68cdd729ad377738b0f3cca3f6635c68c21e"


def run_suite(root, executable, jobs, schema, attempt, count, env=None):
    cmd = [sys.executable, str(root / "VerificationTesting/run_verification_jobs.py"),
           "--data-dir", str(jobs.parent), "-j", str(count), "--attempt-id", str(attempt),
           "--data-schema", schema, "--include-jkr" if schema == "v2" else "--skip-jkr"]
    if executable:
        cmd.extend(["--executable", str(executable)])
    subprocess.run(cmd, check=True, env=env)
    validate(jobs, attempt, schema)


def build_candidate(count):
    obj = "objs/full-regression"
    exe = obj + "/Collider.x"
    subprocess.run(["make", "-C", str(HERE.parent / "Collider"), f"-j{min(count, 8)}",
                    "HDF5_TEST=0", f"OBJDIR={obj}", f"EXEC={exe}", "all"], check=True)
    return HERE.parent / "Collider" / exe


def build_reference(root, count):
    # Use the original generators too. They write the old JKR boolean.
    archive = root / "reference.zip"
    subprocess.run(["git", "archive", "--format=zip", "-o", str(archive), REFERENCE],
                   cwd=HERE.parent, check=True)
    shutil.unpack_archive(archive, root)
    headers = Path("external/json/single_include")
    shutil.copytree(HERE.parent / headers, root / headers)
    subprocess.run(["make", "-C", str(root / "Collider"), f"-j{min(count, 8)}",
                    "HDF5_TEST=0", "all"], check=True)
    return root / "Collider/Collider.x"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path)
    parser.add_argument("--list", action="store_true", help="Inspect existing attempts without launching jobs")
    parser.add_argument("--fresh-baselines", action="store_true",
                        help="Build the corrected pre-refactor revision and run both baselines")
    parser.add_argument("--legacy-baseline", type=int)
    parser.add_argument("--v2-baseline", type=int)
    parser.add_argument("--legacy-id", type=int)
    parser.add_argument("--v2-id", type=int)
    parser.add_argument("-j", "--jobs", default="all")
    parser.add_argument("--executable", type=Path)
    parser.add_argument("--compare-only", action="store_true")
    parser.add_argument("--no-plots", action="store_true")
    args = parser.parse_args()
    jobs = test_jobs(args.data_dir).resolve()
    if not jobs.is_dir() and not args.fresh_baselines:
        parser.error(f"Missing {jobs}")
    used = inventory(jobs)
    if args.list:
        for attempt in used:
            try:
                path = jobs / f"weldCollisionVerification_{attempt}" / "input.json"
                config = json.loads(path.read_text())
                if not isinstance(config, dict) or config.get("dataSchema", "legacy") not in ("legacy", "v2"):
                    raise ValueError(f"Invalid schema in {path}")
                validate(jobs, attempt, config.get("dataSchema", "legacy"))
            except (ValueError, OSError) as exc:
                print(f"Unavailable {attempt}: {exc}")
        return
    from run_verification_jobs import physical_cpus
    if args.fresh_baselines:
        if args.compare_only or args.legacy_baseline is not None or args.v2_baseline is not None:
            parser.error("--fresh-baselines creates both references and cannot reuse attempts")
        args.legacy_baseline = max(used, default=0) + 1
        args.v2_baseline = args.legacy_baseline + 1
        used.extend([args.legacy_baseline, args.v2_baseline])
    elif args.legacy_baseline is None or args.v2_baseline is None:
        parser.error("Choose --legacy-baseline and --v2-baseline or use --fresh-baselines")
    if args.compare_only and (args.legacy_id is None or args.v2_id is None):
        parser.error("--compare-only requires --legacy-id and --v2-id")
    legacy = args.legacy_id if args.legacy_id is not None else max(used, default=0) + 1
    v2 = args.v2_id if args.v2_id is not None else max([legacy, *used]) + 1
    if len({args.legacy_baseline, args.v2_baseline, legacy, v2}) != 4:
        parser.error("Use four distinct attempt IDs")
    if not args.compare_only and {legacy, v2}.intersection(used):
        parser.error("Candidate IDs already exist. Choose fresh IDs or use --compare-only")
    print(f"Baseline IDs: legacy {args.legacy_baseline}, v2 {args.v2_baseline}", flush=True)
    print(f"Candidate IDs: legacy {legacy}, v2 {v2}", flush=True)
    if not args.fresh_baselines:
        validate(jobs, args.legacy_baseline, "legacy")
        validate(jobs, args.v2_baseline, "v2")
    if not args.compare_only:
        cores = len(physical_cpus(os.sched_getaffinity(0)))
        count = cores if args.jobs == "all" else int(args.jobs)
        if not 1 <= count <= cores:
            parser.error(f"Choose 1 to {cores} jobs or all")
        for i in (0, 1):
            source = jobs.parent / f"testData/lognorm_{i}/N_300/T_1000"
            for name in ("15_simData.csv", "15_constants.csv", "input.json"):
                path = source / name
                if not path.is_file() or not path.stat().st_size:
                    raise ValueError(f"Missing or empty collision input {path}")
        if args.executable is None:
            args.executable = build_candidate(count)
        if not args.executable.is_file() or not os.access(args.executable, os.X_OK):
            raise ValueError(f"Invalid executable {args.executable}")
    if args.fresh_baselines:
        with tempfile.TemporaryDirectory(prefix="decco-reference-") as tmp:
            root = Path(tmp)
            exe = build_reference(root, count)
            env = os.environ.copy()
            env.pop("DECCO_DEFAULT_INPUT", None)
            run_suite(root, exe, jobs, "legacy", args.legacy_baseline, count, env)
            run_suite(root, exe, jobs, "v2", args.v2_baseline, count, env)
    for schema, attempt in (("legacy", legacy), ("v2", v2)):
        if args.compare_only:
            validate(jobs, attempt, schema)
        else:
            run_suite(HERE.parent, args.executable, jobs, schema, attempt, count)
    common = ["--data-dir", str(jobs.parent)]
    failures = []
    for left, right, opts in comparisons(args.legacy_baseline, args.v2_baseline, legacy, v2):
        cmd = [sys.executable, str(HERE / "compare_attempts.py"), str(left), str(right), *common, *opts]
        if args.no_plots or left == legacy:
            cmd.append("--no-plots")
        if subprocess.run(cmd).returncode:
            failures.append(f"{left} vs {right}")
    if failures:
        raise ValueError("Failed comparisons: " + ", ".join(failures))
    print("PASS full physics regression (15 legacy, 17 v2, 15 cross-schema stages)")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        raise SystemExit(f"Regression failed: {error}")
