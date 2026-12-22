"""Compare two completed run_tests.sh attempts. Exit 1 on a mismatch."""
import argparse
import csv
import json
import subprocess
from pathlib import Path

import numpy as np
from verification_physics_plots import stage_indices, stage_constants, v2_reader

import validation_plots
SUITES = {
    "weldCollisionVerification": [""],
    "collisionVerification": ["head_on", "off_axis"],
    "growthVerification": ["BPCA", "BCCA"],
    "recordingVerification": ["particles_dense", "particles_sparse", "welded_dense", "welded_sparse"],
}
METRICS = ["radius", "mass", "inertia", "position", "velocity", "spin", "group",
           "PE", "KE", "total", "momentum", "angular_momentum", "time"]


def read_stage(folder, n):
    modern = v2_reader.find(folder, n)
    constants = stage_constants(folder, n)
    if modern:
        energy = v2_reader.energy(modern)
        steps = [step for step, _, _ in v2_reader._energies(modern)]
        rows = v2_reader.rows(modern, check_energy=True)
    else:
        energy = np.loadtxt(folder / f"{n}_energy.csv", delimiter=",", skiprows=1, ndmin=2)
        steps = [None] * len(energy)
        rows = np.loadtxt(folder / f"{n}_simData.csv", delimiter=",", skiprows=1, ndmin=2)
    n = len(constants)
    states = np.stack(list(rows))
    if (constants.shape != (n, 3) or states.shape != (len(energy), 11*n)
            or energy.shape[1] != 6 or len(energy) < 2):
        raise ValueError("Incomplete or inconsistent particle and energy tables")
    if not all(np.isfinite(a).all() for a in (constants, states, energy)):
        raise ValueError("Nonfinite data")
    if np.any(np.diff(energy[:, 0]) <= 0):
        raise ValueError("Saved times must increase")
    return constants, states.reshape(-1, n, 11), energy, steps


def compare_stage(left, right, n, rtol, atol, time_rtol, allow_final):
    c, x, e, steps = read_stage(left, n)
    d, y, f, other = read_stage(right, n)
    if c.shape != d.shape:
        raise ValueError("Particle counts differ")
    count = min(len(e), len(f))
    extra = abs(len(e)-len(f))
    longer, shorter = (steps, other) if len(e) > len(f) else (other, steps)
    if extra and not (allow_final and extra == 1 and longer[0] is not None and shorter[0] is None):
        raise ValueError(f"Saved frame counts differ ({len(e)} vs {len(f)})")
    if steps[0] is not None and other[0] is not None and steps != other:
        raise ValueError("Saved integration steps differ")
    result = []
    curves = {}
    for name, a, b in zip(METRICS,
            [*c.T, x[:,:,:3], x[:,:,7:10], x[:,:,3:6], x[:,:,10], *e[:,1:].T, e[:,0]],
            [*d.T, y[:,:,:3], y[:,:,7:10], y[:,:,3:6], y[:,:,10], *f[:,1:].T, f[:,0]]):
        if name in ("radius", "mass", "inertia"):
            a, b = a[None, :], b[None, :]
        a, b = a[:count], b[:count]
        error = np.abs(a-b)
        scale = np.maximum(np.abs(a), np.abs(b))
        relative = np.divide(error, scale, out=np.zeros_like(error), where=scale > 0)
        limit = atol + rtol*scale
        if name == "group":
            limit = 0
        if name == "time":
            limit = time_rtol*scale
        bad = np.flatnonzero((error > limit).reshape(len(a), -1).any(axis=1))
        i = int(bad[0]) if len(bad) else None
        result.append([name, float(error.max()), float(relative.max()), i,
                       (steps[i] if steps[i] is not None else other[i]) if i is not None else None,
                       e[i,0] if i is not None else None])
        if len(a) == count:
            curves[name] = relative.reshape(count, -1).max(axis=1)
    return result, e[:count,0], curves, extra


def plot(path, times, curves):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 1, figsize=(9, 6), sharex=True, constrained_layout=True)
    for ax, names in zip(axes, [METRICS[3:7], METRICS[7:]]):
        for name, style in zip(names, ["-", "--", "-.", ":", "o-", "x--"]):
            ax.plot(times, curves[name], style, markersize=3, label=name)
        ax.set_yscale("symlog", linthresh=1e-15)
        ax.set_ylabel("Max relative error")
        ax.legend(fontsize=8, ncol=3)
    axes[-1].set_xlabel("Baseline time (s)")
    fig.suptitle(path.stem)
    fig.savefig(path, dpi=160)
    plt.close(fig)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("baseline", type=int)
    cli.add_argument("candidate", type=int)
    cli.add_argument("--data-dir", type=Path)
    cli.add_argument("--output", type=Path)
    cli.add_argument("--rtol", type=float, default=1e-10)
    cli.add_argument("--atol", type=float, default=0.)
    cli.add_argument("--time-rtol", type=float, default=1e-8)
    cli.add_argument("--allow-v2-final", action="store_true",
                     help="Allow one additional trailing v2 save against legacy")
    cli.add_argument("--skip-jkr", action="store_true",
                     help="Exclude JKR cases from comparisons and validation plots")
    cli.add_argument("--no-plots", action="store_true")
    args = cli.parse_args()
    if args.baseline == args.candidate:
        cli.error("Choose two distinct attempts")
    for value in (args.rtol, args.atol, args.time_rtol):
        if not np.isfinite(value) or value < 0:
            cli.error("Tolerances must be finite and nonnegative")
    jobs = validation_plots.test_jobs(args.data_dir)
    out = args.output or jobs / f"comparison_{args.baseline}_{args.candidate}"
    out.mkdir(parents=True, exist_ok=True)
    suites = dict(SUITES)
    attempts = (args.baseline, args.candidate)
    if args.skip_jkr:
        print("Skipping JKR comparisons and validation plots (--skip-jkr).")
    elif any((jobs/f"jkrCollisionVerification_{i}").exists() for i in attempts):
        suites["jkrCollisionVerification"] = ["quartz_particles", "amorphousCarbon_particles"]
    failures = []
    checked = 0
    with (out/"errors.csv").open("w", newline="") as stream:
        report = csv.writer(stream)
        report.writerow(["case","stage","field","max_abs","max_rel","first_frame","step","baseline_time_s"])
        for suite, cases in suites.items():
            for case in cases:
                label = f"{suite}/{case}".rstrip("/")
                folders = [jobs/f"{suite}_{i}"/case for i in attempts]
                try:
                    for folder in folders:
                        if not (folder/"timing.txt").is_file():
                            raise ValueError(f"Missing or incomplete job {folder}")
                    configs = [json.loads((folder/"input.json").read_text()) for folder in folders]
                    for key in ("output_folder","note","dataFormat","dataSchema","project_directory","data_directory"):
                        for config in configs:
                            config.pop(key, None)
                    keys = sorted(k for k in configs[0].keys() | configs[1].keys()
                                  if k not in configs[0] or k not in configs[1] or configs[0][k] != configs[1][k])
                    if keys:
                        raise ValueError(f"Different inputs {keys}")
                    a, b = map(stage_indices, folders)
                    if a != b:
                        raise ValueError(f"Different stage lists {a} vs {b}")
                except (OSError, ValueError, KeyError) as exc:
                    failures.append(f"{label} — {exc}")
                    continue
                for n in a:
                    try:
                        rows, times, curves, extra = compare_stage(*folders, n, args.rtol, args.atol,
                                                                  args.time_rtol, args.allow_v2_final)
                        report.writerows([label, n, *row] for row in rows)
                        checked += 1
                        if not args.no_plots:
                            plot(out/f"{suite}_{case}_{n}.png", times, curves)
                        bad = [row for row in rows if row[3] is not None]
                        if bad:
                            field, _, _, index, step, time = min(bad, key=lambda r: r[3])
                            where = f"step {step}" if step is not None else f"saved frame {index}"
                            failures.append(f"{label} stage={n} — {field} at {where}, t={time:.12g} s")
                        else:
                            suffix = " (extra final v2 frame excluded)" if extra else ""
                            print(f"PASS {label} stage={n}, {len(times)} frames{suffix}")
                    except (OSError, ValueError, KeyError, IndexError) as exc:
                        failures.append(f"{label} stage={n} — {exc}")
    if checked and not args.no_plots:
        try:
            validation_plots.generate(jobs, args.candidate, out, skip_jkr=args.skip_jkr)
        except (OSError, subprocess.CalledProcessError) as exc:
            failures.append(f"Candidate validation plots — {exc}")
    (out/"failures.txt").write_text("".join(line+"\n" for line in failures))
    for failure in failures:
        print("FAIL", failure)
    print(f"{checked} stages compared, {len(failures)} failures. Reports in {out}")
    return int(bool(failures) or not checked)


if __name__ == "__main__":
    raise SystemExit(main())
