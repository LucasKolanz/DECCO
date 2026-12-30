"""Compare two completed run_tests.sh attempts. Exit 1 on a mismatch."""
import argparse
import csv
import json
import subprocess
from pathlib import Path

import numpy as np
from verification_physics_plots import stage_indices, stage_constants, v2_reader

import validation_plots
from verification_jobs import comparable_settings
from quick_jkr import JKR_CASES, QUICK_DURATION, QUICK_SIZE, check_contact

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


def validate_quick_case(folder):
    n = 2 * QUICK_SIZE
    if not (folder / "timing.txt").is_file() or stage_indices(folder) != [n]:
        raise ValueError(f"Missing or incomplete quick JKR stage in {folder}")
    constants, states, energy, steps = read_stage(folder, n)
    try:
        first, closest = check_contact(constants, states, energy[:, 0], steps)
    except ValueError as error:
        raise ValueError(f"{folder}: {error}") from error
    print(f"{folder.parent.name}/{folder.name} — first saved cross-aggregate overlap at step {steps[first]}, "
          f"t={energy[first, 0]:.6g} s, minimum surface gap={closest:.6g} cm")


def validate_quick_attempt(jobs, attempt):
    for case in JKR_CASES:
        validate_quick_case(jobs / f"jkrCollisionVerification_{attempt}" / case)


def geometry(constants, states):
    """Mass-weighted radius of gyration of centers, outer radius and overlap count."""
    radii, masses = constants[:, 0], constants[:, 1]
    if np.any(radii <= 0) or np.any(masses <= 0):
        raise ValueError("Invalid particle radius or mass")
    pos = states[:, :, :3]
    center = np.average(pos, axis=1, weights=masses)
    distances = np.linalg.norm(pos - center[:, None, :], axis=2)
    gyration = np.sqrt(np.average(distances**2, axis=1, weights=masses))
    outer = np.max(distances + radii, axis=1)
    # Count geometric overlaps once per pair. Adhesive forces may persist beyond overlap.
    overlaps = np.zeros(len(states), dtype=int)
    for i in range(len(radii) - 1):
        separation = np.linalg.norm(pos[:, i+1:] - pos[:, i:i+1], axis=2)
        overlaps += np.count_nonzero(separation < radii[i] + radii[i+1:], axis=1)
    if not np.isfinite(gyration).all() or not np.isfinite(outer).all():
        raise ValueError("Nonfinite aggregate geometry")
    return gyration, outer, overlaps


def restart_rng(folder, stage, frames, last_step):
    """Read the v2 output boundary and serialized engine from a completed stage."""
    if not (folder / f"{stage}_checkpoint.txt").is_file():
        raise ValueError(f"Missing completion marker in {folder}")
    with (folder / f"{stage}_restart.csv").open() as stream:
        if not stream.readline().startswith(("DECCO_RESTART_V1,", "DECCO_RESTART_V2,")):
            raise ValueError("Unknown restart format")
        boundary = stream.readline().strip().split(",")
        if (len(boundary) != 6 or boundary[0] != "output" or
                int(boundary[1]) != frames or int(boundary[2]) != last_step):
            raise ValueError(f"Restart boundary differs from trajectory in {folder}")
        for line in stream:
            if line.startswith("rng,") and line[4:].strip():
                return line[4:].strip()
    raise ValueError(f"Missing random engine state in {folder}")


def compare_stage(left, right, n, rtol, atol, time_rtol, allow_final, check_restart=False):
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
    if check_restart:
        if steps[0] is None or other[0] is None:
            raise ValueError("Expected v2 trajectories for both attempts")
        if restart_rng(left, n, len(e), steps[-1]) != restart_rng(right, n, len(f), other[-1]):
            raise ValueError("Saved random engine states differ")
    result = []
    curves = {}
    for name, a, b in zip(METRICS + ["gyration_radius", "outer_radius", "overlap_count"],
            [*c.T, x[:,:,:3], x[:,:,7:10], x[:,:,3:6], x[:,:,10], *e[:,1:].T, e[:,0], *geometry(c, x)],
            [*d.T, y[:,:,:3], y[:,:,7:10], y[:,:,3:6], y[:,:,10], *f[:,1:].T, f[:,0], *geometry(d, y)]):
        if name in ("radius", "mass", "inertia"):
            a, b = a[None, :], b[None, :]
        a, b = a[:count], b[:count]
        error = np.abs(a-b)
        scale = np.maximum(np.abs(a), np.abs(b))
        relative = np.divide(error, scale, out=np.zeros_like(error, dtype=float), where=scale > 0)
        limit = atol + rtol*scale
        if name in ("group", "overlap_count"):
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


# Only allow omissions from the candidate when crossing the Step 35.4 cleanup.
RETIRED_35_4 = frozenset({
    "KEfactor", "MPInodes", "Y", "cone", "output_prefix", "project_path",
    "radiiFraction", "sigma", "y0Rot", "y1Rot", "z0Rot", "z1Rot",
})


def aggregate_path(root, name):
    """Identify a verification fixture without accessing the original machine."""
    if not isinstance(root, str) or not isinstance(name, str):
        return None
    directory, path = Path(root), Path(name)
    if not directory.is_absolute() or ".." in directory.parts or ".." in path.parts:
        return None
    try:
        return path.relative_to(directory / "testData")
    except ValueError:
        return None


def input_differences(baseline, candidate, allow_retired=False):
    baseline = comparable_settings(baseline)
    candidate = comparable_settings(candidate)
    roots = [config.pop("data_directory", None) for config in (baseline, candidate)]
    for key in ("projectileName", "targetName"):
        if baseline.get(key) == candidate.get(key):
            continue
        left = aggregate_path(roots[0], baseline.get(key))
        right = aggregate_path(roots[1], candidate.get(key))
        if left is not None and left == right:
            # Only the machine-specific prefix changed. Keep external paths strict.
            del baseline[key], candidate[key]
    # Historical verification reports only. Keep job generation and resume
    # checks strict, and never ignore a real difference in either model.
    keys = {"contactModel", "attractionModel"}
    if (keys.isdisjoint(baseline) and keys <= candidate.keys()
            and "JKR" in baseline and "JKR" not in candidate):
        old = str(baseline["JKR"]).lower()
        if old in ("true", "false"):
            del baseline["JKR"]
            baseline["contactModel"] = "wada" if old == "true" else "linearHysteretic"
            baseline["attractionModel"] = "none" if old == "true" else "vdw"
    omitted = (baseline.keys() - candidate.keys()) & RETIRED_35_4 if allow_retired else set()
    differences = sorted(k for k in (baseline.keys() | candidate.keys()) - omitted
                         if k not in baseline or k not in candidate or baseline[k] != candidate[k])
    return differences, sorted(omitted)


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
    cli.add_argument("--allow-retired-inputs", action="store_true",
                     help="Allow Step 35.4 keys present only in the older baseline")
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
        suites["jkrCollisionVerification"] = JKR_CASES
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
                    both_v2 = all(config.get("dataSchema") == "v2" for config in configs)
                    for key in ("output_folder","note","dataFormat","dataSchema","outputBufferFrames","project_directory"):
                        for config in configs:
                            config.pop(key, None)
                    keys, omitted = input_differences(configs[0], configs[1], args.allow_retired_inputs)
                    if omitted:
                        print(f"{label} — allowed retired baseline keys {omitted}")
                    if keys:
                        raise ValueError(f"Different inputs {keys}")
                    a, b = map(stage_indices, folders)
                    if (suite == "jkrCollisionVerification" and 2 * QUICK_SIZE in a
                            and configs[0].get("simTimeSeconds") == QUICK_DURATION):
                        for folder in folders:
                            validate_quick_case(folder)
                    if a != b:
                        raise ValueError(f"Different stage lists {a} vs {b}")
                except (OSError, ValueError, KeyError, IndexError) as exc:
                    failures.append(f"{label} — {exc}")
                    continue
                for n in a:
                    try:
                        rows, times, curves, extra = compare_stage(*folders, n, args.rtol, args.atol,
                                                                  args.time_rtol, args.allow_v2_final,
                                                                  check_restart=both_v2)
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
