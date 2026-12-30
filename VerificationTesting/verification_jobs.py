"""Shared preparation/launch code for the additional verification simulations.

Preparation is the default; only --run starts simulations or submits Slurm jobs.
No third-party Python packages are required.
"""

import argparse
import json
import math
import os
from pathlib import Path
import shlex
import shutil
import subprocess

PROJECT = Path(__file__).resolve().parent.parent


def positive_int(value):
    value = int(value)
    if value <= 0:
        raise argparse.ArgumentTypeError("must be positive")
    return value


def positive_float(value):
    value = float(value)
    if not math.isfinite(value) or value <= 0:
        raise argparse.ArgumentTypeError("must be finite and positive")
    return value


def parser(description):
    result = argparse.ArgumentParser(description=description)
    result.add_argument("-r", "--run", action="store_true",
                        help="Run locally or submit with sbatch; otherwise only prepare jobs.")
    result.add_argument("-c", "--compute", choices=("local", "slurm"), default="local")
    result.add_argument("-aid", "--attempt-id", type=int, default=0)
    result.add_argument("-th", "--num-threads", type=positive_int, default=1)
    result.add_argument("-n", "--num-writes", type=positive_int, default=50,
                        help="Requested output intervals (actual writes depend on dt rounding).")
    result.add_argument("-t", "--tot-time", type=positive_float, default=8e-5,
                        help="Duration in seconds, per collision for growth runs.")
    result.add_argument("--data-schema", choices=("legacy", "v2"), default="legacy")
    result.add_argument("--data-format", choices=("csv", "h5"), default="csv",
                        help="HDF5 requires v2 and an HDF5-enabled executable.")
    result.add_argument("--seed", type=int, default=101)
    result.add_argument("--speed", type=positive_float, default=5.0, help="Relative speed in cm/s.")
    result.add_argument("--data-dir", type=Path,
                        help="Override data_directory from default_input.json.")
    result.add_argument("--executable", type=Path,
                        help="Copy this existing Collider.x instead of running make.")
    result.add_argument("--slurm-setup", type=Path,
                        help="Shell file with site-specific module loads/environment setup.")
    result.add_argument("--partition", help="Optional Slurm partition.")
    result.add_argument("--account", help="Optional Slurm account.")
    result.add_argument("--job-list", type=Path, help="With --run --compute local, append prepared jobs to this JSONL queue instead of launching.")
    return result


def collision_arguments(result):
    result.add_argument("-N", "--N-collide", type=positive_int, default=15)
    result.add_argument("--projectile", type=Path, help="Override projectile trajectory.")
    result.add_argument("--target", type=Path, help="Override target trajectory.")


def default_settings():
    """Use the same defaults override as Collider, without copying documentation into jobs."""
    path = os.environ.get("DECCO_DEFAULT_INPUT") or PROJECT / "default_files/default_input.json"
    with Path(path).open() as stream:
        config = json.load(stream)
    return {k: v for k, v in config.items() if not k.startswith("_")}


def comparable_settings(config):
    """Recover the implicit settings of verification jobs generated before Step 35.5."""
    # Frozen historical values, independent of the current defaults file.
    settings = {"lnSigma": 0.2, "maxConnectedFails": 10}
    settings.update((k, v) for k, v in config.items() if not k.startswith("_"))
    return settings


def base_input(args):
    config = default_settings()
    root = (args.data_dir or Path(config["data_directory"])).expanduser().resolve()
    schema = getattr(args, "data_schema", "legacy")
    fmt = getattr(args, "data_format", "csv")
    if fmt == "h5" and schema != "v2":
        raise ValueError("Verification plots require --data-schema v2 for HDF5 output")
    config.update(
        data_directory=str(root) + "/", project_directory=str(PROJECT) + "/",
        seed=args.seed, OMPthreads=args.num_threads,
        dataSchema=schema, dataFormat=fmt, contactModel="linearHysteretic",
        attractionModel="vdw", weld="false", dynamicTime=False,
        simTimeSeconds=args.tot_time, timeResolution=args.tot_time / args.num_writes,
        v_custom=str(args.speed), temp=-1, eta=-1, dt=-1, kin=-1, kout=-1,
        steps=0, skip=0, simTimeElapsed=0, relaxIndex=-1,
        projectileName="", targetName="", radiiDistribution="constant",
    )
    return config


def collision_input(args):
    config = base_input(args)
    data = Path(config["data_directory"]) / "testData"
    projectile = args.projectile or data / f"lognorm_0/N_300/T_1000/{args.N_collide}_simData.csv"
    target = args.target or data / f"lognorm_1/N_300/T_1000/{args.N_collide}_simData.csv"
    config.update(simType="collider", impactParameter=0.5,
                  projectileName=str(projectile.expanduser().resolve()),
                  targetName=str(target.expanduser().resolve()))
    return config


def missing_inputs(config):
    required = []
    for key in ("projectileName", "targetName"):
        if not config[key]:
            continue
        path = Path(config[key])
        index, _, suffix = path.name.partition("_")
        if not index.isdigit() or suffix not in ("simData.csv", "trajectory.csv", "data.h5"):
            raise ValueError(f"{key} must be a DECCO trajectory: {path}")
        required.extend((path, path.parent / "input.json"))
        if suffix != "data.h5":
            companion = "particles.csv" if suffix == "trajectory.csv" else "constants.csv"
            required.append(path.with_name(f"{index}_{companion}"))
    return sorted({str(path) for path in required if not path.is_file()})


def prepare_jobs(args, suite, cases, checks):
    """cases is a mapping from case name to its complete DECCO input dictionary."""
    if args.job_list and (not args.run or args.compute != "local"):
        raise ValueError("--job-list requires --run --compute local")
    missing = sorted({path for config in cases.values() for path in missing_inputs(config)})
    if missing:
        message = "Missing collision inputs; supply --projectile/--target or --data-dir:\n  " + "\n  ".join(missing)
        if args.run:
            raise ValueError(message)
        print("TODO: " + message)
    setup = args.slurm_setup.expanduser().resolve() if args.slurm_setup else None
    if setup and not setup.is_file():
        raise ValueError(f"Missing Slurm setup file: {setup}")
    for value in (args.partition, args.account):
        if value and any(character.isspace() for character in value):
            raise ValueError("Slurm partition/account must not contain whitespace")

    jobs = []
    for name, original in cases.items():
        config = dict(original)
        folder = Path(config["data_directory"]) / "testJobs" / f"{suite}_{args.attempt_id}" / name
        config["output_folder"] = str(folder) + "/"
        config["note"] = f"Verification: {suite}/{name}; seed={args.seed}"
        if folder.exists():
            input_path = folder / "input.json"
            existing = json.loads(input_path.read_text()) if input_path.is_file() else {}
            existing.setdefault("dataSchema", "legacy")
            # Older jobs used immediate v2 saves. Their completed output remains usable.
            if "outputBufferFrames" in config:
                existing.setdefault("outputBufferFrames", config["outputBufferFrames"])
            if comparable_settings(existing) != comparable_settings(config):
                raise ValueError(f"Existing job has different inputs: {folder}; use a new --attempt-id")
            if (folder / "timing.txt").exists() or (folder / "submitted_job_id.txt").exists():
                print(f"Skipping completed/submitted job: {folder}")
                continue
            if any(any(folder.glob(pattern)) for pattern in ("*_simData.csv", "*_trajectory.csv", "*_data.h5")) or (folder / "sim_errors.txt").exists():
                raise ValueError(f"Existing partial run: {folder}; use a new --attempt-id")
        jobs.append((name, folder, config))
    if not jobs:
        return

    executable = args.executable
    if executable is None:
        subprocess.run(["make", "-C", str(PROJECT / "Collider")], check=True)
        executable = PROJECT / "Collider/Collider.x"
    executable = executable.expanduser().resolve()
    if not executable.is_file() or not os.access(executable, os.X_OK):
        raise ValueError(f"Not an executable file: {executable}")

    # Prepare the entire matrix before starting any jobs.
    for name, folder, config in jobs:
        folder.mkdir(parents=True, exist_ok=True)
        (folder / "input.json").write_text(json.dumps(config, indent=4) + "\n")
        (folder / "verification.json").write_text(json.dumps({
            "suite": suite, "case": name, "checks_to_implement": checks,
            "physics_validation": "pending; successful execution alone is not a pass",
        }, indent=4) + "\n")
        shutil.copy2(executable, folder / "Collider.x")
        script = ["#!/bin/bash", f"#SBATCH --job-name={suite}_{args.attempt_id}_{name}",
                  "#SBATCH --nodes=1", "#SBATCH --ntasks=1",
                  f"#SBATCH --cpus-per-task={args.num_threads}"]
        if args.partition:
            script.append(f"#SBATCH --partition={args.partition}")
        if args.account:
            script.append(f"#SBATCH --account={args.account}")
        script += ["set -euo pipefail", f"cd {shlex.quote(str(folder))}",
                   f"export OMP_NUM_THREADS={args.num_threads}"]
        if setup:
            script.append(f"source {shlex.quote(str(setup))}")
        script.append('srun --ntasks=1 ./Collider.x "$PWD/" >sim_output.txt 2>sim_errors.txt')
        (folder / "sbatchMulti.bash").write_text("\n".join(script) + "\n")
        print(f"Prepared: {folder}")

    if not args.run:
        print("Preparation only. Add --run to launch; see verification.json for analysis TODOs.")
        return
    if args.job_list:
        with args.job_list.open("a") as stream:
            for _, folder, _ in jobs:
                stream.write(json.dumps(str(folder.resolve())) + "\n")
        return
    for _, folder, _ in jobs:
        if args.compute == "slurm":
            result = subprocess.run(["sbatch", "--parsable", "sbatchMulti.bash"],
                                    cwd=folder, check=True, text=True, capture_output=True)
            (folder / "submitted_job_id.txt").write_text(result.stdout)
            print(f"Submitted {result.stdout.strip()}: {folder}")
        else:
            environment = dict(os.environ, OMP_NUM_THREADS=str(args.num_threads))
            with (folder / "sim_output.txt").open("w") as out, (folder / "sim_errors.txt").open("w") as err:
                subprocess.run([str(folder / "Collider.x"), str(folder) + "/"],
                               cwd=folder, env=environment, stdout=out, stderr=err, check=True)
            if not (folder / "timing.txt").exists() or not any(any(folder.glob(pattern)) for pattern in ("*_simData.csv", "*_trajectory.csv", "*_data.h5")):
                raise RuntimeError(f"Simulation returned without expected outputs: {folder}")
            print(f"Finished (physics checks pending): {folder}")


def main(entrypoint):
    try:
        entrypoint()
    except (ValueError, OSError, RuntimeError, subprocess.CalledProcessError) as error:
        raise SystemExit(f"Verification job error: {error}") from error
