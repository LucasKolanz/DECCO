"""Generate the physics validation figures and CSVs for a verification attempt."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

SCRIPTS = Path(__file__).resolve().parent


def test_jobs(data_dir=None):
    if data_dir is None:
        config = SCRIPTS.parent / "default_files/default_input.json"
        data_dir = Path(json.loads(config.read_text())["data_directory"])
    return data_dir.expanduser() / "testJobs"


def generate(jobs, attempt, output, *, show=False, skip_jkr=False):
    output.mkdir(parents=True, exist_ok=True)

    def plot(kind, source, name, *options):
        stem = output / f"{name}_validation"
        command = [sys.executable, str(SCRIPTS / f"gen_{kind}_verification_plots.py"),
                   str(source), *options, "--output", str(stem.with_suffix(".png")),
                   "--save-data", str(stem.with_suffix(".csv"))]
        if not show:
            command.append("--no-show")
        subprocess.run(command, check=True)

    plot("weld", jobs / f"weldCollisionVerification_{attempt}", "small_weld")
    for case in ("head_on", "off_axis"):
        plot("collision", jobs / f"collisionVerification_{attempt}" / case, f"collision_{case}")
    jkr = jobs / f"jkrCollisionVerification_{attempt}"
    if not skip_jkr and jkr.is_dir():
        for case in ("quartz_particles", "amorphousCarbon_particles"):
            plot("collision", jkr / case, f"jkr_collision_{case}")
    for mode in ("BPCA", "BCCA"):
        plot("growth", jobs / f"growthVerification_{attempt}" / mode, f"growth_{mode}")
    for mode in ("particles", "welded"):
        plot("recording", jobs / f"recordingVerification_{attempt}", f"recording_{mode}",
             "--mode", mode)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--attempt-id", type=int, default=1)
    cli.add_argument("--data-dir", type=Path)
    cli.add_argument("--output", type=Path, default=Path.cwd())
    cli.add_argument("--no-show", action="store_true")
    args = cli.parse_args()
    generate(test_jobs(args.data_dir), args.attempt_id, args.output, show=not args.no_show)


if __name__ == "__main__":
    main()
