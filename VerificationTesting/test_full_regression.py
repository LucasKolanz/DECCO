"""Synthetic output checks for the full regression driver, without running Collider."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
import unittest.mock

import full_regression as regression
from compare_attempts import v2_reader


def stage(folder, n, modern, duration):
    base = folder / str(n)
    def write(suffix, text):
        Path(f"{base}_{suffix}").write_text(text)
    times = [duration * i / 50 for i in range(51)]
    write("checkpoint.txt", "")
    if modern:
        write("particles.csv", v2_reader.PARTICLES + "\n" +
              "".join(f"{i},1,1,1\n" for i in range(n)))
        write("trajectory.csv", v2_reader.TRAJECTORY + "\n" +
              "".join(f"{s},{t},{i},0,{i},0,0,0,0,0,0,0,0\n"
                      for s, t in enumerate(times) for i in range(n)))
        write("energy.csv", v2_reader.ENERGY + "\n" +
              "".join(f"{s},{t},1,2,3,4,5\n" for s, t in enumerate(times)))
        write("restart.csv", "DECCO_RESTART_V2,1\noutput,51,50,0,0,0\nrng,example\n")
    else:
        write("constants.csv", "1,1,1\n" * n)
        row = ",".join(f"{i},0,0,0,0,0,0,0,0,0,0" for i in range(n))
        write("simData.csv", "header\n" + (row + "\n") * 51)
        write("energy.csv", "header\n" + "".join(f"{t},1,2,3,4,5\n" for t in times))


class FullRegressionTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.jobs = self.root / "testJobs"

    def attempt(self, attempt, schema):
        for folder, name, suite in regression.cases(self.jobs, attempt, schema):
            folder.mkdir(parents=True)
            (folder / "timing.txt").touch()
            duration = 2.5e-4 if name in regression.GROWTH else 8e-5
            config = dict(simTimeSeconds=duration, dataSchema=schema)
            if suite == regression.JKR:
                config.update(contactModel="wada", attractionModel="none", material=name.split("_")[0])
            (folder / "input.json").write_text(json.dumps(config))
            for n in regression.GROWTH.get(name, [30]):
                stage(folder, n, schema == "v2", duration)

    def test_reports_and_incomplete_attempt(self):
        for i in range(1, 5):
            self.attempt(i, "legacy" if i % 2 else "v2")
        cmd = [sys.executable, str(regression.HERE / "full_regression.py"),
               "--data-dir", str(self.root), "--legacy-baseline", "1", "--v2-baseline", "2",
               "--legacy-id", "3", "--v2-id", "4", "--compare-only", "--no-plots"]
        result = subprocess.run(cmd, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        for a, b, stages in [(1, 3, 15), (2, 4, 17), (3, 4, 15)]:
            report = self.jobs / f"comparison_{a}_{b}" / "errors.csv"
            self.assertEqual(len(report.read_text().splitlines()), 1 + stages * 16)
        (self.jobs / "growthVerification_2/BPCA/7_checkpoint.txt").unlink()
        with self.assertRaisesRegex(ValueError, "checkpoint"):
            regression.validate(self.jobs, 2, "v2")

    def test_quick_and_malformed(self):
        folder = self.jobs / "jkrCollisionVerification_1/quartz_particles"
        folder.mkdir(parents=True)
        (folder / "timing.txt").touch()
        config = folder / "input.json"
        config.write_text('{"dataSchema":"v2"')
        with self.assertRaisesRegex(ValueError, "delimiter"):
            regression.validate_case(folder, folder.name, regression.JKR, "v2")
        config.write_text('{"dataSchema":"v2","simTimeSeconds":0.00002}')
        with self.assertRaisesRegex(ValueError, "duration"):
            regression.validate_case(folder, folder.name, regression.JKR, "v2")

    def test_full_jkr_flags(self):
        with unittest.mock.patch.object(regression.subprocess, "run") as run, \
             unittest.mock.patch.object(regression, "validate"):
            regression.run_suite(self.root, None, self.jobs, "v2", 4, 2)
            self.assertIn("--include-jkr", run.call_args.args[0])
            regression.run_suite(self.root, None, self.jobs, "legacy", 3, 2)
            self.assertIn("--skip-jkr", run.call_args.args[0])
