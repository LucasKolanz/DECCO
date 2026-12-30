"""Test job preparation and launch behavior without running a DEM simulation."""

import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

SCRIPTS = Path(__file__).resolve().parent


class VerificationJobsTest(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix="decco verification ")
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.executable = self.root / "fake Collider.x"
        self.executable.write_text(
            "#!/usr/bin/env python3\n"
            "from pathlib import Path\nimport sys\n"
            "root = Path(sys.argv[1])\n"
            "(root / 'timing.txt').write_text('done')\n"
            "(root / '4_simData.csv').write_text('fixture')\n"
        )
        self.executable.chmod(0o755)

    def invoke(self, script, *args, success=True, env=None):
        result = subprocess.run(
            [sys.executable, str(SCRIPTS / script), "--data-dir", str(self.root),
             "--executable", str(self.executable), *args],
            capture_output=True, text=True, env=env,
        )
        if success:
            self.assertEqual(result.returncode, 0, result.stderr)
        else:
            self.assertNotEqual(result.returncode, 0)
        return result

    def configs(self, suite):
        return {path.parent.name: json.loads(path.read_text())
                for path in (self.root / "testJobs" / f"{suite}_0").glob("*/input.json")}

    def test_custom_defaults_are_saved_without_metadata(self):
        template = SCRIPTS.parent / "default_files/default_input.json"
        settings = json.loads(template.read_text())
        settings.update(lnSigma=0.31, maxConnectedFails=6, outputBufferFrames=4,
                        _private="documentation only")
        custom = self.root / "custom defaults.json"
        custom.write_text(json.dumps(settings))
        env = dict(os.environ, DECCO_DEFAULT_INPUT=str(custom))
        self.invoke("make_growth_verification.py", env=env)
        jobs = self.configs("growthVerification")
        self.assertEqual(set(jobs), {"BPCA", "BCCA"})
        for job in jobs.values():
            self.assertFalse(any(key.startswith("_") for key in job))
            for key in ("lnSigma", "maxConnectedFails", "outputBufferFrames"):
                self.assertEqual(job[key], settings[key])

    def test_prepare_then_launch_and_keep_completed_results(self):
        self.invoke("make_growth_verification.py")
        self.assertEqual(set(self.configs("growthVerification")), {"BPCA", "BCCA"})
        self.assertFalse(list(self.root.rglob("timing.txt")))
        self.invoke("make_growth_verification.py", "--run")
        timing = next(self.root.rglob("timing.txt"))
        before = timing.stat().st_mtime_ns
        self.invoke("make_growth_verification.py", "--run")
        self.assertEqual(timing.stat().st_mtime_ns, before)
        self.invoke("make_growth_verification.py", "--speed", "2", success=False)

    def test_deferred_queue_prepares_without_executing(self):
        queue = self.root / "queue.jsonl"
        self.invoke("make_growth_verification.py", "--run", "--job-list", str(queue))
        jobs = [Path(json.loads(line)) for line in queue.read_text().splitlines()]
        self.assertEqual(len(jobs), 2)
        self.assertTrue(all((job / "Collider.x").exists() for job in jobs))
        self.assertFalse(list(self.root.rglob("timing.txt")))
        self.invoke("make_growth_verification.py", "--job-list", str(queue), success=False)

    def test_missing_collision_inputs_can_be_prepared_but_not_run(self):
        result = self.invoke("make_collision_verification.py")
        self.assertIn("TODO", result.stdout)
        configs = self.configs("collisionVerification")
        for config in configs.values():
            self.assertNotIn("JKR", config)
            self.assertEqual(config["contactModel"], "linearHysteretic")
            self.assertEqual(config["attractionModel"], "vdw")
        self.assertEqual(configs["head_on"]["impactParameter"], 0.0)
        self.assertEqual(configs["off_axis"]["impactParameter"], 0.5)
        self.invoke("make_collision_verification.py", "--run", success=False)
        self.assertFalse(list(self.root.rglob("timing.txt")))

    def test_jkr_collision_matrix_changes_only_material_and_welding(self):
        self.invoke("make_jkr_collision_verification.py", "--seed", "123", "--speed", "7")
        configs = self.configs("jkrCollisionVerification")
        self.assertEqual(set(configs), {
            "quartz_particles", "quartz_welded",
            "amorphousCarbon_particles", "amorphousCarbon_welded",
        })
        common = None
        for material in ("quartz", "amorphousCarbon"):
            for mode, weld in (("particles", "false"), ("welded", "true")):
                config = dict(configs[f"{material}_{mode}"])
                self.assertEqual(config.pop("material"), material)
                self.assertEqual(config.pop("weld"), weld)
                self.assertNotIn("JKR", config)
                self.assertEqual(config["contactModel"], "wada")
                self.assertEqual(config["attractionModel"], "none")
                self.assertEqual(config["impactParameter"], 0.5)
                self.assertEqual(config["seed"], 123)
                self.assertEqual(config["v_custom"], "7.0")
                for key in ("note", "output_folder"):
                    config.pop(key)
                if common is None:
                    common = config
                self.assertEqual(config, common)
        self.assertFalse(list(self.root.rglob("timing.txt")))

    def test_missing_jkr_collision_inputs_cannot_run(self):
        result = self.invoke("make_jkr_collision_verification.py", "--run", success=False)
        self.assertIn("Missing collision inputs", result.stderr)
        self.assertFalse(list(self.root.rglob("timing.txt")))

    def test_recording_pairs_change_only_recording_cadence(self):
        self.invoke("make_recording_verification.py")
        configs = self.configs("recordingVerification")
        self.assertEqual(len(configs), 4)
        for physics in ("particles", "welded"):
            sparse, dense = (dict(configs[f"{physics}_{cadence}"]) for cadence in ("sparse", "dense"))
            self.assertGreater(sparse.pop("timeResolution"), dense.pop("timeResolution"))
            for key in ("note", "output_folder"):
                sparse.pop(key)
                dense.pop(key)
            self.assertEqual(sparse, dense)

    def test_invalid_sizes_and_cadences(self):
        self.invoke("make_growth_verification.py", "-N", "7", success=False)
        self.invoke("make_recording_verification.py", "--sparse-writes", "50", success=False)
        self.invoke("make_growth_verification.py", "--tot-time", "nan", success=False)

    def test_launch_failure_propagates_and_partial_run_is_preserved(self):
        self.executable.write_text("#!/bin/sh\nexit 7\n")
        self.invoke("make_growth_verification.py", "--run", success=False)
        result = self.invoke("make_growth_verification.py", "--run", success=False)
        self.assertIn("Existing partial run", result.stderr)

    def test_slurm_submission_is_quoted_and_not_repeated(self):
        bin_dir = self.root / "bin"
        bin_dir.mkdir()
        sbatch = bin_dir / "sbatch"
        sbatch.write_text("#!/bin/sh\nprintf '12345\n'\n")
        sbatch.chmod(0o755)
        environment = dict(os.environ, PATH=str(bin_dir) + os.pathsep + os.environ["PATH"])
        self.invoke("make_growth_verification.py", "--run", "--compute", "slurm", env=environment)
        markers = list(self.root.rglob("submitted_job_id.txt"))
        self.assertEqual(len(markers), 2)
        sbatch.write_text("#!/bin/sh\nexit 8\n")
        self.invoke("make_growth_verification.py", "--run", "--compute", "slurm", env=environment)
        for script in self.root.rglob("sbatchMulti.bash"):
            subprocess.run(["bash", "-n", str(script)], check=True)
            self.assertIn("cd '", script.read_text())


if __name__ == "__main__":
    unittest.main()
