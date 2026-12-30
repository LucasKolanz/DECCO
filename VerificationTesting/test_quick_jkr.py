"""Quick JKR verification using synthetic snapshots and a mocked job launcher."""
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

import run_verification_jobs as runner
from compare_attempts import validate_quick_case, v2_reader
from quick_jkr import JKR_CASES, check_baseline_size, check_contact

try:
    import h5py
except ImportError:
    h5py = None


class QuickJKRTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.constants = np.ones((10, 3))
        self.states = np.zeros((3, 10, 11))
        # Internal overlaps in both aggregates at every save, all group IDs zero.
        self.states[:, 5:, 0] = 4
        self.times = [0, 1e-5, 2e-5]
        self.steps = [0, 10, 20]

    def contact(self):
        return check_contact(self.constants, self.states, self.times, self.steps)

    def test_only_cross_aggregate_overlap_counts(self):
        self.states[1, 5, 0] = 2
        with self.assertRaisesRegex(ValueError, "No cross-aggregate"):
            self.contact()
        self.states[1, 5, 0] = 1.75
        self.assertEqual(self.contact(), (1, -0.25))

    def test_invalid_collision_windows(self):
        self.states[0, 5, 0] = 1
        with self.assertRaisesRegex(ValueError, "initialization"):
            self.contact()
        self.states[0, 5, 0] = 4
        self.states[-1, 5, 0] = 1
        with self.assertRaisesRegex(ValueError, "last frame"):
            self.contact()
        self.times[-1] = 1.1e-5
        with self.assertRaisesRegex(ValueError, "complete"):
            self.contact()

    def test_csv(self):
        self.states[1, 5, 0] = 1.75
        (self.root / "timing.txt").touch()
        (self.root / "10_particles.csv").write_text(v2_reader.PARTICLES + "\n" +
            "".join(f"{i},1,1,1\n" for i in range(10)))
        (self.root / "10_trajectory.csv").write_text(v2_reader.TRAJECTORY + "\n" +
            "".join(f"{step},{time},{i},0,{row[0]},0,0,0,0,0,0,0,0\n"
                    for step, time, frame in zip(self.steps, self.times, self.states)
                    for i, row in enumerate(frame)))
        (self.root / "10_energy.csv").write_text(v2_reader.ENERGY + "\n" +
            "".join(f"{s},{t},0,0,0,0,0\n" for s, t in zip(self.steps, self.times)))
        validate_quick_case(self.root)
        (self.root / "timing.txt").unlink()
        with self.assertRaisesRegex(ValueError, "incomplete"):
            validate_quick_case(self.root)

    @unittest.skipUnless(h5py, "h5py unavailable")
    def test_hdf5(self):
        self.states[1, 5, 0] = 1.75
        (self.root / "timing.txt").touch()
        with h5py.File(self.root / "10_data.h5", "w") as f:
            f["schema_version"], f["frame_count"], f["particle_count"] = 2, 3, 10
            f["particles/particle_id"] = np.arange(10)
            for key in v2_reader.PARTICLES.split(",")[1:]:
                f["particles/" + key] = np.ones(10)
            f["trajectory/step"], f["trajectory/time"] = self.steps, self.times
            f["trajectory/position"] = self.states[:, :, :3]
            f["trajectory/group_id"] = np.zeros((3, 10))
            for key in ("velocity", "angular_velocity"):
                f["trajectory/" + key] = np.zeros((3, 10, 3))
            f["energy/present"] = [1, 1, 1]
            for key in v2_reader.ENERGY.split(",")[2:]:
                f["energy/" + key] = np.zeros(3)
        validate_quick_case(self.root)

    def test_baselines_require_both_materials_and_matching_size(self):
        for case in JKR_CASES:
            with self.assertRaises(ValueError):
                check_baseline_size(self.root, 230, 5)
            folder = self.root / "jkrCollisionVerification_230" / case
            folder.mkdir(parents=True)
            (folder / "10_trajectory.csv").touch()
            (folder / "timing.txt").touch()
        check_baseline_size(self.root, 230, 5)
        with self.assertRaises(ValueError):
            check_baseline_size(self.root, 230, 15)

    def test_cli_rejects_legacy_and_conflicting_flags(self):
        for flags in ([], ["--data-schema", "v2", "--include-jkr"],
                      ["--data-schema", "v2", "--skip-jkr"]):
            with patch("sys.argv", ["runner", "--quick-jkr", *flags]), self.assertRaises(SystemExit) as err:
                runner.main()
            self.assertEqual(err.exception.code, 2)

    def test_profiles_change_only_jkr(self):
        def commands(mode):
            argv = ["runner", "--data-schema", "v2", "--data-dir", str(self.root),
                    "--executable", runner.sys.executable, "--prepare-only", mode]
            with patch("sys.argv", argv), patch.object(runner, "physical_cpus", return_value=[0]), \
                 patch.object(runner.os, "sched_getaffinity", return_value={0}, create=True), \
                 patch.object(runner.shutil, "which", return_value="taskset"), \
                 patch.object(runner.subprocess, "run") as launch:
                runner.main()
            # Only the temporary queue path changes between runs. Keep the
            # suite-specific options that follow it in the command.
            result = []
            for call in launch.call_args_list:
                args = call.args[0][1:]
                args[args.index("--job-list") + 1] = "<queue>"
                result.append(args)
            return result

        quick, full = commands("--quick-jkr"), commands("--include-jkr")
        self.assertEqual(quick[:-1], commands("--skip-jkr"))
        self.assertEqual(quick[:-1], full[:-1])
        for args, size, duration in ((quick[-1], "5", 2e-5), (full[-1], "15", 8e-5)):
            self.assertTrue(args[0].endswith("make_jkr_collision_verification.py"))
            self.assertEqual(args[args.index("--N-collide")+1], size)
            self.assertEqual(float(args[args.index("--tot-time")+1]), duration)
            self.assertIn("--particles-only", args)
