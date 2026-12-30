import json
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

import compare_attempts as comparison
from compare_attempts import v2_reader as reader

try:
    import h5py
except ImportError:
    h5py = None


class ComparisonTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.left, self.right = [self.root / "testJobs" / f"case_{i}" for i in (1, 2)]
        for directory in (self.left, self.right):
            directory.mkdir(parents=True)
            (directory / "timing.txt").touch()
            (directory / "input.json").write_text('{"seed":101}')

    def modern(self, folder, steps=(0, 10), velocity=1):
        (folder / "1_particles.csv").write_text(reader.PARTICLES + "\n0,1,2,3\n")
        (folder / "1_trajectory.csv").write_text(reader.TRAJECTORY + "\n" + "".join(
            f"{s},{i},0,0,0,0,0,{velocity if i else 1},0,0,0,0,0\n" for i, s in enumerate(steps)))
        (folder / "1_energy.csv").write_text(reader.ENERGY + "\n" + "".join(
            f"{s},{i},1,2,3,4,5\n" for i, s in enumerate(steps)))

    def compare(self, allow=False):
        return comparison.compare_stage(self.left, self.right, 1, 1e-10, 0, 1e-8, allow)

    def test_historical_configuration(self):
        old = {"seed": 101}
        new = dict(old, lnSigma=0.2, maxConnectedFails=10, _comment="metadata")
        diff = comparison.input_differences
        self.assertEqual(diff(old, new), ([], []))
        self.assertEqual(diff(old, dict(new, lnSigma=0.4)), (["lnSigma"], []))
        self.assertEqual(diff(old, dict(new, maxConnectedFails=8)), (["maxConnectedFails"], []))
        self.assertEqual(old, {"seed": 101})

    def test_historical_models(self):
        diff = comparison.input_differences
        linear = dict(contactModel="linearHysteretic", attractionModel="vdw")
        wada = dict(contactModel="wada", attractionModel="none")
        self.assertEqual(diff({"JKR": "false"}, linear), ([], []))
        self.assertEqual(diff({"JKR": "true"}, wada), ([], []))
        self.assertEqual(diff({"JKR": True}, dict(wada, attractionModel="vdw")),
                         (["attractionModel"], []))
        self.assertEqual(diff({"JKR": False}, wada), (["attractionModel", "contactModel"], []))
        self.assertTrue(diff({"JKR": "unknown"}, linear)[0])
        self.assertTrue(diff(linear, {"JKR": "false"})[0])

    def test_retired_inputs(self):
        diff = comparison.input_differences
        old = {"sigma": 0.29, "seed": 101, "u_r": 0.01}
        new = {"seed": 101, "u_r": 0.01}
        self.assertEqual(diff(old, new), (["sigma"], []))
        self.assertEqual(diff(old, new, True), ([], ["sigma"]))
        self.assertEqual(diff(new, old, True), (["sigma"], []))
        self.assertEqual(diff(old, dict(old, sigma=0.3), True), (["sigma"], []))
        self.assertEqual(diff(old, {"seed": 102}, True), (["seed", "u_r"], ["sigma"]))

    def test_velocity(self):
        self.modern(self.left)
        self.modern(self.right, velocity=2)
        rows = self.compare()[0]
        self.assertEqual([r for r in rows if r[3] is not None],
                         [["velocity", 1., .5, 1, 10, 1.]])

    def test_invalid(self):
        self.modern(self.left)
        self.modern(self.right, steps=(0, 11))
        with self.assertRaisesRegex(ValueError, "steps differ"):
            self.compare()
        self.modern(self.right, velocity="nan")
        with self.assertRaisesRegex(ValueError, "Nonfinite"):
            self.compare()

    def test_extra_save(self):
        (self.left / "1_constants.csv").write_text("1,2,3\n")
        (self.left / "1_energy.csv").write_text("header\n0,1,2,3,4,5\n1,1,2,3,4,5\n")
        (self.left / "1_simData.csv").write_text("header\n" + "0,0,0,0,0,0,0,1,0,0,0\n"*2)
        self.modern(self.right, steps=(0, 10, 20))
        with self.assertRaisesRegex(ValueError, "counts differ"):
            self.compare()
        rows, _, _, extra = self.compare(True)
        self.assertEqual(extra, 1)
        self.assertTrue(all(row[1] == 0 for row in rows))

    @unittest.skipUnless(h5py, "h5py unavailable")
    def test_hdf5(self):
        self.modern(self.left)
        with h5py.File(self.right / "1_data.h5", "w") as f:
            f["schema_version"], f["particle_count"], f["frame_count"] = 2, 1, 2
            for i, name in enumerate(reader.PARTICLES.split(",")):
                f["particles/" + name] = [i]
            f["trajectory/step"], f["trajectory/time"] = [0, 10], [0., 1.]
            for name in ("velocity", "position", "angular_velocity"):
                f["trajectory/" + name] = [[[int(name == "velocity"), 0, 0]]]*2
            f["trajectory/group_id"] = [[0], [0]]
            f["energy/present"] = [1, 1]
            for i, name in enumerate(reader.ENERGY.split(",")[2:], 1):
                f["energy/" + name] = [i, i]
        self.assertTrue(all(row[1] == 0 for row in self.compare()[0]))

    def test_relocated_aggregates(self):
        def inputs(root):
            return dict(data_directory=root,
                        projectileName=root + "/testData/lognorm_0/N_300/T_1000/15_simData.csv",
                        targetName=root + "/testData/lognorm_1/N_300/T_1000/15_simData.csv")

        laptop = inputs("/home/lucas/Desktop/DECCO_data")
        desktop = inputs("/mnt/disk/SpaceLab_data")
        laptop["data_directory"] += "/"
        for folder, config in ((self.left, laptop), (self.right, desktop)):
            self.modern(folder)
            (folder / "input.json").write_text(json.dumps(config))
        argv = ["compare", "1", "2", "--data-dir", str(self.root), "--no-plots"]
        with patch("sys.argv", argv), patch.object(comparison, "SUITES", {"case": [""]}):
            self.assertEqual(comparison.main(), 0)

        diff = comparison.input_differences
        swapped = dict(desktop, projectileName=desktop["targetName"], targetName=desktop["projectileName"])
        self.assertEqual(diff(laptop, swapped)[0], ["projectileName", "targetName"])
        for name in (desktop["targetName"].replace("15_", "5_"),
                     "/external/testData/lognorm_1/N_300/T_1000/15_simData.csv", ""):
            self.assertEqual(diff(laptop, dict(desktop, targetName=name))[0], ["targetName"])
        self.assertEqual(diff(laptop, dict(desktop, seed=999))[0], ["seed"])
        self.assertIn("data_directory", laptop)

    def test_reports(self):
        self.modern(self.left)
        self.modern(self.right)
        argv = ["compare", "1", "2", "--data-dir", str(self.root),
                "--no-plots"]
        with patch("sys.argv", argv), patch.object(comparison, "SUITES", {"case": [""]}):
            self.assertEqual(comparison.main(), 0)
            (self.right / "timing.txt").unlink()
            self.assertEqual(comparison.main(), 1)
            self.assertIn("incomplete", (self.root / "testJobs/comparison_1_2/failures.txt").read_text())


    def test_validation_destinations(self):
        jobs = self.root / "testJobs"
        out = jobs / "comparison_1_2"
        (jobs / "jkrCollisionVerification_2").mkdir()
        with patch.object(comparison.validation_plots.subprocess, "run") as run:
            comparison.validation_plots.generate(jobs, 2, out)
        self.assertEqual(run.call_count, 9)
        for call in run.call_args_list:
            command = call.args[0]
            self.assertIn("Verification_2", command[2])
            self.assertEqual(Path(command[command.index("--output") + 1]).parent, out)
            self.assertEqual(Path(command[command.index("--save-data") + 1]).parent, out)
            self.assertIn("--no-show", command)


    def test_skip_jkr_with_full_baseline(self):
        self.modern(self.left)
        self.modern(self.right)
        (self.root / "testJobs/jkrCollisionVerification_1").mkdir()
        argv = ["compare", "1", "2", "--data-dir", str(self.root), "--no-plots"]
        with patch.object(comparison, "SUITES", {"case": [""]}):
            with patch("sys.argv", argv):
                self.assertEqual(comparison.main(), 1)
            with patch("sys.argv", [*argv, "--skip-jkr"]):
                self.assertEqual(comparison.main(), 0)
        out = self.root / "testJobs/comparison_1_2"
        self.assertEqual((out / "failures.txt").read_text(), "")

    def test_skip_jkr_validation(self):
        jobs = self.root / "testJobs"
        (jobs / "jkrCollisionVerification_2").mkdir()
        with patch.object(comparison.validation_plots.subprocess, "run") as run:
            comparison.validation_plots.generate(jobs, 2, jobs / "comparison_1_2", skip_jkr=True)
        self.assertEqual(run.call_count, 7)
        self.assertTrue(all("jkrCollisionVerification" not in call.args[0][2]
                            for call in run.call_args_list))

    def test_geometry(self):
        constants = np.array([[1., 1., 1.], [1., 3., 1.]])
        states = np.zeros((2, 2, 11))
        states[:, 1, 0] = [4., 1.]
        states[1, :, 1] = 8.
        gyration, outer, overlaps = comparison.geometry(constants, states)
        np.testing.assert_allclose(gyration, [np.sqrt(3), np.sqrt(3)/4])
        np.testing.assert_allclose(outer, [4., 1.75])
        np.testing.assert_array_equal(overlaps, [0, 1])

    def test_restart_comparison(self):
        def check():
            comparison.compare_stage(self.left, self.right, 1, 1e-10, 0, 1e-8, False,
                                     check_restart=True)

        rows = "DECCO_RESTART_V1,1\noutput,2,10,0,0,0\nrng,engine A\n"
        for folder in (self.left, self.right):
            self.modern(folder)
            (folder / "1_checkpoint.txt").touch()
            (folder / "1_restart.csv").write_text(rows)
        check()
        path = self.right / "1_restart.csv"
        path.write_text(rows.replace("DECCO_RESTART_V1", "DECCO_RESTART_V2"))
        check()
        path.write_text(rows.replace("engine A", "engine B"))
        with self.assertRaisesRegex(ValueError, "engine states differ"):
            check()
        path.write_text(rows.replace("2,10,", "2,9,"))
        with self.assertRaisesRegex(ValueError, "boundary"):
            check()
        (self.right / "1_checkpoint.txt").unlink()
        with self.assertRaisesRegex(ValueError, "completion marker"):
            check()
