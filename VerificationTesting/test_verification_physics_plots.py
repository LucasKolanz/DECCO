"""Analytic checks for normalization, angular momentum, drift, and CSV alignment."""

import csv
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np

from verification_physics_plots import load_stage, stage_indices

SCRIPTS = Path(__file__).resolve().parent


class PhysicsPlotsTest(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix="decco physics ")
        self.addCleanup(self.temporary.cleanup)
        self.folder = Path(self.temporary.name)

    def fixture(self, index=2, constants=None, states=None, times=None):
        if constants is None:
            constants = [[0.5, 1.0, 0.1], [0.5, 1.0, 0.1]]
        if states is None:
            # Opposing monomers: net P=L=0 throughout free motion.
            states = []
            for time in (0.0, 0.1, 0.2):
                states.append([[-1 + time, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0],
                               [1 - time, 0, 0, 0, 0, 0, 0, -1, 0, 0, 1]])
        if times is None:
            times = [0.0, 0.1, 0.2]
        prefix = self.folder / str(index)
        np.savetxt(str(prefix) + "_constants.csv", constants, delimiter=",")
        header = ",".join(f"{name}{i}" for i in range(len(constants))
                          for name in ("x", "y", "z", "wx", "wy", "wz", "wmag", "vx", "vy", "vz", "bound"))
        np.savetxt(str(prefix) + "_simData.csv", np.asarray(states).reshape(len(states), -1),
                   delimiter=",", header=header, comments="")
        np.savetxt(str(prefix) + "_energy.csv", [[t, 0, 1, 1, 0, 0] for t in times],
                   delimiter=",", header="Time,PE,KE,E,p,L", comments="")

    def test_head_on_zero_net_momenta_have_finite_scales(self):
        self.fixture()
        result = load_stage(self.folder, 2)
        self.assertEqual(result["p_scale"], 2.0)
        self.assertEqual(result["l_scale"], 3.0)
        for key in ("p_norm", "l_norm", "p_drift", "l_drift"):
            np.testing.assert_array_equal(result[key], [0, 0, 0])

    def test_orbital_plus_spin_and_direction_change(self):
        states = [[[1, 0, 0, 0, 0, 2, 2, 1, 0, 0, 0]],
                  [[1, 0, 0, 0, 0, 2, 2, 0, 1, 0, 0]]]
        self.fixture(constants=[[0.5, 2.0, 0.5]], states=states, times=[0, 1])
        result = load_stage(self.folder, 2)
        np.testing.assert_array_equal(result["angular"], [[0, 0, 1], [0, 0, 3]])
        np.testing.assert_allclose(result["p_norm"], [1, 1])
        np.testing.assert_allclose(result["p_drift"], [0, np.sqrt(2)])
        np.testing.assert_allclose(result["l_norm"], [0.5, 1.5])
        np.testing.assert_allclose(result["l_drift"], [0, 1])

    def test_baseline_selection_and_overrides(self):
        self.fixture()
        result = load_stage(self.folder, 2, first=1, steps=2, p_scale=4, l_scale=5)
        np.testing.assert_allclose(result["elapsed"], [0, 0.1])
        self.assertEqual(result["p_scale"], 4)
        self.assertEqual(result["l_scale"], 5)
        with self.assertRaisesRegex(ValueError, "positive"):
            load_stage(self.folder, 2, p_scale=0)

    def test_rejects_incomplete_or_nonfinite_outputs(self):
        self.fixture(times=[0, 0.1])
        with self.assertRaisesRegex(ValueError, "particle rows"):
            load_stage(self.folder, 2)
        self.fixture(times=[0, 0, 1])
        with self.assertRaisesRegex(ValueError, "strictly increase"):
            load_stage(self.folder, 2)
        self.fixture(times=[0, float("nan"), 1])
        with self.assertRaisesRegex(ValueError, "finite energy"):
            load_stage(self.folder, 2)

    def test_stationary_state_needs_explicit_scales(self):
        state = [[0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]]
        self.fixture(constants=[[0.5, 1, 0.1]], states=[state, state], times=[0, 1])
        with self.assertRaisesRegex(ValueError, "provide positive"):
            load_stage(self.folder, 2)
        result = load_stage(self.folder, 2, p_scale=1, l_scale=1)
        np.testing.assert_array_equal(result["l_drift"], [0, 0])

    def test_both_cli_plotters_export_all_requested_stages(self):
        self.fixture(index=3)
        self.fixture(index=12)
        self.assertEqual(stage_indices(self.folder), [3, 12])
        for kind in ("collision", "growth"):
            output = self.folder / f"{kind}.png"
            data = self.folder / f"{kind}.csv"
            subprocess.run([sys.executable, str(SCRIPTS / f"gen_{kind}_verification_plots.py"),
                            str(self.folder), "--output", str(output), "--save-data", str(data), "--no-show"],
                           check=True, capture_output=True, text=True)
            self.assertGreater(output.stat().st_size, 1000)
            self.assertGreater(output.with_stem(output.stem + "_energy").stat().st_size, 1000)
            with data.open() as stream:
                rows = list(csv.DictReader(stream))
            expected = {"3", "12"} if kind == "growth" else {"12"}
            self.assertEqual({row["stage"] for row in rows}, expected)


if __name__ == "__main__":
    unittest.main()
