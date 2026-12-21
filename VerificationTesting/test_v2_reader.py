"""V2 data compatibility and verification diagnostics."""
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "utilities"))
import v2_reader as reader
from verification_physics_plots import load_stage, stage_indices

try:
    import h5py
except ImportError:
    h5py = None


class StageTest(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)

    def write_csv(self):
        path = self.folder / "1_trajectory.csv"
        (self.folder / "1_particles.csv").write_text(reader.PARTICLES + "\n0,1,2,3\n")
        path.write_text(reader.TRAJECTORY + "\n0,0,0,0,0,0,0,2,0,0,0,0,3\n"
                        "17,1,0,0,2,0,0,2,0,0,0,0,3\n")
        (self.folder / "1_energy.csv").write_text(reader.ENERGY + "\n0,0,1,2,3,4,5\n17,1,1,2,3,4,5\n")
        return path

    def check_stage(self, path):
        self.assertEqual(reader.find(self.folder), path)
        self.assertIsNone(reader.find(self.folder, relax=True))
        self.assertEqual(stage_indices(self.folder), [1])
        np.testing.assert_array_equal(reader.constants(path), [[1, 2, 3]])
        np.testing.assert_array_equal(reader.line(path, -1), [2,0,0,0,0,3,3,2,0,0,0])
        np.testing.assert_array_equal(reader.energy(path)[:, 0], [0, 1])
        np.testing.assert_array_equal(load_stage(self.folder, 1)["time"], [0, 1])

    def test_csv(self):
        self.check_stage(self.write_csv())

    def test_corruption(self):
        path = self.write_csv()
        path.write_text(path.read_text().replace("17,1,0,", "17,1,1,"))
        with self.assertRaises(ValueError):
            reader.all_rows(path)
        self.write_csv()
        energy = self.folder / "1_energy.csv"
        energy.write_text(energy.read_text().replace("17,1,", "18,1,"))
        with self.assertRaises(ValueError):
            load_stage(self.folder, 1)

    @unittest.skipUnless(h5py, "h5py unavailable")
    def test_hdf5_capacity(self):
        path = self.folder / "1_data.h5"
        with h5py.File(path, "w") as f:
            f["schema_version"], f["frame_count"], f["particle_count"] = 2, 2, 1
            for i, key in enumerate(reader.PARTICLES.split(",")):
                f["particles/" + key] = [i]
            f["trajectory/step"] = [0, 17, 0]
            f["trajectory/time"] = [0, 1, 0]
            f["trajectory/group_id"] = [[0]] * 3
            f["trajectory/position"] = [[[x, 0, 0]] for x in (0, 2, 0)]
            f["trajectory/velocity"] = [[[2, 0, 0]]] * 3
            f["trajectory/angular_velocity"] = [[[0, 0, 3]]] * 3
            f["energy/present"] = [1, 1, 0]
            for i, key in enumerate(reader.ENERGY.split(",")[2:], 1):
                f["energy/" + key] = [i, i, 0]
        self.check_stage(path)
