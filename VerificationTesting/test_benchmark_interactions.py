import csv
import contextlib
import io
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import numpy as np

import benchmark_interactions as bench


class BenchmarkTests(unittest.TestCase):
    def test_welded_counts(self):
        self.assertEqual(bench.pair_counts("linear_vdw", 30), (435, 435))
        self.assertEqual(bench.pair_counts("welded_vdw", 30), (435, 225))
        self.assertEqual(bench.pair_counts("welded_none", 300), (44850, 22500))

    def test_rates(self):
        single = {}
        def summarize(threads, old, new):
            return list(bench.summarize("welded_vdw", 30, 100, threads,
                                        {"reference": old, "candidate": new}, single))[-1]
        one = summarize(1, [8, 100, 7], [5, 4, 3])
        self.assertEqual(one["refactor_speedup"], 2)
        self.assertEqual(one["mad_seconds"], 1)
        four = summarize(4, [5], [2])
        self.assertEqual(four["efficiency_pct"], 50)
        self.assertEqual(four["thread_speedup"], 2)
        self.assertEqual(four["refactor_speedup"], 2.5)
        self.assertEqual(four["steps_per_s"], 50)
        self.assertEqual(four["pair_visits_per_s"], 50 * 435)
        self.assertEqual(four["eligible_pairs_per_s"], 50 * 225)

    def test_state_check(self):
        state = np.ones((4, 9))
        state[:, :3] *= 1e-5
        for k in (1, 4, 8):
            actual = state.copy()
            actual[0, k] *= 1.001
            with self.assertRaises(ValueError):
                bench.validate(actual, state)

    def test_order_and_coverage(self):
        with contextlib.redirect_stdout(io.StringIO()), tempfile.TemporaryDirectory() as tmp, \
                patch.object(bench, "sample", return_value=(1., np.ones((30, 9)))) as sample:
            path = Path(tmp)
            bench.matrix({"reference": "old", "candidate": "new"}, [30], [1, 2], 2,
                         1000, [0, 1], path, path / "state")
            self.assertEqual([call.args[0] for call in sample.call_args_list[:4]],
                             ["old", "new", "new", "old"])
            with (path / "summary.csv").open() as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual(len(rows), 16)
            for row in rows:
                if row["model"] in ("quartz", "carbon"):
                    self.assertEqual(row["threads"], "1")
                if row["model"].endswith("_none"):
                    self.assertEqual(row["revision"], "candidate")
                    self.assertEqual(row["refactor_speedup"], "")
