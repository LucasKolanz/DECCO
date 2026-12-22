"""Runner tests use tiny fake executables, never DEM simulations."""
import json
import os
from pathlib import Path
import shutil
import tempfile
import unittest
from unittest.mock import patch
from run_verification_jobs import physical_cpus, run_jobs


class ParallelVerificationTests(unittest.TestCase):
    def test_selects_one_allowed_cpu_per_physical_core(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            for cpu, socket, core in [(2,0,0), (6,0,0), (3,0,1), (7,1,0)]:
                topology = root / f'cpu{cpu}' / 'topology'
                topology.mkdir(parents=True)
                (topology / 'physical_package_id').write_text(str(socket))
                (topology / 'core_id').write_text(str(core))
            self.assertEqual(physical_cpus({2,3,6,7}, root), [2,3,7])
            self.assertEqual(physical_cpus({6,7}, root), [6,7])

    def test_procfs_topology(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            info = root / "cpuinfo"
            info.write_text("\n\n".join(
                f"processor : {cpu}\nphysical id : {socket}\ncore id : 0"
                for cpu, socket in [(0, 0), (1, 1), (2, 0)]))
            self.assertEqual(physical_cpus({0, 1, 2}, root, info), [0, 1])
            self.assertEqual(physical_cpus({1, 2}, root, info), [1, 2])
            with self.assertRaises(RuntimeError):
                physical_cpus({3}, root, info)

    @unittest.skipUnless(hasattr(os, 'sched_getaffinity') and shutil.which('taskset'), 'Linux/taskset required')
    def test_global_limit_affinity_and_logs(self):
        cpus = physical_cpus(os.sched_getaffinity(0))[:2]
        if len(cpus) < 2:
            self.skipTest('Two physical cores required')
        with tempfile.TemporaryDirectory(prefix='parallel verification ') as temporary:
            folders = []
            for i in range(5):
                folder = Path(temporary) / str(i)
                folder.mkdir()
                executable = folder / 'Collider.x'
                executable.write_text('''#!/usr/bin/env python3
import json, os, time
from pathlib import Path
start = time.monotonic_ns()
time.sleep(0.2)
Path('record.json').write_text(json.dumps([start,time.monotonic_ns(),list(os.sched_getaffinity(0)),os.environ['OMP_NUM_THREADS']]))
Path('timing.txt').touch()
Path('1_simData.csv').touch()
print('fixture completed')
''')
                executable.chmod(0o755)
                folders.append(folder)
            run_jobs(folders, cpus)
            events = []
            for folder in folders:
                start, end, affinity, threads = json.loads((folder / 'record.json').read_text())
                self.assertEqual(len(affinity), 1)
                self.assertIn(affinity[0], cpus)
                self.assertEqual(threads, '1')
                self.assertIn('fixture completed', (folder / 'sim_output.txt').read_text())
                events += [(start, 1, affinity[0]), (end, -1, affinity[0])]
            occupied = set()
            peak = 0
            for _, delta, cpu in sorted(events):
                if delta > 0:
                    self.assertNotIn(cpu, occupied)
                    occupied.add(cpu)
                    peak = max(peak, len(occupied))
                else:
                    occupied.remove(cpu)
            self.assertEqual(peak, 2)

    def test_failure_cancels_other_active_job_and_does_not_launch_pending(self):
        class FakeProcess:
            pid = 123
            def __init__(self, result): self.result = result
            def poll(self): return self.result
        failed, running = FakeProcess(7), FakeProcess(None)
        with tempfile.TemporaryDirectory() as temporary:
            folders = [Path(temporary) / str(i) for i in range(3)]
            for folder in folders: folder.mkdir()
            with patch('run_verification_jobs.subprocess.Popen', side_effect=[failed,running]) as launch, \
                 patch('run_verification_jobs.stop_process') as stop:
                with self.assertRaisesRegex(RuntimeError, 'exited 7'):
                    run_jobs(folders, [0,1])
                self.assertEqual(launch.call_count, 2)
                stop.assert_called_once_with(running)


if __name__ == '__main__':
    unittest.main()
