#!/usr/bin/env python3
"""Prepare enabled verification suites and run a global pool on distinct physical cores."""
import argparse
import json
import os
from pathlib import Path
import signal
import shutil
import subprocess
import sys
import tempfile
import time

from quick_jkr import QUICK_DURATION, QUICK_SIZE

SCRIPTS = Path(__file__).resolve().parent


def physical_cpus(allowed, topology=Path('/sys/devices/system/cpu'), cpuinfo=Path('/proc/cpuinfo')):
    """One allowed logical CPU per socket/core pair; never use SMT siblings together."""
    ids = {}
    try:
        for cpu in sorted(allowed):
            folder = topology / f'cpu{cpu}' / 'topology'
            ids[cpu] = ((folder / 'physical_package_id').read_text().strip(),
                        (folder / 'core_id').read_text().strip())
    except FileNotFoundError:
        # Some containers expose socket/core IDs only through procfs.
        ids.clear()
        for block in cpuinfo.read_text().split('\n\n'):
            fields = dict(line.split(':', 1) for line in block.splitlines() if ':' in line)
            fields = {key.strip(): value.strip() for key, value in fields.items()}
            if all(fields.get(key) for key in ('processor', 'physical id', 'core id')):
                ids[int(fields['processor'])] = (fields['physical id'], fields['core id'])
        if not set(allowed).issubset(ids):
            raise RuntimeError('Missing socket/core IDs for allowed CPUs in sysfs and procfs')
    cores = {}
    for cpu in sorted(allowed):
        cores.setdefault(ids[cpu], cpu)
    return list(cores.values())


def stop_process(process):
    if process.poll() is None:
        os.killpg(process.pid, signal.SIGTERM)
        try:
            process.wait(timeout=5)
        except subprocess.TimeoutExpired:
            os.killpg(process.pid, signal.SIGKILL)
            process.wait()


def run_jobs(folders, cpus):
    """Assign a free CPU to each process; fail fast and clean up on interruption."""
    pending = iter(folders)
    active = {}
    env = dict(os.environ, OMP_NUM_THREADS='1', OMP_THREAD_LIMIT='1', OMP_DYNAMIC='FALSE')
    for key in ('GOMP_CPU_AFFINITY', 'KMP_AFFINITY', 'OMP_PLACES'):
        env.pop(key, None)
    try:
        exhausted = False
        while active or not exhausted:
            for cpu in cpus:
                if cpu in active or exhausted:
                    continue
                folder = next(pending, None)
                if folder is None:
                    exhausted = True
                    break
                # taskset sets affinity before exec; no thread-unsafe preexec_fn.
                with (folder / 'sim_output.txt').open('w') as out, (folder / 'sim_errors.txt').open('w') as err:
                    process = subprocess.Popen(
                        ['taskset', '--cpu-list', str(cpu), str(folder / 'Collider.x'), str(folder) + '/'],
                        cwd=folder, env=dict(env, OMP_PROC_BIND='TRUE', OMP_PLACES='{'+str(cpu)+'}'),
                        stdout=out, stderr=err, start_new_session=True)
                active[cpu] = (process, folder)
                print(f'Started on CPU {cpu}: {folder}', flush=True)
            for cpu, (process, folder) in list(active.items()):
                status = process.poll()
                if status is None:
                    continue
                del active[cpu]
                if status != 0:
                    raise RuntimeError(f'Job exited {status}: {folder}; see sim_errors.txt')
                if not (folder / 'timing.txt').exists() or not any(any(folder.glob(pattern)) for pattern in ("*_simData.csv", "*_trajectory.csv", "*_data.h5")):
                    raise RuntimeError(f'Job returned without expected outputs: {folder}')
                print(f'Finished (physics checks pending): {folder}', flush=True)
            if active:
                time.sleep(0.1)
    finally:
        for process, _ in active.values():
            stop_process(process)


def job_limit(value):
    if value == 'all':
        return value
    try:
        return int(value)
    except ValueError:
        raise argparse.ArgumentTypeError("expected a positive integer or 'all'")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('n', nargs='?', type=int, help='Number of simultaneous simulations (default: 1)')
    cli.add_argument('-j', '--jobs', type=job_limit, metavar='N|all',
                     help='Maximum simultaneous simulations or all available physical cores')
    cli.add_argument('--attempt-id', type=int, default=1)
    cli.add_argument('--data-dir', type=Path)
    cli.add_argument('--executable', type=Path, help='Use an already-built Collider.x')
    cli.add_argument('--data-schema', choices=('legacy', 'v2'), default='legacy')
    cli.add_argument('--data-format', choices=('csv', 'h5'), default='csv')
    jkr = cli.add_mutually_exclusive_group()
    jkr.add_argument('--include-jkr', action='store_true', help='Add both non-welded JKR materials in v2')
    jkr.add_argument('--quick-jkr', action='store_true',
                     help='Run both v2 JKR materials with 5+5 particles for 20 microseconds')
    jkr.add_argument('--skip-jkr', action='store_true',
                     help='Omit JKR cases from the run and baseline comparison')
    cli.add_argument('--prepare-only', action='store_true', help='Prepare and validate jobs without running them')
    cli.add_argument('--compare-to', type=int, metavar='ID', help='Compare completed jobs with a baseline attempt')
    args = cli.parse_args()
    if args.compare_to is not None and (args.prepare_only or args.compare_to == args.attempt_id):
        cli.error('--compare-to requires a distinct attempt and cannot be combined with --prepare-only')
    if args.data_schema == 'legacy' and (args.include_jkr or args.quick_jkr or args.data_format == 'h5'):
        cli.error('Use --data-schema v2 with --include-jkr, --quick-jkr or --data-format h5')
    if args.n is not None and args.jobs is not None:
        cli.error('Use either positional n or --jobs, not both')
    count = args.jobs if args.jobs is not None else (args.n if args.n is not None else 1)
    if count != 'all' and count < 1:
        cli.error('Job count must be positive')
    if not hasattr(os, 'sched_getaffinity') or not shutil.which('taskset'):
        cli.error('This local runner requires Linux CPU affinity and taskset')
    cpus = physical_cpus(os.sched_getaffinity(0))
    if count == 'all':
        count = len(cpus)
    if count > len(cpus):
        cli.error(f'Requested {count} jobs, but only {len(cpus)} physical cores are available')
    cpus = cpus[:count]
    print(f'Global job limit: {count}; CPU IDs: {cpus}', flush=True)
    if args.quick_jkr or args.include_jkr:
        from validation_plots import test_jobs
        from quick_jkr import check_baseline_size
        jobs = test_jobs(args.data_dir)
        if args.compare_to is not None:
            check_baseline_size(jobs, args.compare_to, QUICK_SIZE if args.quick_jkr else 15)
    executable = args.executable
    if executable is None:
        subprocess.run(['make', '-C', str(SCRIPTS.parent / 'Collider')], check=True)
        executable = SCRIPTS.parent / 'Collider/Collider.x'
    executable = executable.expanduser().resolve()
    if not executable.is_file() or not os.access(executable, os.X_OK):
        cli.error(f'Not an executable: {executable}')
    # Small verification suites enabled by run_tests.sh.
    suites = [
        ('make_weld_verification.py', ['--N-collide', '15', '--tot-time', '0.00008']),
        ('make_collision_verification.py', ['--N-collide', '15', '--tot-time', '0.00008']),
        ('make_growth_verification.py', ['--num-particles', '8', '--tot-time', '0.00025']),
        ('make_recording_verification.py', ['--N-collide', '15', '--tot-time', '0.00008', '--sparse-writes', '10']),
    ]
    if args.include_jkr or args.quick_jkr:
        size, duration = (QUICK_SIZE, QUICK_DURATION) if args.quick_jkr else (15, 8e-5)
        suites.append(('make_jkr_collision_verification.py',
                       ['--N-collide', str(size), '--tot-time', str(duration), '--particles-only']))
    with tempfile.TemporaryDirectory(prefix='decco-verification-queue-') as temporary:
        queue = Path(temporary) / 'jobs.jsonl'
        queue.touch()
        common = ['--run', '--compute', 'local', '--num-threads', '1', '--num-writes', '50',
                  '--data-schema', args.data_schema, '--data-format', args.data_format,
                  '--attempt-id', str(args.attempt_id), '--executable', str(executable), '--job-list', str(queue)]
        if args.data_dir:
            common += ['--data-dir', str(args.data_dir.expanduser().resolve())]
        for script, options in suites:
            subprocess.run([sys.executable, str(SCRIPTS / script), *common, *options], check=True)
        folders = [Path(json.loads(line)) for line in queue.read_text().splitlines()]
        if len(folders) != len(set(folders)):
            raise ValueError('Duplicate job directories in queue')
        print(f'{len(folders)} jobs ready; completed jobs were skipped.', flush=True)
        if not args.prepare_only:
            run_jobs(folders, cpus)
            if args.quick_jkr and args.compare_to is None:
                # Comparisons check both attempts. New baselines need the same
                # check, including completed jobs omitted from the queue.
                from compare_attempts import validate_quick_attempt
                validate_quick_attempt(jobs, args.attempt_id)
    if args.compare_to is not None:
        command = [sys.executable, str(SCRIPTS / 'compare_attempts.py'),
                   str(args.compare_to), str(args.attempt_id)]
        if args.data_dir:
            command.extend(['--data-dir', str(args.data_dir)])
        if args.skip_jkr:
            command.append('--skip-jkr')
        raise SystemExit(subprocess.run(command).returncode)


if __name__ == '__main__':
    def interrupted(signum, frame):
        raise KeyboardInterrupt
    signal.signal(signal.SIGTERM, interrupted)
    try:
        main()
    except KeyboardInterrupt:
        raise SystemExit('Interrupted; running simulations stopped. Partial results retained.')
    except (OSError, ValueError, RuntimeError, subprocess.CalledProcessError) as error:
        raise SystemExit(f'Verification runner error: {error}') from error
