"""Compare short Collider integrations across independently built backends."""
import argparse
import math
import os
from pathlib import Path
import shlex
import subprocess
import tempfile

COLLIDER = Path(__file__).resolve().parents[1] / "Collider"
CASES = ("linear_vdw", "linear_none", "welded_vdw", "welded_none", "quartz", "carbon")


def build(backend, jobs):
    compiler = os.getenv("CXX", "g++")
    flags = "-std=c++17 -O2"
    if backend in ("omp", "mpi"):
        flags = "-std=c++17 -fopenmp -O2"
    if backend == "mpi":
        compiler = os.getenv("MPICXX", "mpic++")
        flags += " -DMPI_ENABLE"
    if backend == "gpu":
        compiler = os.getenv("NVCXX", "nvc++")
        flags += " -mp -acc=gpu -DGPU_ENABLE"
    obj = "objs/check-" + backend
    print(f"Building {backend} with {compiler}", flush=True)
    subprocess.run(["make", "-s", "-C", str(COLLIDER), f"-j{jobs}", "interaction-probe",
                    f"OBJDIR={obj}", f"CXX={compiler}", f"CXXFLAGS={flags}",
                    "HDF5_TEST=0", "MPI_TEST=0", "GPU_TEST=0"], check=True)
    return COLLIDER / obj / "interaction_probe"


def read_case(folder, case):
    path = folder / (case + ".txt")
    rows = [[float(x) for x in line.split()] for line in path.read_text().splitlines()]
    if [len(row) for row in rows] != [6]*4 + [9]*6:
        raise ValueError(f"{case}: incomplete energy or particle data")
    if not all(math.isfinite(x) for row in rows for x in row):
        raise ValueError(f"{case}: nonfinite result")
    dt = 1e-13 if case in ("quartz", "carbon") else 0.001
    for i, (time, pe, ke, total, momentum, angular) in enumerate(rows[:4], 1):
        if not math.isclose(time, 2 * i * dt, rel_tol=1e-12):
            raise ValueError(f"{case}: incorrect frame time {time}")
        if not math.isclose(momentum, rows[0][4], rel_tol=1e-9):
            raise ValueError(f"{case}: linear momentum drift at frame {i}")
        if not (time > 0 and ke > 0 and pe != 0 and momentum > 0 and angular > 0
                and math.isclose(total, pe + ke, rel_tol=1e-12)):
            raise ValueError(f"{case}: invalid diagnostics")
    return rows


def compare(case, actual, reference, gpu):
    # Per-column scales keep cgs momenta and JKR energies meaningful near zero.
    tolerance = 1e-8 if gpu else 1e-11
    for start, end in ((0, 4), (4, 10)):
        for col, values in enumerate(zip(*reference[start:end])):
            scale = max(map(abs, values))
            for i, expected in enumerate(values, start):
                result = actual[i][col]
                if not math.isclose(result, expected, rel_tol=tolerance,
                                    abs_tol=tolerance * scale):
                    raise ValueError(f"{case} row {i+1} column {col+1}: "
                                     f"got {result}, serial {expected}")


def run(exe, root, backend, threads, ranks=1, reference=None):
    label = f"{backend}-{ranks}x{threads}"
    folder = root / label
    folder.mkdir()
    command = [str(exe), str(folder), str(threads), str(ranks), backend]
    if backend == "mpi":
        command = shlex.split(os.getenv("MPIEXEC", "mpirun")) + ["-n", str(ranks)] + command
    result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode:
        raise RuntimeError(f"{label} failed ({result.returncode})\n{result.stdout}")
    cases = CASES[:1] if backend == "gpu" else CASES
    data = {case: read_case(folder, case) for case in cases}
    if reference is None:
        for a, b in (("linear_vdw", "linear_none"), ("welded_vdw", "welded_none"),
                     ("quartz", "carbon")):
            if data[a][0][1] == data[b][0][1]:
                raise ValueError(f"Identical initial recorded potential in {a} and {b}")
    else:
        for case in cases:
            compare(case, data[case], reference[case], backend == "gpu")
    print(f"PASS {label}  {', '.join(cases)}", flush=True)
    return data


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-j", type=int, default=4, help="parallel compiler jobs")
    parser.add_argument("--mpi", action="store_true", help="require MPI and hybrid runs")
    parser.add_argument("--gpu", action="store_true", help="require NVIDIA OpenACC execution")
    args = parser.parse_args()
    if args.j < 1:
        parser.error("-j must be positive")
    with tempfile.TemporaryDirectory(prefix="decco-interactions-") as tmp:
        root = Path(tmp)
        serial = run(build("serial", args.j), root, "serial", 1)
        print("PASS 16 capability checks and emulated pair partitions (2, 3, 17 ranks)")
        omp = build("omp", args.j)
        for threads in (1, 2, 4):
            run(omp, root, "omp", threads, reference=serial)
        if args.mpi:
            mpi = build("mpi", args.j)
            for ranks, threads in ((2, 1), (3, 1), (2, 2)):
                run(mpi, root, "mpi", threads, ranks, serial)
        else:
            print("SKIP MPI and hybrid execution (enable with --mpi)")
        if args.gpu:
            run(build("gpu", args.j), root, "gpu", 1, reference=serial)
        else:
            print("SKIP NVIDIA execution (enable with --gpu)")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, RuntimeError, OSError, subprocess.CalledProcessError) as error:
        raise SystemExit(f"FAIL {error}") from error
