"""Read DECCO v2 stages and expose the arrays used by legacy analysis code."""
import csv
from collections import deque
from pathlib import Path
import re

import numpy as np

STAGE = re.compile(r"(\d+)_(RELAX)?(trajectory\.csv|data\.h5|simData\.csv)")
PARTICLES = "particle_id,radius,mass,moment_of_inertia"
TRAJECTORY = "step,time,particle_id,group_id,x,y,z,vx,vy,vz,wx,wy,wz"
ENERGY = "step,time,potential,kinetic,total,momentum_magnitude,angular_momentum_magnitude"


def is_v2(path):
    path = Path(path)
    if path.suffix == ".h5":
        import h5py
        with h5py.File(path, "r") as f:
            if "schema_version" not in f:
                return False
            if f["schema_version"][()] != 2:
                raise ValueError(f"Unsupported schema in {path}")
            return True
    return path.name.endswith("trajectory.csv")


def find(folder, index=-1, relax=False):
    candidates = []
    for path in Path(folder).iterdir():
        match = STAGE.fullmatch(path.name)
        if match and bool(match[2]) == bool(relax):
            n = int(match[1])
            if index == -1 or n == int(index):
                candidates.append((n, path))
    if not candidates:
        return None
    candidates.sort()
    n, path = candidates[-1]
    if len(candidates) > 1 and candidates[-2][0] == n:
        raise ValueError(f"Ambiguous stage {n} in {folder}")
    return path if is_v2(path) else None


def _table(path, header):
    with path.open(newline="") as stream:
        reader = csv.reader(stream)
        names = header.split(",")
        if next(reader, None) != names:
            raise ValueError(f"Invalid header in {path}")
        for row in reader:
            if len(row) != len(names):
                raise ValueError(f"Invalid row {reader.line_num} in {path}")
            yield row


def constants(path):
    path = Path(path)
    if path.suffix == ".h5":
        import h5py
        with h5py.File(path, "r") as f:
            data = np.column_stack([f["particles"][k][:] for k in PARTICLES.split(",")])
            if len(data) != f["particle_count"][()]:
                raise ValueError("Wrong particle count")
    else:
        source = path.with_name(path.name.replace("trajectory.csv", "particles.csv"))
        data = np.asarray(list(_table(source, PARTICLES)), dtype=float)
    if not len(data) or not np.array_equal(data[:, 0], np.arange(len(data))):
        raise ValueError("Expected ordered particle IDs")
    return data[:, 1:]


def _pack(pos, vel, spin, groups):
    speed = np.linalg.norm(spin, axis=1)
    return np.column_stack((pos, spin, speed, vel, groups)).ravel()


def _h5_row(t, i):
    return _pack(t["position"][i], t["velocity"][i], t["angular_velocity"][i], t["group_id"][i])


def _frames(path):
    if path.suffix == ".h5":
        import h5py
        with h5py.File(path, "r") as f:
            t = f["trajectory"]
            for i in range(int(f["frame_count"][()])):
                yield int(t["step"][i]), t["time"][i], _h5_row(t, i)
        return
    n = len(constants(path))
    batch = []
    for row in _table(path, TRAJECTORY):
        key = int(row[0]), float(row[1])
        if not batch:
            current = key
        if key != current or int(row[2]) != len(batch):
            raise ValueError(f"Inconsistent particle row at step {key[0]}")
        batch.append([int(row[3]), *map(float, row[4:])])
        if len(batch) == n:
            data = np.asarray(batch)
            yield current[0], current[1], _pack(data[:, 1:4], data[:, 4:7], data[:, 7:10], data[:, 0])
            batch = []
    if batch:
        raise ValueError(f"Incomplete frame in {path}")


def _energies(path):
    if path.suffix == ".h5":
        import h5py
        with h5py.File(path, "r") as f:
            t, e = f["trajectory"], f["energy"]
            for i in range(int(f["frame_count"][()])):
                if e["present"][i]:
                    yield int(t["step"][i]), t["time"][i], [e[k][i] for k in ENERGY.split(",")[2:]]
    else:
        source = path.with_name(path.name.replace("trajectory.csv", "energy.csv"))
        for row in _table(source, ENERGY):
            yield int(row[0]), float(row[1]), list(map(float, row[2:]))


def energy(path):
    return np.asarray([[time, *values] for _, time, values in _energies(Path(path))]).reshape(-1, 6)


def rows(path, check_energy=False):
    previous = -1
    energies = _energies(Path(path))
    for step, time, data in _frames(Path(path)):
        if step <= previous or not np.isfinite(time):
            raise ValueError("Invalid trajectory step or time")
        previous = step
        if check_energy and next(energies, ())[:2] != (step, time):
            raise ValueError(f"Missing or mismatched energy at step {step}")
        yield data
    if check_energy and next(energies, None) is not None:
        raise ValueError("Extra energy rows")


def line(path, index):
    if Path(path).suffix == ".h5":
        import h5py
        with h5py.File(path, "r") as f:
            i = range(int(f["frame_count"][()]))[index]
            return _h5_row(f["trajectory"], i)
    if index < 0:
        return deque(rows(path), maxlen=-index)[index]
    for i, data in enumerate(rows(path)):
        if i == index:
            return data
    raise IndexError(index)


def all_rows(path):
    return np.stack(list(rows(path)))
