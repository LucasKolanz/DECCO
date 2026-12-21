"""Momentum/energy diagnostics for the CSV verification job generators.

P = sum(m*v); L = sum(r cross m*v + I*w), in the saved inertial frame.
Scales are fixed at the first selected snapshot, separately for each stage:
P_star = sum(m*|v|); L_star = R_star*P_star + sum(I*|w|), where R_star is
the initial maximum monomer surface distance from the center of mass.
Neither denominator uses net initial momentum, which can vanish.
"""

import argparse
import csv
from pathlib import Path
import sys
from contextlib import nullcontext
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "utilities"))
import v2_reader

import numpy as np


def parser(description, output):
    cli = argparse.ArgumentParser(description=description)
    cli.add_argument("data_folder", type=Path, help="One case directory containing DECCO CSV or v2 HDF5 output.")
    cli.add_argument("--output", type=Path, default=Path(output), help="Momentum figure filename.")
    cli.add_argument("--energy-output", type=Path, help="Default: <output stem>_energy.<extension>.")
    cli.add_argument("--save-data", type=Path, help="Optional CSV with every plotted series and its scales.")
    cli.add_argument("--no-show", action="store_true", help="Use a headless backend; save without opening windows.")
    cli.add_argument("--first-line", type=int, default=0, help="First saved snapshot; also sets each stage's baseline.")
    cli.add_argument("--steps", type=int, default=-1, help="Saved snapshots per stage (-1: all remaining).")
    cli.add_argument("--p-scale", type=float, help="Override P_star in g cm/s (same override for every stage).")
    cli.add_argument("--l-scale", type=float, help="Override L_star in g cm^2/s (same override for every stage).")
    return cli


def stage_indices(folder):
    indices = sorted({int(match[1]) for path in folder.iterdir()
                      if (match := v2_reader.STAGE.fullmatch(path.name)) and not match[2]
                      and (path.suffix == ".csv" or v2_reader.is_v2(path))})
    if not indices:
        raise ValueError(f"No CSV or v2 HDF5 trajectories in {folder}")
    return indices


def stage_constants(folder, index):
    path = v2_reader.find(folder, index)
    if path:
        return v2_reader.constants(path)
    return np.loadtxt(Path(folder) / f"{index}_constants.csv", delimiter=",", ndmin=2)


def load_stage(folder, index, first=0, steps=-1, p_scale=None, l_scale=None):
    """Stream particle snapshots; retain only time-series diagnostics in memory."""
    if first < 0 or (steps != -1 and steps < 2):
        raise ValueError("--first-line must be >=0 and --steps must be -1 or >=2")
    for name, scale in (("p-scale", p_scale), ("l-scale", l_scale)):
        if scale is not None and (not np.isfinite(scale) or scale <= 0):
            raise ValueError(f"--{name} must be finite and positive")
    prefix = Path(folder) / str(index)
    stage = v2_reader.find(folder, index)
    constants = stage_constants(folder, index)
    if constants.shape[1] != 3 or not len(constants) or not np.all(np.isfinite(constants)):
        raise ValueError(f"Stage {index}: expected finite radius,mass,moi constants")
    radius, mass, moi = constants.T
    if np.any(constants <= 0):
        raise ValueError(f"Stage {index}: radius, mass and intrinsic moment must be positive")
    n = len(mass)
    if stage:
        energy = v2_reader.energy(stage)
    else:
        energy_path = Path(str(prefix) + "_energy.csv")
        with energy_path.open() as stream:
            if next(csv.reader(stream)) != ["Time", "PE", "KE", "E", "p", "L"]:
                raise ValueError(f"Unexpected energy header: {energy_path}")
        energy = np.loadtxt(energy_path, delimiter=",", skiprows=1, ndmin=2)
    if energy.shape[1] != 6 or len(energy) < 2 or not np.all(np.isfinite(energy)):
        raise ValueError(f"Stage {index}: need >=2 finite energy rows with six columns")
    if np.any(np.diff(energy[:, 0]) <= 0):
        raise ValueError(f"Stage {index}: saved times must strictly increase")
    stop = len(energy) if steps == -1 else first + steps
    if stop > len(energy) or stop - first < 2:
        raise ValueError(f"Stage {index}: requested snapshots unavailable (have {len(energy)})")

    total_p, total_l = [], []
    initial = None
    with (nullcontext() if stage else Path(str(prefix) + "_simData.csv").open()) as stream:
        if stage:
            reader = v2_reader.rows(stage, check_energy=True)
        else:
            reader = csv.reader(stream)
            expected = [f"{name}{i}" for i in range(n)
                        for name in ("x", "y", "z", "wx", "wy", "wz", "wmag", "vx", "vy", "vz", "bound")]
            if next(reader) != expected:
                raise ValueError(f"Stage {index}: unexpected particle column layout")
        count = 0
        for line, row in enumerate(reader):
            count += 1
            values = np.asarray(row, dtype=float)
            if values.size != 11 * n or not np.all(np.isfinite(values)):
                raise ValueError(f"Stage {index}, snapshot {line}: malformed or nonfinite particle data")
            if not first <= line < stop:
                continue
            state = values.reshape(n, 11)
            pos, spin, vel = state[:, :3], state[:, 3:6], state[:, 7:10]
            particle_p = mass[:, None] * vel
            if initial is None:
                com = np.sum(mass[:, None] * pos, axis=0) / mass.sum()
                extent = np.max(np.linalg.norm(pos - com, axis=1) + radius)
                natural_p_scale = np.sum(np.linalg.norm(particle_p, axis=1))
                initial = (natural_p_scale, extent * natural_p_scale + np.sum(moi * np.linalg.norm(spin, axis=1)))
            total_p.append(np.sum(particle_p, axis=0))
            total_l.append(np.sum(np.cross(pos, particle_p) + moi[:, None] * spin, axis=0))
    if count != len(energy):
        raise ValueError(f"Stage {index}: {count} particle rows but {len(energy)} energy rows; wait for the run to finish")
    p_scale = initial[0] if p_scale is None else p_scale
    l_scale = initial[1] if l_scale is None else l_scale
    if not np.isfinite(p_scale) or not np.isfinite(l_scale) or p_scale <= 0 or l_scale <= 0:
        raise ValueError(f"Stage {index}: zero/invalid initial momentum scale; provide positive --p-scale and --l-scale")
    p, angular = np.asarray(total_p), np.asarray(total_l)
    selected = energy[first:stop]
    return dict(index=index, n=n, time=selected[:, 0], elapsed=selected[:, 0] - selected[0, 0],
                p=p, angular=angular, p_scale=p_scale, l_scale=l_scale,
                p_norm=np.linalg.norm(p, axis=1) / p_scale,
                l_norm=np.linalg.norm(angular, axis=1) / l_scale,
                p_drift=np.linalg.norm(p - p[0], axis=1) / p_scale,
                l_drift=np.linalg.norm(angular - angular[0], axis=1) / l_scale,
                pe=selected[:, 1], ke=selected[:, 2], energy=selected[:, 3])


def save_data(path, stages):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["stage", "N", "time_s", "elapsed_s", "P_scale_g_cm_per_s", "L_scale_g_cm2_per_s",
                         "Px", "Py", "Pz", "Lx", "Ly", "Lz", "P_normalized", "L_normalized",
                         "P_vector_drift", "L_vector_drift", "PE_erg", "KE_erg", "E_erg"])
        for stage in stages:
            for j, time in enumerate(stage["time"]):
                writer.writerow([stage["index"], stage["n"], time, stage["elapsed"][j],
                                 stage["p_scale"], stage["l_scale"], *stage["p"][j], *stage["angular"][j],
                                 *[stage[key][j] for key in ("p_norm", "l_norm", "p_drift", "l_drift", "pe", "ke", "energy")]])


def plot(stages, args, growth=False):
    # Select the backend before pyplot is imported (works on clusters without DISPLAY).
    import matplotlib
    if args.no_show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    energy_output = args.energy_output or args.output.with_name(args.output.stem + "_energy" + args.output.suffix)
    destinations = [args.output, energy_output] + ([args.save_data] if args.save_data else [])
    if len({path.resolve() for path in destinations}) != len(destinations):
        raise ValueError("Momentum, energy and data output paths must be different")
    colors = ("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#000000")
    markers = ("o", "s", "^", "D", "v", "P", "X")
    styles = ("-", "--", "-.", ":")
    with plt.rc_context({"font.size": 11}):
        momentum_fig, axes = plt.subplots(2, 2, figsize=(11, 8), sharex=True, layout="constrained")
        energy_fig, energy_axes = plt.subplots(3, 1, figsize=(11, 9), sharex=True, layout="constrained")
        labels = (r"$|\mathbf{P}(t)|/P_*$", r"$|\mathbf{L}(t)|/L_*$",
                  r"$|\mathbf{P}(t)-\mathbf{P}(0)|/P_*$", r"$|\mathbf{L}(t)-\mathbf{L}(0)|/L_*$")
        for i, stage in enumerate(stages):
            style = dict(color=colors[i % len(colors)], linestyle=styles[i % len(styles)],
                         marker=markers[i % len(markers)], markevery=max(1, len(stage["time"]) // 12),
                         markersize=3, linewidth=1.1,
                         label=f"Stage {stage['index']} (N={stage['n']})")
            x = stage["elapsed"] if growth else stage["time"]
            for ax, key in zip(axes.flat, ("p_norm", "l_norm", "p_drift", "l_drift")):
                ax.plot(x, stage[key], **style)
            for ax, key in zip(energy_axes, ("ke", "pe", "energy")):
                ax.plot(x, stage[key], **style)
            print(f"Stage {stage['index']}: N={stage['n']}, P*={stage['p_scale']:.8e} g cm/s, "
                  f"L*={stage['l_scale']:.8e} g cm^2/s; max drift P={max(stage['p_drift']):.6e}, "
                  f"L={max(stage['l_drift']):.6e}")
        for ax, label in zip(axes.flat, labels):
            ax.set_ylabel(label)
        for ax, label in zip(energy_axes, ("Kinetic energy (erg)", "Potential energy (erg)", "Total energy (erg)")):
            ax.set_ylabel(label)
        for ax in [*axes.flat, *energy_axes]:
            ax.grid(alpha=0.25)
            ax.ticklabel_format(axis="both", style="sci", scilimits=(-2, 2), useMathText=True, useOffset=False)
        xlabel = "Simulation time (s)"
        if growth:
            xlabel = "Time since stage start (s)" if args.first_line == 0 else "Time since first selected snapshot (s)"
        for ax in axes[-1]:
            ax.set_xlabel(xlabel)
        energy_axes[-1].set_xlabel(xlabel)
        title = ("Growth" if growth else "Collision") + " verification: " + args.data_folder.name
        momentum_fig.suptitle(title + "\nFixed initial characteristic scales; drift is a vector difference")
        energy_fig.suptitle(title + "\nEnergy evolution (dissipative dynamics need not conserve mechanical energy)")
        for fig, ax in ((momentum_fig, axes[0, 0]), (energy_fig, energy_axes[0])):
            handles, names = ax.get_legend_handles_labels()
            fig.legend(handles, names, loc="outside lower center", ncol=min(3, len(stages)), fontsize=9)
        for fig, path in ((momentum_fig, args.output), (energy_fig, energy_output)):
            path.parent.mkdir(parents=True, exist_ok=True)
            fig.savefig(path, dpi=200)
            print(f"Plot saved to {path}")
        if args.save_data:
            save_data(args.save_data, stages)
            print(f"Numerical data saved to {args.save_data}")
        if not args.no_show:
            plt.show()
        plt.close(momentum_fig)
        plt.close(energy_fig)


def main(entrypoint):
    try:
        entrypoint()
    except (ValueError, OSError, StopIteration) as error:
        raise SystemExit(f"Verification plot error: {error}") from error
