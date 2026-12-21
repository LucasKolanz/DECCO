#!/usr/bin/env python3
"""Compare sparse/dense recording trajectories within one welding mode."""
import argparse
import csv
from pathlib import Path
import numpy as np
from verification_physics_plots import load_stage, stage_indices, main, stage_constants, v2_reader


def align(reference_time, sample_time, values):
    """Interpolate dense samples only inside their saved time range."""
    reference_time, sample_time, values = map(np.asarray, (reference_time, sample_time, values))
    if (len(sample_time) < 2 or np.any(np.diff(sample_time) <= 0)
            or not np.all(np.isfinite(sample_time)) or not np.all(np.isfinite(values))):
        raise ValueError("Dense samples must be finite with strictly increasing times")
    mask = (reference_time >= sample_time[0]) & (reference_time <= sample_time[-1])
    flat = values.reshape(len(sample_time), -1)
    interpolated = np.column_stack([np.interp(reference_time[mask], sample_time, col) for col in flat.T])
    return mask, interpolated.reshape((mask.sum(),) + values.shape[1:])


def particles(folder, index, count, n):
    stage = v2_reader.find(folder, index)
    data = v2_reader.all_rows(stage) if stage else np.loadtxt(folder / f"{index}_simData.csv", delimiter=",", skiprows=1, ndmin=2)
    if data.shape != (count, 11*n) or not np.all(np.isfinite(data)):
        raise ValueError(f"Invalid particle snapshots in {folder}")
    return data.reshape(count, n, 11)


def run():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("data_folder", type=Path, help="recordingVerification_<attempt> directory")
    cli.add_argument("--mode", choices=("particles", "welded"), required=True)
    cli.add_argument("--output", type=Path, default=Path("recording_validation.png"))
    cli.add_argument("--save-data", type=Path)
    cli.add_argument("--no-show", action="store_true")
    args = cli.parse_args()
    if args.save_data and args.save_data.resolve() == args.output.resolve():
        cli.error("Figure and CSV destinations must differ")
    folders = [args.data_folder / f"{args.mode}_{cadence}" for cadence in ("sparse", "dense")]
    indices = [stage_indices(folder) for folder in folders]
    if indices[0] != indices[1] or len(indices[0]) != 1:
        raise ValueError("Expected one matching collision stage in each recording case")
    index = indices[0][0]
    sparse = load_stage(folders[0], index)
    dense = load_stage(folders[1], index, p_scale=sparse['p_scale'], l_scale=sparse['l_scale'])
    constants = [stage_constants(folder, index) for folder in folders]
    if not np.array_equal(*constants):
        raise ValueError("Sparse/dense particle constants differ; these are not a matched pair")
    states = [particles(folder, index, len(stage['time']), stage['n'])
              for folder, stage in zip(folders, (sparse, dense))]
    if not np.allclose(states[0][0], states[1][0], rtol=1e-12, atol=0):
        raise ValueError("Initial particle states differ; compare matching initial conditions")
    mask, interpolated = align(sparse['time'], dense['time'], states[1])
    if mask.sum() < 2:
        raise ValueError("Fewer than two sparse snapshots overlap the dense time range")
    times = sparse['time'][mask]
    delta = states[0][mask] - interpolated
    differences = [np.max(np.linalg.norm(delta[:, :, sl], axis=2), axis=1)
                   for sl in (slice(0,3), slice(7,10), slice(3,6))]
    for key, scale in (("p", sparse['p_scale']), ("angular", sparse['l_scale'])):
        _, interp = align(sparse['time'], dense['time'], dense[key])
        differences.append(np.linalg.norm(sparse[key][mask] - interp, axis=1)/scale)
    _, interp = align(sparse['time'], dense['time'], dense['energy'])
    differences.append(np.abs(sparse['energy'][mask] - interp))
    nearest = np.min(np.abs(times[:, None] - dense['time'][None, :]), axis=1)
    print(f"{args.mode}: sparse range {sparse['time'][0]:.8e}..{sparse['time'][-1]:.8e} s; "
          f"dense range {dense['time'][0]:.8e}..{dense['time'][-1]:.8e} s")
    print(f"Compared {mask.sum()}/{len(mask)} sparse snapshots; max nearest-time gap {nearest.max():.8e} s.")
    print("Dense data are linearly interpolated. Differences include interpolation error; no pass/fail threshold is applied.")
    print("Saved ranges alone do not prove completion; check simulation logs for early termination.")
    import matplotlib
    if args.no_show:
        matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(3, 2, figsize=(12,10), sharex=True, layout='constrained')
    labels = ['Max particle position difference (cm)', 'Max particle velocity difference (cm/s)',
              'Max particle spin difference (rad/s)', 'Linear momentum vector difference / P*',
              'Angular momentum vector difference / L*', 'Absolute total energy difference (erg)']
    for ax, values, label in zip(axes.flat, differences, labels):
        ax.plot(times, values, 'o-', color='#0072B2', markersize=3)
        ax.set_ylabel(label)
        ax.grid(alpha=.25)
        ax.ticklabel_format(style='sci', axis='both', scilimits=(-2,2), useOffset=False)
    for ax in axes[-1]:
        ax.set_xlabel('Simulation time (s)')
    fig.suptitle(f'Recording verification: {args.mode}\nSparse minus dense interpolated at sparse times; dots = compared snapshots')
    args.output.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.output, dpi=200)
    if args.save_data:
        args.save_data.parent.mkdir(parents=True, exist_ok=True)
        with args.save_data.open('w', newline='') as stream:
            writer = csv.writer(stream)
            writer.writerow(['time_s','nearest_dense_time_gap_s','max_position_difference_cm',
                             'max_velocity_difference_cm_s','max_spin_difference_rad_s',
                             'P_vector_difference_normalized','L_vector_difference_normalized','energy_difference_erg'])
            writer.writerows(zip(times, nearest, *differences))
    if not args.no_show:
        plt.show()
    plt.close(fig)


if __name__ == '__main__':
    main(run)
