#!/usr/bin/env python3
"""Plot normalized total momentum, vector drift, and energy for one collision case."""

from verification_physics_plots import load_stage, main, parser, plot, stage_indices


def run():
    cli = parser(__doc__, "collision_validation.png")
    cli.add_argument("--data-index", type=int, default=-1, help="Stage index (-1: largest available).")
    args = cli.parse_args()
    indices = stage_indices(args.data_folder)
    index = indices[-1] if args.data_index == -1 else args.data_index
    if index not in indices:
        cli.error(f"Index {index} not found; available: {indices}")
    stage = load_stage(args.data_folder, index, args.first_line, args.steps, args.p_scale, args.l_scale)
    plot([stage], args)


if __name__ == "__main__":
    main(run)
