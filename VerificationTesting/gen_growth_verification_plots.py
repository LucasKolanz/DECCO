#!/usr/bin/env python3
"""Overlay every saved growth stage on common momentum and energy plots."""

from verification_physics_plots import load_stage, main, parser, plot, stage_indices


def run():
    cli = parser(__doc__, "growth_validation.png")
    cli.add_argument("--stages", type=int, nargs="+", help="Optional subset of stage indices (default: all).")
    args = cli.parse_args()
    indices = stage_indices(args.data_folder)
    selected = sorted(set(args.stages)) if args.stages is not None else indices
    missing = sorted(set(selected) - set(indices))
    if missing:
        cli.error(f"Stages not found: {missing}; available: {indices}")
    stages = [load_stage(args.data_folder, index, args.first_line, args.steps, args.p_scale, args.l_scale)
              for index in selected]
    plot(stages, args, growth=True)


if __name__ == "__main__":
    main(run)
