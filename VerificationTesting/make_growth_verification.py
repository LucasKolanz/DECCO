"""Prepare small BPCA and symmetric BCCA growth runs without external aggregates."""

from verification_jobs import base_input, main, parser, positive_int, prepare_jobs


def prepare():
    cli = parser(__doc__)
    cli.set_defaults(speed=1.0, tot_time=2.5e-4)
    cli.add_argument("-N", "--num-particles", type=positive_int, default=8,
                     help="Final size; a power of two >=4 when including symmetric BCCA.")
    cli.add_argument("--mode", choices=("both", "BPCA", "BCCA"), default="both")
    args = cli.parse_args()
    if args.num_particles < 3:
        cli.error("--num-particles must exceed the initial two-particle seed")
    if args.mode != "BPCA" and args.num_particles & (args.num_particles - 1):
        cli.error("symmetric BCCA requires --num-particles to be a power of two")
    base = base_input(args)
    base.update(N=args.num_particles, genBalls=2, symmetric="true", impactParameter=0.0)
    modes = ("BPCA", "BCCA") if args.mode == "both" else (args.mode,)
    prepare_jobs(args, "growthVerification", {mode: dict(base, simType=mode) for mode in modes}, [
        "Check that the final particle count reaches N and that all state/energy values are finite.",
        "Check BPCA increments by one and symmetric BCCA doubles the particle count.",
        "Check retained mass and connectedness after each successful addition.",
        "Compare final geometry and per-stage output with a saved same-seed baseline.",
        "TODO: tune per-collision duration/speed if this seed does not stick, and set tolerances.",
    ])


if __name__ == "__main__":
    main(prepare)
