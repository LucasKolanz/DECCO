"""Prepare sparse/dense recording pairs with identical physical initial conditions."""

from verification_jobs import collision_arguments, collision_input, main, parser, positive_int, prepare_jobs


def prepare():
    cli = parser(__doc__)
    collision_arguments(cli)
    cli.add_argument("--sparse-writes", type=positive_int, default=10)
    args = cli.parse_args()
    if args.sparse_writes >= args.num_writes:
        cli.error("--sparse-writes must be less than --num-writes (the dense case)")
    base = collision_input(args)
    cases = {}
    for label, weld in (("particles", "false"), ("welded", "true")):
        for cadence, writes in (("sparse", args.sparse_writes), ("dense", args.num_writes)):
            cases[f"{label}_{cadence}"] = dict(base, weld=weld, timeResolution=args.tot_time / writes)
    prepare_jobs(args, "recordingVerification", cases, [
        "Compare sparse/dense runs within each physics mode, not welded against non-welded.",
        "Compare positions, velocities and angular velocities at matching physical times.",
        "Check finite energy/momentum data and welded intragroup pair-distance preservation.",
        "TODO: match times from energy output; dt rounding can produce different last saved times.",
        "TODO: set numerical tolerances; detect early termination before comparing trajectories.",
    ])


if __name__ == "__main__":
    main(prepare)
