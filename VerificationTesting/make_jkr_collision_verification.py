"""Prepare welded and non-welded JKR collisions for both supported materials."""

from verification_jobs import collision_arguments, collision_input, main, parser, prepare_jobs


def prepare():
    cli = parser(__doc__)
    collision_arguments(cli)
    cli.add_argument('--particles-only', action='store_true')
    args = cli.parse_args()
    base = collision_input(args)
    cases = {}
    for material in ("quartz", "amorphousCarbon"):
        for mode, weld in (("particles", "false"), ("welded", "true")):
            if args.particles_only and mode == "welded":
                continue
            cases[f"{material}_{mode}"] = dict(base, contactModel="wada", attractionModel="none",
                                                material=material, weld=weld)
    prepare_jobs(args, "jkrCollisionVerification", cases, [
        "Check finite positions, velocities and energies and unchanged particle masses/count.",
        "Measure linear/angular momentum drift using absolute scales when initial momentum is near zero.",
        "Confirm contact occurs; compare contact history, energy loss and final structure with a saved baseline.",
        "For welded runs, check that each aggregate preserves its internal pairwise separations.",
        "TODO: choose tolerances for each material and welding mode from trusted runs; dissipative collisions need not conserve total energy.",
    ])


if __name__ == "__main__":
    main(prepare)
