"""Prepare non-welded head-on and off-axis aggregate collisions."""

from verification_jobs import collision_arguments, collision_input, main, parser, prepare_jobs


def prepare():
    cli = parser(__doc__)
    collision_arguments(cli)
    args = cli.parse_args()
    base = collision_input(args)
    cases = {
        "head_on": dict(base, impactParameter=0.0),
        "off_axis": dict(base, impactParameter=0.5),
    }
    prepare_jobs(args, "collisionVerification", cases, [
        "Check finite positions, velocities and energies and unchanged particle masses/count.",
        "Measure linear/angular momentum drift using absolute scales when initial momentum is near zero.",
        "Confirm contact occurs; compare contact history, energy loss and final structure with a saved baseline.",
        "TODO: choose tolerances from a trusted run; dissipative collisions need not conserve total energy.",
    ])


if __name__ == "__main__":
    main(prepare)
