"""Settings and physical acceptance checks for the short JKR collision suite."""

QUICK_SIZE = 5
QUICK_DURATION = 2e-5
JKR_CASES = ("quartz_particles", "amorphousCarbon_particles")


def check_baseline_size(jobs, attempt, size):
    """Catch a quick/full mismatch before launching expensive simulations."""
    for case in JKR_CASES:
        folder = jobs / f"jkrCollisionVerification_{attempt}" / case
        n = 2 * size
        if not (folder / "timing.txt").is_file() or not any(
                (folder / f"{n}_{suffix}").is_file() for suffix in ("trajectory.csv", "data.h5")):
            raise ValueError(f"Expected a completed {size}+{size} v2 baseline at {folder}. "
                             "Use separate attempt IDs for quick and full JKR runs.")


def check_contact(constants, states, times, steps):
    """Require observed contact between the original target and projectile."""
    import numpy as np

    n = QUICK_SIZE
    if len(constants) != 2*n or np.any(constants[:, :2] <= 0):
        raise ValueError("Expected ten particles with positive radii and masses")
    if steps[0] != 0 or times[0] != 0 or not np.isclose(
            times[-1], QUICK_DURATION, rtol=1e-3, atol=0):
        raise ValueError("Expected the complete 20 microsecond quick JKR trajectory from step zero")

    # Collider merges target first and projectile second. Both unwelded
    # aggregates use group 0, so group IDs cannot identify the two bodies.
    pos = states[:, :, :3]
    delta = pos[:, :n, None, :] - pos[:, None, n:, :]
    radii = constants[:, 0]
    gaps = np.linalg.norm(delta, axis=-1) - (radii[:n, None] + radii[None, n:])
    minimum = gaps.min(axis=(1, 2))
    if minimum[0] < 0:
        raise ValueError("Target and projectile already overlap at initialization")
    hits = np.flatnonzero(minimum < 0)
    if not len(hits):
        raise ValueError(f"No cross-aggregate overlap in saved frames "
                         f"(minimum surface gap {minimum.min():.6g} cm). "
                         "A brief impact between saves may have been missed.")
    if hits[0] == len(times) - 1:
        raise ValueError("First overlap is in the last frame, with no post-contact evolution")
    return int(hits[0]), float(minimum.min())
