#!/bin/bash
# Run from anywhere: bash /path/to/DECCO/VerificationTesting/unit_tests.sh
set -euo pipefail

script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
project_dir="$(cd -- "$script_dir/.." && pwd)"
python="${PYTHON:-python3}"

data_tests=(check-data-io check-restart check-stage-io check-conversion)
collider_tests=(
    check-rng-state
    check-ball-group-storage
    check-config-io
    check-rigid-body
    check-rigid-dynamics
    check-step-recording
    check-collision-setup
    check-collision-placement
    check-jkr-initialization
    check-initial-forces
    check-simulation-initialization
    check-constructor-dispatch
    check-simulation-runner
    check-cpu-step
    check-contact-forces
    check-motion-integration
    check-particle-initialization
    check-aggregate-properties
    check-aggregate-metadata
    check-potential-energy
    check-aggregate-transformations
    check-speed-estimation
    check-timestep-control
)

usage() {
    printf 'Usage: bash %s [all|collider|data|utilities|python]\n' "${0##*/}"
}

if (( $# > 1 )); then
    usage >&2
    exit 2
fi

suite="${1:-all}"
case "${suite,,}" in
    all) cpp_tests=(check-utilities "${data_tests[@]}" "${collider_tests[@]}") ;;
    collider|collider/) cpp_tests=("${collider_tests[@]}") ;;
    data|data/) cpp_tests=("${data_tests[@]}") ;;
    utilities|utilities/) cpp_tests=(check-utilities) ;;
    python) cpp_tests=() ;;
    -h|--help) usage; exit 0 ;;
    *) usage >&2; exit 2 ;;
esac

if (( ${#cpp_tests[@]} )); then
    printf '\nRunning C++ unit/regression tests (%s)...\n' "$suite"
    make -C "$project_dir/Collider" -j12 "${cpp_tests[@]}"
fi

if [[ ${suite,,} == all || ${suite,,} == python ]]; then
    printf '\nRunning Python unit tests...\n'
    "$python" -m unittest discover -s "$script_dir" -p 'test_*.py' -v
fi

printf '\nSelected unit tests passed (%s).\n' "$suite"
