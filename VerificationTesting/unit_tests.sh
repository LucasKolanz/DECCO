#!/bin/bash
# Run from anywhere: bash /path/to/DECCO/VerificationTesting/unit_tests.sh
set -euo pipefail

script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
project_dir="$(cd -- "$script_dir/.." && pwd)"
python="${PYTHON:-python3}"

cpp_tests=(
    check-data-io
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

printf '\nRunning C++ unit/regression tests...\n'
make -C "$project_dir/Collider" "${cpp_tests[@]}"

printf '\nRunning Python unit tests...\n'
"$python" -m unittest discover -s "$script_dir" -p 'test_*.py' -v

printf '\nAll installed unit tests passed.\n'



