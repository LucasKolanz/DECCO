#!/bin/bash
# Run from anywhere: bash /path/to/DECCO/VerificationTesting/unit_tests.sh
set -euo pipefail

script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
project_dir="$(cd -- "$script_dir/.." && pwd)"
python="${PYTHON:-python3}"

cpp_tests=(
    check-config-io
    check-rigid-body
    check-rigid-dynamics
    check-step-recording
    check-collision-setup
)

# This refactor may not yet be merged into the checkout being tested.
if [[ -f "$script_dir/test_timestep_control.cpp" ]]; then
    cpp_tests+=(check-timestep-control)
else
    printf '%s\n' 'Note: timestep-control tests are not installed in this checkout.'
fi

printf '\nRunning C++ unit/regression tests...\n'
make -C "$project_dir/Collider" "${cpp_tests[@]}"

printf '\nRunning Python unit tests...\n'
"$python" -m unittest discover -s "$script_dir" -p 'test_*.py' -v

printf '\nAll installed unit tests passed.\n'



