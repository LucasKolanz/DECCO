#!/bin/bash
set -euo pipefail
script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
# Examples: bash VerificationTesting/run_tests.sh -j 4 --attempt-id 2
#           bash VerificationTesting/run_tests.sh 4 --attempt-id 2
exec "${PYTHON:-python3}" "$script_dir/run_verification_jobs.py" "$@"
