#!/bin/bash
set -euo pipefail
script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
# Use --data-schema v2 --include-jkr for non-welded JKR cases with both materials.
# Use --data-schema v2 --quick-jkr for shorter 5-on-5 collisions with both materials.
# Examples: bash VerificationTesting/run_tests.sh -j 4 --attempt-id 2
#           bash VerificationTesting/run_tests.sh 4 --attempt-id 2
exec "${PYTHON:-python3}" "$script_dir/run_verification_jobs.py" "$@"
