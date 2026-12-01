#!/bin/bash
set -euo pipefail

script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"



# #welding verification tests (big)
# python3 "$script_dir"/make_weld_verification.py -r \
# 	--num-writes 500 \
# 	--N-collide 150 \
# 	--tot-time 0.00025 \
# 	--num-threads 16 \
# 	--attempt-id 0

#welding verification tests (small)
python3 "$script_dir"/make_weld_verification.py -r \
	--num-writes 50 \
	--N-collide 15 \
	--tot-time 0.00008\
	--num-threads 1 \
	--attempt-id 1 \
	--compute local

#big box verification tests
#big box periodic test
# python3 "$script_dir"/make_big_box_periodic_verification.py -r

# Additional full-simulation verification cases.
# Like the welding command above, -r launches them. Remove -r to prepare only.
# Set --data-dir, or --projectile/--target, if the welding testData paths differ.
# Use a new --attempt-id to retain results from a previous code version.
python3 "$script_dir"/make_collision_verification.py -r \
	--num-writes 50 --N-collide 15 --tot-time 0.00008 \
	--num-threads 1 --attempt-id 1 --compute local

python3 "$script_dir"/make_growth_verification.py -r \
	--num-writes 50 --num-particles 8 --tot-time 0.00025 \
	--num-threads 1 --attempt-id 1 --compute local

python3 "$script_dir"/make_recording_verification.py -r \
	--num-writes 50 --sparse-writes 10 --N-collide 15 --tot-time 0.00008 \
	--num-threads 1 --attempt-id 1 --compute local
