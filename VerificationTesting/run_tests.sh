#!/bin/bash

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
