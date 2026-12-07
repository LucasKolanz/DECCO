#!/bin/bash
set -euo pipefail

script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
path=$(jq -r '.data_directory' "$script_dir/../default_files/default_input.json")

# #big weld verification
# python3 gen_weld_verification_plots.py  "$path"/testJobs/weldCollisionVerification_0 \
# 	--output weld_validation.png \
#     --save-data weld_validation.csv
#small weld verification
python3 "$script_dir"/gen_weld_verification_plots.py  "$path"/testJobs/weldCollisionVerification_1 \
	--output small_weld_validation.png \
    --save-data small_weld_validation.csv

# Match the attempt ID in run_tests.sh. Each collision case gets its own figures;
# each growth mode overlays all of its saved stages on the same axes.
attempt_id=2
for case in head_on off_axis; do
    python3 "$script_dir"/gen_collision_verification_plots.py \
        "$path/testJobs/collisionVerification_${attempt_id}/$case" \
        --output "collision_${case}_validation.png" \
        --save-data "collision_${case}_validation.csv" 
done

# Use the same normalized momentum, vector drift and energy plots for JKR.
# for material in quartz amorphousCarbon; do
#     for mode in particles welded; do
#         python3 "$script_dir"/gen_collision_verification_plots.py \
#             "$path/testJobs/jkrCollisionVerification_${attempt_id}/${material}_${mode}" \
#             --output "jkr_collision_${material}_${mode}_validation.png" \
#             --save-data "jkr_collision_${material}_${mode}_validation.csv"
#     done
# done

for mode in BPCA BCCA; do
    python3 "$script_dir"/gen_growth_verification_plots.py \
        "$path/testJobs/growthVerification_${attempt_id}/$mode" \
        --output "growth_${mode}_validation.png" \
        --save-data "growth_${mode}_validation.csv" 
done



# python3 gen_big_box_verification_plots.py "$path"/testJobs/bigboxVerificationPeriodic_0/N_100/B_3.000e-03/T_3/ \
#     --output big_box_periodic_validation.png \
#     --save-data big_box_periodic_validation.csv




# Recording cadence must not change trajectories within a physics mode.
for mode in particles welded; do
    python3 "$script_dir"/gen_recording_verification_plots.py \
        "$path/testJobs/recordingVerification_${attempt_id}" --mode "$mode" \
        --output "recording_${mode}_validation.png" \
        --save-data "recording_${mode}_validation.csv"
done
