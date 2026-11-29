#!/usr/bin/env bash
set -euo pipefail
: "${GERANIUM_DELIVERY_SUPPORT_RELEASE_APPROVED:?Root must approve chemistry and fresh shared-host audit}"
test "$(hostname -s | tr "[:upper:]" "[:lower:]")" = geranium
cd /data/jpc/covalent-enzyme-design
export PYTHONPATH=/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/global_support_target_review_20261128/source/src
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export CUDA_VISIBLE_DEVICES=
job_root=/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/additional_sampling_20261126/delivery_support_extension_20261128/job
mkdir "$job_root"
pids=()
prepared_sha256=de2ae3b2c410e68243d246eab7fc8699f32a20c7735d484d60d5c4c8759b637c
nice -n 5 /data/jpc/code/ambertools26/venv/bin/python /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/global_support_target_review_20261128/run_delivery.py --prepared /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/additional_sampling_20261126/delivery_support_extension_20261128/prepared.json --label delivery_support_c1_d013 --sha256 "$prepared_sha256" > "$job_root/delivery_support_c1_d013.log" 2>&1 &
pids+=("$!")
nice -n 5 /data/jpc/code/ambertools26/venv/bin/python /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/global_support_target_review_20261128/run_delivery.py --prepared /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/additional_sampling_20261126/delivery_support_extension_20261128/prepared.json --label delivery_support_c1_d012 --sha256 "$prepared_sha256" > "$job_root/delivery_support_c1_d012.log" 2>&1 &
pids+=("$!")
nice -n 5 /data/jpc/code/ambertools26/venv/bin/python /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/global_support_target_review_20261128/run_delivery.py --prepared /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/additional_sampling_20261126/delivery_support_extension_20261128/prepared.json --label delivery_support_c2_d013 --sha256 "$prepared_sha256" > "$job_root/delivery_support_c2_d013.log" 2>&1 &
pids+=("$!")
nice -n 5 /data/jpc/code/ambertools26/venv/bin/python /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/global_support_target_review_20261128/run_delivery.py --prepared /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/additional_sampling_20261126/delivery_support_extension_20261128/prepared.json --label delivery_support_c2_d014 --sha256 "$prepared_sha256" > "$job_root/delivery_support_c2_d014.log" 2>&1 &
pids+=("$!")
result=0
for pid in "${pids[@]}"; do
  if wait "$pid"; then :; else result=1; fi
done
exit "$result"
