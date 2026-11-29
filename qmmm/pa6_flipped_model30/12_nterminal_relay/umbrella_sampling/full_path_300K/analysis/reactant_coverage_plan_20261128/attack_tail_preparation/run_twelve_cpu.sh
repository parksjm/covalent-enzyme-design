#!/usr/bin/env bash
set -euo pipefail
: "${GERANIUM_ATTACK_TAIL_RELEASE_APPROVED:?Root must approve chemistry and fresh shared-host audit}"
test "$(hostname -s | tr "[:upper:]" "[:lower:]")" = geranium
cd /data/jpc/covalent-enzyme-design
export PYTHONPATH=/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/reactant_coverage_plan_20261128/attack_tail_preparation/source/src
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export CUDA_VISIBLE_DEVICES=
job_root=/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/activation_support_boundary_20261128/attack_tail_extension/job
mkdir "$job_root"
pids=()
prepared_sha256=$(cat /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/activation_support_boundary_20261128/attack_tail_extension/prepared.sha256)
nice -n 5 /data/jpc/code/ambertools26/venv/bin/python /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/reactant_coverage_plan_20261128/attack_tail_preparation/run_attack_tail.py --prepared /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/activation_support_boundary_20261128/attack_tail_extension/prepared.json --label attack_tail_01_original_es --sha256 "$prepared_sha256" > "$job_root/attack_tail_01_original_es.log" 2>&1 &
pids+=("$!")
nice -n 5 /data/jpc/code/ambertools26/venv/bin/python /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/reactant_coverage_plan_20261128/attack_tail_preparation/run_attack_tail.py --prepared /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/activation_support_boundary_20261128/attack_tail_extension/prepared.json --label attack_tail_01_dominant_es --sha256 "$prepared_sha256" > "$job_root/attack_tail_01_dominant_es.log" 2>&1 &
pids+=("$!")
nice -n 5 /data/jpc/code/ambertools26/venv/bin/python /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/reactant_coverage_plan_20261128/attack_tail_preparation/run_attack_tail.py --prepared /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/activation_support_boundary_20261128/attack_tail_extension/prepared.json --label attack_tail_02_original_es --sha256 "$prepared_sha256" > "$job_root/attack_tail_02_original_es.log" 2>&1 &
pids+=("$!")
nice -n 5 /data/jpc/code/ambertools26/venv/bin/python /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/reactant_coverage_plan_20261128/attack_tail_preparation/run_attack_tail.py --prepared /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/activation_support_boundary_20261128/attack_tail_extension/prepared.json --label attack_tail_02_dominant_es --sha256 "$prepared_sha256" > "$job_root/attack_tail_02_dominant_es.log" 2>&1 &
pids+=("$!")
nice -n 5 /data/jpc/code/ambertools26/venv/bin/python /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/reactant_coverage_plan_20261128/attack_tail_preparation/run_attack_tail.py --prepared /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/activation_support_boundary_20261128/attack_tail_extension/prepared.json --label attack_tail_03_original_es --sha256 "$prepared_sha256" > "$job_root/attack_tail_03_original_es.log" 2>&1 &
pids+=("$!")
nice -n 5 /data/jpc/code/ambertools26/venv/bin/python /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/reactant_coverage_plan_20261128/attack_tail_preparation/run_attack_tail.py --prepared /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/activation_support_boundary_20261128/attack_tail_extension/prepared.json --label attack_tail_03_dominant_es --sha256 "$prepared_sha256" > "$job_root/attack_tail_03_dominant_es.log" 2>&1 &
pids+=("$!")
nice -n 5 /data/jpc/code/ambertools26/venv/bin/python /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/reactant_coverage_plan_20261128/attack_tail_preparation/run_attack_tail.py --prepared /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/activation_support_boundary_20261128/attack_tail_extension/prepared.json --label attack_tail_04_original_es --sha256 "$prepared_sha256" > "$job_root/attack_tail_04_original_es.log" 2>&1 &
pids+=("$!")
nice -n 5 /data/jpc/code/ambertools26/venv/bin/python /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/reactant_coverage_plan_20261128/attack_tail_preparation/run_attack_tail.py --prepared /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/activation_support_boundary_20261128/attack_tail_extension/prepared.json --label attack_tail_04_dominant_es --sha256 "$prepared_sha256" > "$job_root/attack_tail_04_dominant_es.log" 2>&1 &
pids+=("$!")
nice -n 5 /data/jpc/code/ambertools26/venv/bin/python /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/reactant_coverage_plan_20261128/attack_tail_preparation/run_attack_tail.py --prepared /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/activation_support_boundary_20261128/attack_tail_extension/prepared.json --label attack_tail_05_original_es --sha256 "$prepared_sha256" > "$job_root/attack_tail_05_original_es.log" 2>&1 &
pids+=("$!")
nice -n 5 /data/jpc/code/ambertools26/venv/bin/python /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/reactant_coverage_plan_20261128/attack_tail_preparation/run_attack_tail.py --prepared /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/activation_support_boundary_20261128/attack_tail_extension/prepared.json --label attack_tail_05_dominant_es --sha256 "$prepared_sha256" > "$job_root/attack_tail_05_dominant_es.log" 2>&1 &
pids+=("$!")
nice -n 5 /data/jpc/code/ambertools26/venv/bin/python /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/reactant_coverage_plan_20261128/attack_tail_preparation/run_attack_tail.py --prepared /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/activation_support_boundary_20261128/attack_tail_extension/prepared.json --label attack_tail_06_original_es --sha256 "$prepared_sha256" > "$job_root/attack_tail_06_original_es.log" 2>&1 &
pids+=("$!")
nice -n 5 /data/jpc/code/ambertools26/venv/bin/python /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/reactant_coverage_plan_20261128/attack_tail_preparation/run_attack_tail.py --prepared /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/activation_support_boundary_20261128/attack_tail_extension/prepared.json --label attack_tail_06_dominant_es --sha256 "$prepared_sha256" > "$job_root/attack_tail_06_dominant_es.log" 2>&1 &
pids+=("$!")
result=0
for pid in "${pids[@]}"; do
  if wait "$pid"; then :; else result=1; fi
done
exit "$result"
