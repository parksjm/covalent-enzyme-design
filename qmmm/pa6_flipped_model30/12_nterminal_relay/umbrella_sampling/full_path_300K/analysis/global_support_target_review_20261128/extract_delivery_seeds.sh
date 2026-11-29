set -eu
export OMP_NUM_THREADS=1
mkdir -p /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/global_support_target_review_20261128/seeds
cat > /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/global_support_target_review_20261128/seeds/c1_d013.cpptraj.in <<'CPPTRAJ'
parm /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/inputs/system.prmtop
trajin /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/delivery_full_013/17_production_5ps/trajectory.nc 63 63 1
trajout /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/global_support_target_review_20261128/seeds/c1_d013.ncrst ncrestart
run
CPPTRAJ
/data/jpc/code/ambertools26/venv/bin/cpptraj -i /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/global_support_target_review_20261128/seeds/c1_d013.cpptraj.in > /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/global_support_target_review_20261128/seeds/c1_d013.cpptraj.log 2>&1
cat > /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/global_support_target_review_20261128/seeds/c1_d012.cpptraj.in <<'CPPTRAJ'
parm /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/inputs/system.prmtop
trajin /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/delivery_full_012/09_production_5ps/trajectory.nc 58 58 1
trajout /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/global_support_target_review_20261128/seeds/c1_d012.ncrst ncrestart
run
CPPTRAJ
/data/jpc/code/ambertools26/venv/bin/cpptraj -i /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/global_support_target_review_20261128/seeds/c1_d012.cpptraj.in > /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/global_support_target_review_20261128/seeds/c1_d012.cpptraj.log 2>&1
cat > /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/global_support_target_review_20261128/seeds/c2_d013.cpptraj.in <<'CPPTRAJ'
parm /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/inputs/system.prmtop
trajin /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/delivery_full_013/10_production_5ps/trajectory.nc 12 12 1
trajout /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/global_support_target_review_20261128/seeds/c2_d013.ncrst ncrestart
run
CPPTRAJ
/data/jpc/code/ambertools26/venv/bin/cpptraj -i /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/global_support_target_review_20261128/seeds/c2_d013.cpptraj.in > /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/global_support_target_review_20261128/seeds/c2_d013.cpptraj.log 2>&1
cat > /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/global_support_target_review_20261128/seeds/c2_d014.cpptraj.in <<'CPPTRAJ'
parm /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/inputs/system.prmtop
trajin /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/delivery_full_014/11_production_5ps/trajectory.nc 22 22 1
trajout /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/global_support_target_review_20261128/seeds/c2_d014.ncrst ncrestart
run
CPPTRAJ
/data/jpc/code/ambertools26/venv/bin/cpptraj -i /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/global_support_target_review_20261128/seeds/c2_d014.cpptraj.in > /data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/global_support_target_review_20261128/seeds/c2_d014.cpptraj.log 2>&1
