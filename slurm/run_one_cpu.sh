#!/bin/bash
#SBATCH -p defq
#SBATCH -N 1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=112
#SBATCH --exclusive
#SBATCH --mem=0
#SBATCH --time=14-00:00:00
#SBATCH -o slurm-%x_%j.out
#SBATCH -e slurm-%x_%j.err
set -uo pipefail
CIF="$1"; NAME=$(basename "$CIF" .cif)
REPO=${REPO:-$SLURM_SUBMIT_DIR}; mkdir -p $REPO/runs/cpu/results $REPO/runs/cpu/structures_relaxed
NC=${SLURM_CPUS_PER_TASK:-${SLURM_CPUS_ON_NODE:-$(nproc)}}
if [ "$NC" -lt 112 ]; then echo "only $NC cores; need full node (112)"; exit 3; fi
export OMP_NUM_THREADS=$NC MKL_NUM_THREADS=$NC OPENBLAS_NUM_THREADS=$NC
export KAPPA_DEVICE=cpu RELAXED_DIR=$REPO/runs/cpu/structures_relaxed
source /home/apps/anaconda/3.12/etc/profile.d/conda.sh; conda activate nequip-phono3
echo "host=$(hostname) cores=$NC device=$KAPPA_DEVICE start=$(date)"; nvidia-smi -L 2>/dev/null
python $REPO/code/kappa_worker.py nequip_l 0 "$CIF" baseline > $REPO/runs/cpu/results/${NAME}.json
echo "exit=$? end=$(date)"
