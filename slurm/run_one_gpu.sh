#!/bin/bash
#SBATCH --account=jianjun-lab
#SBATCH --partition=gpu-H200
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=32
#SBATCH --mem=256G
#SBATCH --time=14-00:00:00
#SBATCH -o slurm-%x_%j.out
#SBATCH -e slurm-%x_%j.err
set -uo pipefail
CIF="$1"; NAME=$(basename "$CIF" .cif)
REPO=${REPO:-$SLURM_SUBMIT_DIR}; mkdir -p $REPO/runs/gpu/results $REPO/runs/gpu/structures_relaxed
NC=${SLURM_CPUS_PER_TASK:-${SLURM_CPUS_ON_NODE:-$(nproc)}}
export OMP_NUM_THREADS=$NC MKL_NUM_THREADS=$NC OPENBLAS_NUM_THREADS=$NC
export KAPPA_DEVICE=cuda RELAXED_DIR=$REPO/runs/gpu/structures_relaxed
source /home/apps/anaconda/3.12/etc/profile.d/conda.sh; conda activate nequip-phono3
echo "host=$(hostname) cores=$NC device=$KAPPA_DEVICE start=$(date)"; nvidia-smi -L 2>/dev/null
python $REPO/code/kappa_worker.py nequip_l 0 "$CIF" baseline > $REPO/runs/gpu/results/${NAME}.json
echo "exit=$? end=$(date)"
