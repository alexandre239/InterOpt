#!/bin/bash -l
#SBATCH --job-name=af3
#SBATCH --account=ehpc350
#SBATCH --qos=acc_ehpc
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --time=00:30:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --output=logs/folding_af3_%j.out
#SBATCH --error=logs/folding_af3_%j.err

set -euo pipefail

module load singularity
module load alphafold/3.0.1

export SINGULARITYENV_JAX_PLATFORMS=cuda
export SINGULARITYENV_XLA_PYTHON_CLIENT_PREALLOCATE=false
# export SINGULARITYENV_XLA_PYTHON_CLIENT_MEM_FRACTION=0.9
# export SINGULARITYENV_XLA_FLAGS="--xla_gpu_enable_triton_gemm=false --xla_gpu_enable_triton_softmax_fusion=false"

# Args: i wpath t array_id
i="$1"
wpath="${2%/}"
t="$3"
array_id="$4"

SOURCE_BASE="${wpath}/round_$(printf "%03d" "$i")/t${t}/af3"
ARRAY_PATH="${SOURCE_BASE}/af3_i$(printf "%03d" "$i")_a${array_id}"

af_input_dir="${ARRAY_PATH}"
af_output_dir="${SOURCE_BASE}/af3_output_i$(printf "%03d" "$i")_a${array_id}"
model_params_dir="/home/ibmb/ibmb229724/params/"

mkdir -p "$SOURCE_BASE" "$ARRAY_PATH" "$af_output_dir"

echo "[child] started on $(hostname); a${array_id}"
nvidia-smi || true

# singularity exec --nv "$ALPHAFOLD_CONTAINER" bash -lc 'nvidia-smi -L && python - <<PY
# import jax, jax.numpy as jnp
# print("devices:", jax.local_devices())
# x=jnp.ones((1024,1024), jnp.float32); y=(x@x).block_until_ready()
# print("matmul OK", y.shape)
# PY
# ' || { echo "[child] JAX smoke test failed"; exit 99; }

srun --ntasks=1 --gres=gpu:1 --gpu-bind=single:1 \
  singularity exec \
    --nv \
    --bind /apps/ACC/ALPHAFOLD/3.0.1:/root/alphafold \
    --bind "$af_input_dir":/root/af_input \
    --bind "$af_output_dir":/root/af_output \
    --bind "$model_params_dir":/root/models \
    --bind "$ALPHAFOLD_DATA_PATH":/root/public_databases \
    --pwd /root/alphafold \
    "$ALPHAFOLD_CONTAINER" \
    python /root/alphafold/run_alphafold.py \
      --input_dir=/root/af_input \
      --output_dir=/root/af_output \
      --model_dir=/root/models \
      --db_dir=/root/public_databases \
      --num_diffusion_samples=1
