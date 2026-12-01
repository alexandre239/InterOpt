#!/bin/bash -l

#SBATCH --output=logs/folding_af3_%j.out
#SBATCH --error=logs/folding_af3_%j.err
#SBATCH --job-name=af3
#SBATCH --account=ehpc350
#SBATCH --qos=acc_ehpc
#SBATCH --partition=gpu
#SBATCH --gres=gpu:1
#SBATCH --time=01:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --array=0-19

set -euo pipefail

module load singularity
module load cuda/12.6
module load alphafold/3.0.1

XLA_PYTHON_CLIENT_PREALLOCATE=false
JAX_PLATFORMS=cuda
export SINGULARITYENV_JAX_PLATFORMS=cuda
export SINGULARITYENV_XLA_PYTHON_CLIENT_PREALLOCATE=false

i="$1"
wpath="${2%/}"
t="$3"

readonly interopt_path="/gpfs/projects/ehpc350/alexandre/proteinmpnn_pipeline"
readonly job_controller_sh="$interopt_path"/pipeline/2_folding/job_controller.sh
# parent_name="$3"
# parent_pdb_round="$4"
# grandparent_name="$5"

SOURCE_BASE="${wpath}/round_$(printf "%03d" "$i")/t"$t"/af3"
ARRAY_PATH="${SOURCE_BASE}/af3_i$(printf "%03d" "$i")_a${SLURM_ARRAY_TASK_ID}"

# AF3-specific I/O paths (same naming logic as before)
af_input_dir="${ARRAY_PATH}"
af_output_dir="${SOURCE_BASE}/af3_output_i$(printf "%03d" "$i")_a${SLURM_ARRAY_TASK_ID}"
model_params_dir="/home/ibmb/ibmb229724/params/"

# Ensure output directory exist
mkdir -p "$af_output_dir"

# Record start time
START_TIME=$(date +%s)
echo "[$(date +'%Y-%m-%d %H:%M:%S')] started on $(hostname)"
# echo "[$(date +'%Y-%m-%d %H:%M:%S')] started on $(hostname)" > "${SOURCE_BASE}/af3_runtime_a${SLURM_ARRAY_TASK_ID}.txt"

echo "Node: $(hostname)"
echo "Array task: ${SLURM_ARRAY_TASK_ID}"
echo "SLURM_JOB_GPUS: ${SLURM_JOB_GPUS:-unset}"
echo "CUDA_VISIBLE_DEVICES (batch shell): ${CUDA_VISIBLE_DEVICES:-unset}"

# Show what's on the node
nvidia-smi || true

# --- Diagnostics inside the step (recommended the first time you try this) ---
# srun --ntasks=1 --gres=gpu:1 --gpu-bind=single:1 bash -lc '
#   echo "[Step] CUDA_VISIBLE_DEVICES=$CUDA_VISIBLE_DEVICES"
#   nvidia-smi -L
# '

        # --bind /apps/ACC/CUDA/12.6:/usr/local/cuda \
        # --bind /apps/ACC/CUDA/12.6/targets/x86_64-linux/lib:/usr/local/nvidia/lib \

# --- Run AF3 with a step-level GPU allocation (same retry logic) ---
reports_dir="$wpath/round_reports"
mkdir -p "$reports_dir"
report_file="$reports_dir/round_$(printf "%03d" "$i")_t${t}_a${SLURM_ARRAY_TASK_ID}_af3.txt"
echo "$af_output_dir"

# --- Inform AF3 run of how many and which are the mpnn_seqs it should have to be completed ---
shopt -s nullglob
if [ -d "$af_output_dir" ]; then # -----------> OUTPUT DIRECTORY EXISTS
  if [ ! -d "$af_input_dir" ]; then
    echo "Skipping AF3 run: output directory $af_output_dir exists and input dir was deleted - meaning completed dir."
    exit 0
  else
    # first remove any mpnn_seq_[0-9][0-9][0-9]_*
    rm -rf "$af_output_dir"/mpnn_seq_[0-9][0-9][0-9]_*
    # then check 1 by 1 output dirs
    for input_s_json in "$af_input_dir"/mpnn_seq*.json; do
      sname=$(basename "$input_s_json" .json)
      output_s="${af_output_dir}/${sname}"
      if [ -d "$output_s" ]; then
        seed_dir="${output_s}/seed-1_sample-0"
        if [ -d "$seed_dir" ]; then
          confidences_json="${seed_dir}/${sname}_seed-1_sample-0_confidences.json"
          summary_confidences_json="${seed_dir}/${sname}_seed-1_sample-0_summary_confidences.json"
          cif_file="${seed_dir}/${sname}_seed-1_sample-0_model.cif"
          if [ -f "$confidences_json" ] && [ -f "$summary_confidences_json" ] && [ -f "$cif_file" ]; then
            rm -f "$input_s_json"
            input_s_msa="${af_input_dir}/msa_${sname}"
            rm -rf "$input_s_msa"
          else
            rm -rf "$output_s"
          fi
        else
          rm -rf "$output_s"
        fi
      fi
    done
  fi
else # -----------> OUTPUT DIRECTORY DOES NOT EXIST
  if [ -d "$af_input_dir" ]; then
    if [ -z "$(find "$af_input_dir" -mindepth 1 -maxdepth 1 2>/dev/null)" ]; then
      echo "Skipping AF3 run: Input dir is empty."
      exit 0
    fi
  else
    echo "Skipping AF3 run: No input dir could be found."
    exit 0
  fi
fi

### RUNNING AF3 ###
echo "Running AF3 for task ${SLURM_ARRAY_TASK_ID}..."
echo "Input JSON files:"
echo "${af_input_dir}"/*json
attempt=0
max_attempts=2
until [ $attempt -ge $max_attempts ]; do
  set +e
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
  rc=$?
  set -e
  if [ $rc -eq 0 ]; then
    break
  fi
  # If the error was CUDA "busy or unavailable", backoff once
  if [ $attempt -lt $((max_attempts-1)) ]; then
    echo "af3 run failed (rc=$rc). Backing off and retrying once..."
    sleep $((10 + RANDOM % 10))
  fi
  attempt=$((attempt+1))
done
if [ $rc -ne 0 ]; then
  echo "AF3 run failed (rc=$rc)."
  : > "$report_file"      # create empty file (same as touch, but POSIX)
  rm -rf "$af_output_dir"

  # ================================
  # MAIN AF3 FAILS → CHILD AF3 RETRY
  # ================================
  
  # Retry running a child script
  echo "Retrying through a child script..."
  CHILD_SCRIPT="$interopt_path"/pipeline/2_folding/af3_child_retry.sh

  # Source a job manager function to avoid hitting QOSMaxSubmitJobPerUserLimit
  source "$job_controller_sh"
  NUM_CHILD_AF3_JOBS=1
  set +e
  child_jobid="$(with_capacity_and_submit \
    "$NUM_CHILD_AF3_JOBS" \
    sbatch --parsable --wait \
    "$CHILD_SCRIPT" \
    "$i" "$wpath" "$t" "$SLURM_ARRAY_TASK_ID")"
  child_rc=$?
  set -e

  echo "Child jobid: ${child_jobid:-unknown}, exit code: $child_rc"

  if [ ${child_rc:-1} -ne 0 ]; then
    echo "Child retry failed; exiting with child rc=${child_rc}."
    exit "$child_rc"
  else
    echo "Child retry succeeded."
    rm -f "$report_file"
  fi
fi

echo "AF3 ran successfully for $af_output_dir!"
rm -f "$report_file"

echo "[$(date +'%Y-%m-%d %H:%M:%S')] finished on $(hostname)"

# Record end time
END_TIME=$(date +%s)
echo "[$(date +'%Y-%m-%d %H:%M:%S')] finished on $(hostname)"
# echo "[$(date +'%Y-%m-%d %H:%M:%S')] finished on $(hostname)" >> "${SOURCE_BASE}/af3_runtime_a${SLURM_ARRAY_TASK_ID}.txt"
# echo "Total time elapsed: $(echo "scale=2; ($END_TIME - $START_TIME)/60" | bc) minutes" >> "${af_output_dir}/af3_runtime_a${SLURM_ARRAY_TASK_ID}.txt"
