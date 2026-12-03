#!/bin/bash -l 

#SBATCH --output=logs/model_analysis_%j.out
#SBATCH --error=logs/model_analysis_%j.err
#SBATCH --job-name=analysis_mod
#SBATCH --account=ehpc350
#SBATCH --qos=acc_ehpc
#SBATCH --gres=gpu:1
#SBATCH --time=00:30:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20
#SBATCH --array=0-19

path="$1"
i="$2"
binder_chain="$3"
target_chains="$4"
interopt_path="$5"
t="$6"
num_arrays="$7"
full_output="$8"
af3_name="${9:-af3}"
verbose="${10:-}"  # optional argument

# --- Delete AF3 unnecessary data if full output is False ---
if [[ "$full_output" == "False"  ]]; then
    shopt -s nullglob
    echo "Deleting AF3 input data (full_output=$full_output)..."
    rm -rf ${path}/round_$(printf "%03d" "$i")/t${t}/af3/af3_i*/ && echo "Done"
    rm -f ${path}/round_$(printf "%03d" "$i")/t${t}/af3/af3_o*/mpnn_seq*/*.csv
    rm -f ${path}/round_$(printf "%03d" "$i")/t${t}/af3/af3_o*/mpnn_seq*/*confidences.json
    rm -f ${path}/round_$(printf "%03d" "$i")/t${t}/af3/af3_o*/mpnn_seq*/*.cif
    rm -f ${path}/round_$(printf "%03d" "$i")/t${t}/af3/af3_o*/mpnn_seq*/*.md
fi

##################################
# make bash behave more robustly #
##################################
set -o pipefail
set +e

module load singularity
module load cuda/12.8
source activate "${INTEROPT_ENV:-/gpfs/projects/ehpc350/BindCraft/BindCraft_env}"   # conda env from environment.yml

set -u

ARGS=(
    "$path"
    --iteration "$i"
    --trajectory "$t"
    --num_arrays "$num_arrays"
    --array "$SLURM_ARRAY_TASK_ID"
    --binder_chain "$binder_chain"
    --target_chains "$target_chains"
    --interopt_path "$interopt_path"
    --af3_name "$af3_name"
)

# --- Conditionally add --verbose ---
if [[ "$verbose" == "verbose" || "$verbose" == "--verbose" ]]; then
    ARGS+=(--verbose)
fi

python "${interopt_path}/pipeline/3_analysis/model_analysis_af3.py" "${ARGS[@]}"
rc=$?
if (( rc != 0 )); then
  exit "$rc"    # <- marks this array task/job as FAILED
fi

###############
# end message #
###############
echo [$(date +"%Y-%m-%d %H:%M:%S")] finished on $(hostname)
