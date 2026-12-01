#!/usr/bin/env bash
set -euo pipefail

path=$1
iteration=$2
max_iterations=$3
start_pose=${4-}
parent_t_start=${5-}
parent_t_end=${6-}

if [[ -z "${path:-}" || -z "${iteration:-}" || -z "${max_iterations:-}" ]]; then
  echo "Error: Missing arguments."
  echo "Usage: $0 <workdir> <iteration> <max_iterations> [start_pose] [parent_t_start] [parent_t_end]"
  exit 1
fi

if [[ "$iteration" -eq 0 ]]; then
    if [[ -z "${start_pose}" ]]; then
        echo "Error: start_pose was not provided for iteration 0."
        exit 1
    elif [[ ! -f "$start_pose" ]]; then
        echo "Error: start_pose '$start_pose' provided for iteration 0 does not exist."
        exit 1
    fi
fi

echo -e "\n#################"
echo -e "#### InterOpt ####"
echo -e "#################\n"

# =============
# PROJECT PATHS
# =============
INTEROPT_PATH=/gpfs/projects/ehpc350/alexandre/proteinmpnn_pipeline
QUEUE_ROOT="${path}/job_factory"
mkdir -p "${path}/logs"   # SLURM writes job logs to logs/ relative to the submission directory
MANAGER="${INTEROPT_PATH}/pipeline/manager/global_job_manager.sh"
ENQUEUER="${INTEROPT_PATH}/pipeline/manager/job_enqueuer.sh"

# ===========
# JOB MANAGER
# ===========
if ! squeue -h -u "$USER" -n interopt-mng | grep -q .; then
  echo "Starting job manager..."
  mid=$(sbatch --parsable "$MANAGER" "$path")
  echo "→ Manager submitted as job $mid"
else
  echo "Job manager already running."
fi

# ============
# JOB ENQUEUER
# ============
# --- iteration 0 case ---
if [[ "$iteration" -eq 0 ]]; then

  echo
  echo "Input args (in order):"
  echo "- Path: $path"
  echo "- Iteration (0-based): $iteration"
  echo "- Input PDB: $start_pose"
  echo "- Max iterations (1-based): $max_iterations"

  echo "  [InterOpt] Submitting Job Enqueuer: $path $iteration $start_pose $max_iterations"
  bash "$ENQUEUER" "$path" "$iteration" "$start_pose" "$max_iterations" || true
  echo "Done. Manager will submit jobs as capacity allows."
  exit 0
fi

# --- iteration > 0 cases ---
prev_i=$(printf "round_%03d" $((iteration-1)))

shopt -s nullglob
if [[ -n "${parent_t_start:-}" && -n "${parent_t_end:-}" ]]; then
    parent_trajs=()
    for t in $(seq "$parent_t_start" "$parent_t_end"); do
        dir="${path}/${prev_i}/t${t}"
        [[ -d "$dir" ]] && parent_trajs+=("$dir")
    done
else
    parent_trajs=(${path}/${prev_i}/t*)
fi

for t in "${parent_trajs[@]}"; do
    accepted_file="${t}/accepted_designs_pdb_paths.txt"
    if [[ -f "$accepted_file" ]]; then
        while IFS= read -r pdb; do
            echo
            echo "Input args (in order):"
            echo "- Path: $path"
            echo "- Iteration (0-based): $iteration"
            echo "- Input PDB: $pdb"
            echo "- Max iterations (1-based): $max_iterations"
            echo "- Parent trajectories: ${parent_trajs[@]}"
            
            echo "  [InterOpt] Submitting Job Enqueuer: $path $iteration $pdb $max_iterations"
            bash "$ENQUEUER" "$path" "$iteration" "$pdb" "$max_iterations" || true
        done < "$accepted_file"
        echo
    else
        echo "WARNING: Could NOT run iteration $iteration from parent traj $t as $accepted_file could NOT be found." 
    fi
done

echo "Done. Manager will submit jobs as capacity allows."