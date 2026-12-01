#!/usr/bin/env bash

#SBATCH --output=logs/interopt-mng_%j.out
#SBATCH --error=logs/interopt-mng_%j.err
#SBATCH --job-name=interopt-mng
#SBATCH --account=ehpc350
#SBATCH --qos=acc_ehpc
#SBATCH --time=3-00:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1

set -euo pipefail

# ==============================
# Config & directories
# ==============================

# --- paths ---
wpath=$1
interopt_path="/gpfs/projects/ehpc350/alexandre/proteinmpnn_pipeline"
QUEUE_ROOT="${wpath}/job_factory"
WAITLIST="$QUEUE_ROOT/waitlist"
INBOX="$QUEUE_ROOT/inbox"
PROCESSING="$QUEUE_ROOT/processing"
PROCESSED="$QUEUE_ROOT/processed"
SKIPPED="$QUEUE_ROOT/skipped"
# clean job factory before starting
# rm -f "${WAITLIST}"/round_*/*.bundle
# rm -f "${INBOX}"/round_*/*.bundle
# rm -f "${SKIPPED}"/round_*/*.bundle
# rm -f "${PROCESSING}"/round_*/*.bundle

# RESULTS="$QUEUE_ROOT/results"
LOGS="$QUEUE_ROOT/logs"
mkdir -p "$WAITLIST" "$INBOX" "$PROCESSING" "$PROCESSED" "$SKIPPED" "$LOGS"
LOGFILE="$LOGS/manager_$(date +%Y%m%d).log"

# --- scripts ---
readonly round_checker_py="${interopt_path}/pipeline/manager/round_checker.py"

# --- global parameters ---
scoring_function="ipsae_min_avg"
readonly max_parents=50

if [ -z "$wpath" ]; then
  echo "Error: Missing argument: wpath."
  echo "Usage: $0 <wpath>"
  exit 1
fi

# ==============================
# Capacity / submit helpers
# ==============================
QOSMaxSubmitJobPerUserLimit=366
SAFE_DIF=10
SLEEP_MIN=0
SLEEP_MAX=1

rand_sleep() {
  awk -v seed="$(od -An -N4 -tu4 /dev/urandom)" -v a="$SLEEP_MIN" -v b="$SLEEP_MAX" \
      'BEGIN { srand(seed); print a + rand() * (b - a) }'
}

with_capacity_and_submit() {
  local input_num_jobs=$1; shift

  while :; do

    # 1) Check how many jobs you (the user) currently have submitted (R + PD)
    local current
    current=$(squeue -h -u "$USER" -r | wc -l || echo 999999)

    # 2) If within headroom, try to submit
    if (( current + input_num_jobs <= QOSMaxSubmitJobPerUserLimit - SAFE_DIF )); then
      # Submit and classify errors
      local out rc err_file err
      err_file="$(mktemp)"
      out="$("$@" 2>"$err_file")"; rc=$?
      if (( rc == 0 )); then
        printf '%s\n' "$out"
        rm -f "$err_file"
        return 0
      fi

      err="$(cat "$err_file")"; rm -f "$err_file"

      # Retry only on submit-limit/QOS-limit errors
      if grep -qiE 'QOSMaxSubmitJobPerUserLimit|submit limit|job submission limit|QOS.*limit' <<<"$err"; then
        >&2 echo "[manager] sbatch hit submit/QOS limit; backing off and retrying..."
        sleep "$(rand_sleep)"
        continue
      else
        >&2 echo "[manager] sbatch failed (rc=$rc): $err"
        return "$rc"
      fi
    fi

    # 3) Not enough headroom yet → wait with jitter and re-check
    >&2 echo "[manager] Have $current jobs queued; waiting to add $input_num_jobs..."
    sleep "$(rand_sleep)"
  done
}

# update_traj_num <t-var-name> <round_dir_abs> <pdb>
# - Reuses existing tN if parent_pdb.txt matches <pdb>.
# - Otherwise creates t(Nmax+1) and writes parent_pdb.txt.
# - Updates caller's 't' via nameref; returns 0 on success, 1 on error.
# update_traj_num <t-var-name> <round_dir_abs> <pdb>
update_traj_num() {
    local -n traj=$1      # <-- nameref is 'traj'
    local round_dir=$2
    local pdb=$3

    local f existing idx max_idx=-1

    # 1) Reuse existing trajectory for this pdb if present
    shopt -s nullglob
    for f in "$round_dir"/t*/parent_pdb.txt; do
        [[ -f "$f" ]] || continue
        existing=""
        IFS= read -r existing < "$f" || true
        if [[ "$existing" == "$pdb" ]]; then
            idx="${f%/parent_pdb.txt}"
            idx="${idx##*/t}"
            [[ "$idx" =~ ^[0-9]+$ ]] || continue
            traj=$idx                          # <-- was: t=$idx  (BUG)
            echo "Reusing trajectory: $round_dir/t$traj (parent_pdb=$pdb)"
            return 0
        fi
    done

    # 2) Find current max index
    for f in "$round_dir"/t*; do
        [[ -d "$f" ]] || continue
        idx="${f##*/t}"
        [[ "$idx" =~ ^[0-9]+$ ]] || continue
        (( idx > max_idx )) && max_idx=$idx
    done

    # 3) Create the next index (max+1)
    traj=$((max_idx + 1))                     
    local traj_dir="$round_dir/t$traj"
    local tag="$traj_dir/parent_pdb.txt"

    mkdir -p "$traj_dir" || { echo "Error: cannot create $traj_dir" >&2; return 1; }
    printf '%s\n' "$pdb" > "$tag" || { echo "Error: cannot write $tag" >&2; return 1; }

    echo "Created trajectory: $traj_dir (parent_pdb=$pdb)"
    return 0
}


# ==============================
# Process a single bundle
# ==============================
process_bundle() {
  local bundle_path="$1"
  local bundle_r=$(basename $(dirname $bundle_path))
  local base="$(basename "$bundle_path")"
  
  echo; echo "[manager] === Processing $base ===" | tee -a "$LOGFILE"

  # 1) Move bundle from INBOX to PROCESSING
  local work_dir="$PROCESSING/$bundle_r"
  local work_path="$work_dir/$base"
  mkdir -p $work_dir
  mkdir -p "$SKIPPED/$bundle_r"
  mv "$bundle_path" "$work_path"

  # 2) Load vars
  source "$work_path"
  echo "- Iteration: $iteration (max. $max_iterations)"
  echo "- Parent PDB: $pdb"

  # 3) Update trajectory num
  local round_dir="$wpath/round_$(printf "%03d" "$iteration")"
  mkdir -p $round_dir
  update_traj_num t "$round_dir" "$pdb"

  # 3) Key early-stops
  # 3.1) Max iterations
  if (( iteration >= max_iterations )); then
    echo "[manager] Reached max_iterations=$max_iterations; skipping." | tee -a "$LOGFILE"
    # echo "skipped: reason=max_iterations" > "$result_file"
    mv -f "$work_path" "$SKIPPED/round_$(printf "%03d" "$iteration")/$base"
    return 0
  fi

  # 3.2) Count designs and bail if over max_designs
  # --- Run count_designs.py ---
  if [[ -n "${count_designs_py:-}" && -f "$count_designs_py" ]]; then
    python "$count_designs_py" "$wpath" "$iteration" || true
    # --- Read output file and check if max designs reached ---
    local total_designs_file="${wpath}/design_count/total_designs_round_$(printf "%03d" "$iteration").txt"
    if [[ -f "$total_designs_file" ]]; then
      local total_designs; total_designs=$(<"$total_designs_file")
      echo "[manager] total_designs so far: $total_designs" | tee -a "$LOGFILE"
      if (( total_designs >= max_designs )); then
        echo "[manager] Reached max_designs=$max_designs; skipping." | tee -a "$LOGFILE"
        # echo "skipped: reason=max_designs" > "$result_file"
        mv -f "$work_path" "$SKIPPED/round_$(printf "%03d" "$iteration")/$base"
        return 0
      fi
    fi
  fi

  # 3.3) Early stop if trajectory already finished (accepted designs present) and not forcing
  local accepted_designs_file="${wpath}/round_$(printf "%03d" "$iteration")/t${t}/accepted_designs_pdb_paths.txt"
  if [[ -f "$accepted_designs_file" && "${force:-0}" -eq 0 ]]; then
    echo "[manager] Trajectory ${wpath}/round_$(printf "%03d" "$iteration")/t${t} already completed; skipping (force=0)." | tee -a "$LOGFILE"
    # echo "skipped: reason=accepted_designs_exists" > "$result_file"
    mv -f "$work_path" "$SKIPPED/round_$(printf "%03d" "$iteration")/$base"
    return 0
  fi

  # ============
  # PIPELINE RUN
  # ============

  # 0) Copy bundle with trajectory metadata to target trajectory dir
  cp "$work_path" "${wpath}/round_$(printf "%03d" "$iteration")/t${t}/"

  # 1) ProteinMPNN sequence generation
  local NUM_MPNN_JOBS=1
  local jobid_mpnn
  # Define main args
  MPNN_ARGS=("$mpnn_sh" "$wpath" "$iteration" "$pdb" "$binder_chain" "$target_chains" "$mpnn_t" "$interopt_path" "$t" "$num_arrays" "$mpnn_samples" "${template:--}" "${target_template:--}" "${fixed_residues:--}" "${msa_dir:--}" "${af3_extra:--}")
  # Add optional args
  [[ "$msa" == "True" ]] && { MPNN_ARGS+=("$msa"); echo "MSA mode activated"; }
  # Add 
  jobid_mpnn="$(with_capacity_and_submit "$NUM_MPNN_JOBS" sbatch --parsable "${MPNN_ARGS[@]}")"
  echo "[manager] → ProteinMPNN submitted ($jobid_mpnn): ${MPNN_ARGS[*]}" | tee -a "$LOGFILE"

  # 2) Folding (AF3)
  local NUM_AF3_JOBS="$num_arrays"
  local jobid_fold
  AF3_ARGS=("$af3_sh" "$iteration" "$wpath" "$t")
  jobid_fold="$(with_capacity_and_submit "$NUM_AF3_JOBS" sbatch --parsable --dependency=afterok:$jobid_mpnn "${AF3_ARGS[@]}")"
  echo "[manager] → AF3 folding submitted ($jobid_fold; after $jobid_mpnn): ${AF3_ARGS[*]}" | tee -a "$LOGFILE"

  # 3) Dataset generation & prefiltering
  local NUM_ANALYSIS_JOBS="$num_arrays"
  local jobid_data
  ANALYSIS_ARGS=("$analysis_sh" "$wpath" "$iteration" "$binder_chain" "$target_chains" "$interopt_path" "$t" "$num_arrays" "$full_output")
  jobid_data="$(with_capacity_and_submit "$NUM_ANALYSIS_JOBS" sbatch --parsable --dependency=afterok:$jobid_fold "${ANALYSIS_ARGS[@]}")"
  echo "[manager] → Analysis submitted ($jobid_data; after $jobid_fold): ${ANALYSIS_ARGS[*]}" | tee -a "$LOGFILE"

  # 4) Top-k selection & MHMC
  local NUM_TOPKMCMC_JOBS=1
  local jobid_mcmc
  #  · Define main args
  MCMC_ARGS=("$topk_mcmc_sh" "$wpath" "$iteration" "$t")
  jobid_mcmc="$(with_capacity_and_submit "$NUM_TOPKMCMC_JOBS" sbatch --parsable --dependency=afterany:$jobid_data "${MCMC_ARGS[@]}")"
  echo "[manager] → Top-k & MHMC submitted ($jobid_mcmc; after $jobid_data): ${MCMC_ARGS[*]}" | tee -a "$LOGFILE"

  # 6) Mark done
  mkdir -p "$PROCESSED/round_$(printf "%03d" "$iteration")"
  mv -f "$work_path" "$PROCESSED/round_$(printf "%03d" "$iteration")/$base"
  echo "[manager] === Done $base ===" | tee -a "$LOGFILE"
}

# =========
# MAIN LOOP
# =========
echo "Starting manager at $(date +%Y%m%d_%H%M%S); queue=$QUEUE_ROOT" | tee -a "$LOGFILE"
echo "$wpath"

shopt -s nullglob
strike=0
total_strikes=5

while :; do

  ##############################
  # --- INDEPENDENT TASK 1 --- # DESCRIPTION: Analysing rounds to check for all completed trajectories
  ##############################
  echo "[LOG] - RUNNING ROUND CHECKER"
  python "$round_checker_py" "$wpath"
  echo "$wpath"

  ##############################
  # --- INDEPENDENT TASK 2 --- # DESCRIPTION: Check for round_*/COMPLETED_ROUND file to activate next round (if any bundles)
  ##############################
  shopt -s nullglob
  echo "[LOG] - RUNNING ROUND TOP SCORE SELECTOR"
  for rc in "${wpath}"/round_[0-9]*/ROUND_COMPLETED; do

    round_dir="$(dirname "$rc")"

    # 1) Prioritize score-based top-N parents for next round based on user pre-defined MAX_PARENTS
    # Script does:
    #  · Get all round-wise topK data
    #  · Get topN score-based parents
    #  · Move topN bundles from waitlist -> inbox -> now job manager will be able to see it and run it 
    python "${interopt_path}"/pipeline/manager/round_top_score_selector.py "$round_dir" "$scoring_function" "$max_parents"
  done
  echo "$wpath"

  ##############################
  # --- INDEPENDENT TASK 3 --- # DESCRIPTION: Read inbox for input bundles to send them for pipeline running
  ##############################
  inbox_has_files=0

  # FIFO-ish by filename (timestamped names)
  echo "ATTEMPTING TO READ BUNDLES IN INBOX..."
  for f in "$INBOX"/round_*/*.bundle; do
    echo $f
    inbox_has_files=1
    # did_work=1
    strike=0
    if ! process_bundle "$f"; then
      echo "[manager] Error processing $(basename "$f")" | tee -a "$LOGFILE"
    fi
    # small jitter to avoid tight loops
    sleep "$(rand_sleep)"
  done

  # Current count of your submitted jobs (R + PD). Includes this manager if running under Slurm.
  curr_jobs=$(squeue -h -u "$USER" -r | grep -vE 'Dependency|DependencyNeverSatisfied' | wc -l || echo 0)

  # Exit condition:
  # - there are no bundles left to process (inbox_has_files==0)
  # - the only remaining job is the manager itself (curr_jobs == 1)
  # echo $did_work
  echo $inbox_has_files
  echo $curr_jobs
  if (( inbox_has_files == 0 )) && [[ "$curr_jobs" -le 1 ]]; then
    strike=$((strike + 1))
    echo "Strike $strike"
    sleep 5
    if (( strike == total_strikes )); then
      echo "Exiting manager at $(date +%Y%m%d_%H%M%S); queue=$QUEUE_ROOT" | tee -a "$LOGFILE"
      exit 0
    fi
  fi
  echo "$wpath"

  # idle a bit if no work (or after a sweep)
  sleep 5
  echo "[manager] Sleeping 5s before checking for new jobs..."
done