#!/usr/bin/env bash
set -euo pipefail

path=${1}
iteration=${2}
pdb=${3}
max_iterations=${4}
t=${5:-0}
force=${6:-0}

# =============
# PROJECT PATHS
# =============
QUEUE_ROOT="${path}/job_factory"
WAITLIST="$QUEUE_ROOT/waitlist/round_$(printf "%03d" "$iteration")"
LOGS="$QUEUE_ROOT/logs"
LOGFILE="$LOGS/manager_$(date +%Y%m%d).log"
INBOX="$QUEUE_ROOT/inbox/round_$(printf "%03d" "$iteration")"
mkdir -p "$WAITLIST" "$INBOX"

readonly interopt_path="/gpfs/projects/ehpc350/alexandre/proteinmpnn_pipeline"
readonly count_designs_py="$interopt_path"/lib/count_designs.py
readonly mpnn_sh="$interopt_path"/pipeline/1_proteinmpnn/proteinmpnn_redesign.sh
readonly af3_sh="$interopt_path"/pipeline/2_folding/folding_af3.sh
readonly analysis_sh="$interopt_path"/pipeline/3_analysis/model_analysis.sh
readonly topk_mcmc_sh="$interopt_path"/pipeline/4_selection/topk_mcmc.sh
readonly log_dir="$path"/logs
mkdir -p $log_dir

# ==============
# PROJECT PARAMS
# ==============
CONFIG_BUNDLE="${path}/config.bundle"
source "$CONFIG_BUNDLE"
readonly full_output="False"
readonly verbose="verbose"
readonly num_arrays=$(( mpnn_samples / 10 ))
# msa
shopt -s nullglob
if [[ "$msa" == "True" ]]; then
    echo; echo "### MSA MODE ACTIVATED ###"; echo
    msa_dir_abs="${msa_dir:-start_pose/msa}"
    [[ "$msa_dir_abs" == /* ]] || msa_dir_abs="$path/$msa_dir_abs"
    if [[ -d "$msa_dir_abs" ]]; then
        # Every chain (binder + targets) needs exactly one paired and one unpaired alignment:
        # <anything>_<chain id>_paired.a3m and <anything>_<chain id>_unpaired.a3m
        for cid in "$binder_chain" ${target_chains//,/ }; do
            for kind in paired unpaired; do
                a3m_files=("$msa_dir_abs"/*_"${cid}"_"${kind}".a3m)
                if [[ ${#a3m_files[@]} -ne 1 ]]; then
                    echo "ERROR: expected exactly one '*_${cid}_${kind}.a3m' in $msa_dir_abs (found ${#a3m_files[@]}). Review and run again."
                    exit 1
                fi
            done
        done
    else
        echo "ERROR: Missing MSA folder $msa_dir_abs. Review and run again."
        exit 1
    fi
else
    echo; echo "### SINGLE-SEQUENCE MODE ACTIVATED ###"; echo
fi

# --- Per-round annealing ---
# Round 0 uses the settings of config.bundle as written. The following rounds are written by topk_mcmc.py with the
# decay already applied; this only matters when a run is started or resumed at iteration > 0.
design_strategy="${design_strategy:-all}"
mpnn_decay="${mpnn_decay:-1.0}"
mutation_decay="${mutation_decay:-1.0}"
min_mutations="${min_mutations:-1}"
max_mutations="${max_mutations:-}"
if (( iteration > 0 )); then
  # a floor only stops a decaying value; it never raises one that is already below it
  mpnn_t=$(awk -v t="$mpnn_t" -v d="$mpnn_decay" -v i="$iteration" 'BEGIN{v=t*d^i; f=(t<0.1?t:0.1); if (d<1 && v<f) v=f; printf "%.10g", v}')
  boltzmann_t=$(awk -v t="$boltzmann_t" -v d="$boltzmann_decay" -v i="$iteration" 'BEGIN{v=t*d^i; if (v<0.001) v=0.001; printf "%.10g", v}')
  if [[ "$design_strategy" == "max_mutations" && -n "$max_mutations" ]]; then
    max_mutations=$(awk -v m="$max_mutations" -v d="$mutation_decay" -v i="$iteration" -v lo="$min_mutations" 'BEGIN{v=m*d^i; r=sprintf("%.0f", v); f=(m<lo?m:lo); if (d<1 && r<f) r=f; printf "%d", r}')
  fi
fi

# --- Setting up unique naming ---
if [[ $pdb == ./round_* ]]; then
    PARENT_ROUND=$(echo "$pdb" | cut -d'/' -f2)
    PARENT_TRAJ=$(echo "$pdb" | cut -d'/' -f3)
    PARENT_MPNN_SEQ=$(echo "$pdb" | cut -d'/' -f6)
    UNIQ_NAME="${PARENT_ROUND}_${PARENT_TRAJ}_${PARENT_MPNN_SEQ}"
else
    UNIQ_NAME=$(basename "$pdb" .pdb)
fi

# ==============
# WRITING BUNDLE
# ==============
# Round 0 goes straight to the inbox so the manager picks it up; later rounds wait to be promoted by the round selector
if [[ "$iteration" -eq 0 ]]; then
  bundle_path="$INBOX/${UNIQ_NAME}.bundle"
else
  bundle_path="$WAITLIST/${UNIQ_NAME}.bundle"
fi
touch "$bundle_path"

w() { printf '%s=%q\n' "$1" "$2"; }

{
  echo "# BUNDLE v1 - created $(date -Is)"
  w BUNDLE_TYPE "pipeline_v1"
  w path "$path"
  w iteration "$iteration"
  w pdb "$pdb"
  w t "$t"
  w force "$force"
  w full_output "$full_output"

  # constants / tunables used by the manager
  w binder_chain "$binder_chain"
  w target_chains "$target_chains"
  w max_iterations "$max_iterations"
  w max_designs "$max_designs"
  w verbose "$verbose"
  w num_arrays "$num_arrays"
  w mpnn_t "$mpnn_t"
  w boltzmann_t "$boltzmann_t"
  w boltzmann_decay "$boltzmann_decay"
  w mpnn_decay "$mpnn_decay"
  w design_strategy "$design_strategy"
  w max_mutations "$max_mutations"
  w min_mutations "$min_mutations"
  w mutation_decay "$mutation_decay"
  w scoring_function "$scoring_function"
  w mpnn_samples "$mpnn_samples"
  w template "${template:-}"
  w target_template "${target_template:-}"
  w ref_pose "${ref_pose:-}"
  w fixed_residues "${fixed_residues:-}"
  w msa_dir "${msa_dir:-start_pose/msa}"
  w af3_extra "${af3_extra:-}"
  w align_on "${align_on:-target}"
  w prefiltering_yaml "${prefiltering_yaml:-}"

  # MSA
  w msa "$msa"

  # tool paths
  w interopt_path "$interopt_path"
  w count_designs_py "$count_designs_py"
  w mpnn_sh "$mpnn_sh"
  w af3_sh "$af3_sh"
  w analysis_sh "$analysis_sh"
  w topk_mcmc_sh "$topk_mcmc_sh"

  # any extra knobs you want to tweak centrally can be added similarly
} > "$bundle_path"

echo "Iteration $iteration - enqueued bundle: $bundle_path"
