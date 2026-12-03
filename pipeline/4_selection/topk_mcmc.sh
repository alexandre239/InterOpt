#!/bin/bash -l 

##################
# slurm settings #
##################
#SBATCH --output=logs/topk_mcmc_%j.out
#SBATCH --error=logs/topk_mcmc_%j.err
#SBATCH --job-name=topk_mcmc
#SBATCH --account=ehpc350
#SBATCH --qos=acc_ehpc
#SBATCH --gres=gpu:1
#SBATCH --time=01:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20

path="$1"
i="$2"
traj="$3"
topk=10

# Find traj-specific bundle
shopt -s nullglob
files=( "${path%/}/round_$(printf "%03d" "$i")/t${traj}"/*.bundle )
bundle="${files[0]}"
shopt -u nullglob

if [[ -n "$bundle" ]]; then
    echo "Sourcing parameters from $bundle"
    source $bundle
    t=$traj # t in bundle is always 0 by default, so we do this value swap here to give the true t value 
else
    echo "No bundles were found in ${path%/}/round_$(printf "%03d" "$iteration")/t${t}"
    exit 1
fi

# make bash behave more robustly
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
    --parent_pdb_path "$pdb"
    --topk "$topk"
    --interopt_path "$interopt_path"
    --boltzmann_t "$boltzmann_t"
    --boltzmann_decay "$boltzmann_decay"
    --max_iterations "$max_iterations"
    --max_designs "$max_designs"
    --num_arrays "$num_arrays"
    --mpnn_t "$mpnn_t"
    --mpnn_decay "${mpnn_decay:-1.0}"
    --design_strategy "${design_strategy:-all}"
    --min_mutations "${min_mutations:-1}"
    --mutation_decay "${mutation_decay:-1.0}"
    --mpnn_samples "$mpnn_samples"
    --scoring_function "$scoring_function"
    --template "${template:-}"
    --target_template "${target_template:-}"
    --ref_pose "${ref_pose:-}"
    --fixed_residues "${fixed_residues:-}"
    --msa_dir "${msa_dir:-start_pose/msa}"
    --af3_extra "${af3_extra:-}"
    --align_on "${align_on:-target}"
    --prefiltering_yaml "${prefiltering_yaml:-}"
)

# --- Add optional arguments if provided ---
if [[ -n "${max_mutations:-}" ]]; then
    ARGS+=(--max_mutations "$max_mutations")
fi

if [[ "$msa" == "True" ]]; then
    echo "MSA enabled"
    ARGS+=(--msa)
fi

if [[ "$full_output" == "True" ]]; then
    echo "Full output enabled"
    ARGS+=(--full_output)
fi

if [[ "$verbose" == "verbose" || "$verbose" == "--verbose" ]]; then
    echo "Verbose enabled"
    ARGS+=(--verbose)
fi

echo
echo "ARGUMENTS PROVIDED"
echo "${ARGS[@]}"
python "${interopt_path}/pipeline/4_selection/topk_mcmc.py" "${ARGS[@]}"

###############
# end message #
###############
echo [$(date +"%Y-%m-%d %H:%M:%S")] finished on $(hostname)
