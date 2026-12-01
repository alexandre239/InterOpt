#!/bin/bash -l

#SBATCH --output=logs/proteinmpnn_redesign_%j.out
#SBATCH --error=logs/proteinmpnn_redesign_%j.err
#SBATCH --job-name=mpnn_gen
#SBATCH --account=ehpc350
#SBATCH --qos=acc_ehpc
#SBATCH --gres=gpu:1
#SBATCH --time=00:30:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=20

# --- Set up input args ---
path="$1"
iteration="$2"
pdb="$3"
binder_chain="$4"
target_chains="$5"
temperature="$6"
interopt_path="$7"
t="$8"
num_arrays="$9"
mpnn_samples="${10}"
template="${11}"          # "-" = none
target_template="${12}"   # "-" = none
fixed_residues="${13}"      # "-" = none
msa_dir="${14}"             # "-" = default
af3_extra="${15}"           # "-" = none
msa="${16:-}"
verbose="${17:-}"  # optional argument
[[ "$template" == "-" ]] && template=""
[[ "$target_template" == "-" ]] && target_template=""
[[ "$fixed_residues" == "-" ]] && fixed_residues=""
[[ "$msa_dir" == "-" ]] && msa_dir="start_pose/msa"
[[ "$af3_extra" == "-" ]] && af3_extra=""

# --- Set up other args ---
mpnn_pool_path="$path"/mpnn_pool/mpnn_seq_pool.db   # user working dir; folder/file names are fixed
mkdir -p "$path"/mpnn_pool

# --- Run bash robustly ---
set -o pipefail
set +e
echo  Running ProteinMPNN in "$interopt_path"

# --- Set up environment ---
module load singularity
module load cuda/12.8
source activate /gpfs/projects/ehpc350/BindCraft/BindCraft_env
set -u

# --- Run command ---
ARGS=(
    "$path"
    -i "$iteration"
    -t "$t"
    -pdb "$pdb"
    --binder_chain "$binder_chain"
    --target_chains "$target_chains"
    --mpnn_samples "$mpnn_samples"
    --temperature "$temperature"
    --mpnn_pool_file "$mpnn_pool_path"
    --interopt_path "$interopt_path"
    --num_arrays "$num_arrays"
    --template "$template"
    --target_template "$target_template"
    --fixed_residues "$fixed_residues"
    --msa_dir "$msa_dir"
    --af3_extra "$af3_extra"
)

# --- Add optional arguments if provided ---
if [[ -n "$msa" ]]; then
    ARGS+=(--msa)
fi

if [[ "$verbose" == "verbose" || "$verbose" == "--verbose" ]]; then
    ARGS+=(--verbose)
fi

echo "${interopt_path}"
python "${interopt_path}"/pipeline/1_proteinmpnn/proteinmpnn_redesign.py "${ARGS[@]}"

