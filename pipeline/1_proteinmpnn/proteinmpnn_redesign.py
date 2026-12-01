import warnings
warnings.filterwarnings("ignore")

import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib"))   # InterOpt shared modules
import argparse
import glob
import yaml, json
from more_itertools import chunked
import math
import shutil
import time
import random
import shlex

from prody import parsePDB

from mpnn import run_proteinmpnn_cf, mpnn_filter
from af3_utils import prepare_af3_json
from design_schedule import sample_mutation_number
from generic_utils.pyrosetta_utils import calc_interface_pyrosetta
from generic_utils.generic_utils import parse_residue_spec

def _bundle_setting(traj_dir, key):
    """Value of `key` in the trajectory's *.bundle ('' if absent). The manager copies the bundle there."""
    for bundle in glob.glob(os.path.join(traj_dir, '*.bundle')):
        for line in open(bundle):
            if line.startswith(key + '='):
                parts = shlex.split(line.split('=', 1)[1])
                return parts[0] if parts else ''
    return ''

def gen_proteinmpnn_interface_designs(path, pdbfile, binder_chain, target_chains, samples, temperature, fixed_residues, verbose,
                                      design_strategy='all', max_mutations=None, min_mutations=1, iteration=0, max_iterations=20):

    if verbose:
        print('\n---------------------')
        print(f"Starting ProteinMPNN sequence generation protocol in {path}")
        print('---------------------')

    # --------------------------
    # 1. Get Interface Positions
    # --------------------------
    all_interface_resis = calc_interface_pyrosetta(pdbfile, binder_chain=binder_chain, receptor_chains=target_chains, return_dict=True, verbose=False)
    if verbose:
        print(f"Interface residues: {all_interface_resis}")

    with open(os.path.join(path, 'interface_residues.txt'), 'w') as o:
        for cid, resis in all_interface_resis.items():
            o.write(f"{cid}: {'+'.join(map(str, resis))}\n")
    
    binder_interface_resis = all_interface_resis[binder_chain]
    if verbose:
        print(f"Binder interface residues, chain {binder_chain}: {'+'.join(map(str, binder_interface_resis))}")    

    # -----------------------------------------------------
    # 2. Exclude user-defined fixed residues from redesign
    # -----------------------------------------------------
    to_design_positions = [r for r in binder_interface_resis if r not in fixed_residues]
    n_fixed_interface = len(binder_interface_resis) - len(to_design_positions)
    print(f"Fixed residues (chain {binder_chain}): {len(fixed_residues)} defined, {n_fixed_interface} at the interface and kept unmutated")

    to_design_dict = {binder_chain: to_design_positions}
    pml_to_design_posis = '+'.join(map(str, to_design_dict[binder_chain]))

    with open(os.path.join(path, 'to_design_positions.txt'), 'w') as o:
        o.write(f"{pml_to_design_posis}\n")

    if verbose:
        print(f"To design positions chain {binder_chain}: {pml_to_design_posis}")

    # ------------------
    # 3. Run ProteinMPNN
    # ------------------
    # Run ProteinMPNN
    if verbose:
        print("\nNow runnning ProteinMPNN with the following parameters:")
        print(f"· Input PDB file:", pdbfile)
        print(f"· Chain to design:", binder_chain)
        print(f"· Interface residues to design:", to_design_positions)
        print(f"· Num. of sequences to sample:", samples)
        print(f"· Sampling temp.:", temperature)

    mpnn_output_nr = {}

    def _collect(mpnn_output, extra=None):
        # Keep one entry per distinct sequence (the best-scoring one)
        for i, seq in enumerate(mpnn_output['seq']):
            seq = str(seq)
            score = float(mpnn_output['score'][i])
            seqid = float(mpnn_output['seqid'][i])

            # If sequence not seen before or new score is higher, update
            if seq not in mpnn_output_nr or score > mpnn_output_nr[seq]['pMPNN']:
                mpnn_output_nr[seq] = {
                    'sequence': seq,
                    'chain': binder_chain,
                    'pMPNN': score,
                    'seq_recovery': seqid
                }
                if extra:
                    mpnn_output_nr[seq].update(extra)

    if design_strategy == 'all':
        # Redesign every designable interface position in one ProteinMPNN call
        mpnn_output = run_proteinmpnn_cf(pdbfile, binder_chain, ','.join(map(str, to_design_positions)), samples, temperature)

        if verbose:
            print("\nGenerated sequences:")
        _collect(mpnn_output)

    elif design_strategy == 'max_mutations':
        # Split the samples into subsets; each subset may change at most n randomly chosen designable
        # positions, with n drawn from a distribution that moves from "many" to "few" over the rounds
        if max_mutations is None:
            sys.exit("design_strategy 'max_mutations' needs max_mutations to be set.")
        if len(to_design_positions) == 0:
            sys.exit("No designable interface residues are left (all are fixed or there is no interface).")

        nsubsets = 20
        samples_subset = math.ceil(samples / nsubsets)
        max_mut = min(int(max_mutations), len(to_design_positions))
        print(f"Splitting mutation sampling into subsets of {samples_subset} sequences "
              f"(at most {max_mut} mutations; {len(to_design_positions)} designable positions)")

        for j in range(0, samples, samples_subset):
            n_mut, probs = sample_mutation_number(max_mut, iteration, min_mutations, max_iterations)
            positions = sorted(random.sample(to_design_positions, n_mut))
            print(f" · [subset {j // samples_subset + 1}] {n_mut} mutation(s) allowed; designing positions {positions}")

            mpnn_output = run_proteinmpnn_cf(pdbfile, binder_chain, ','.join(map(str, positions)), samples_subset, temperature)
            _collect(mpnn_output, extra={'mutation_probs': probs,
                                         'positions_for_redesign': '+'.join(map(str, positions))})

    else:
        sys.exit(f"Unknown design_strategy '{design_strategy}' (use 'all' or 'max_mutations').")

    return mpnn_output_nr

parser = argparse.ArgumentParser(description="ProteinMPNN-based sequence generation")
parser.add_argument("path", type=str, help="Path to the working directory.")
parser.add_argument("-i", "--iteration", type=int, required=True, help="Iteration index.")
parser.add_argument("-t", "--trajectory", type=int, required=True, help="Trajectory index.")
parser.add_argument("-pdb", "--input_pdb", type=str, required=True, help="Path to input PDB file.")
parser.add_argument("--binder_chain", type=str, required=True, help="Chain ID of the protein binder.")
parser.add_argument("--target_chains", type=str, required=True, help="Comma-separated target chains (e.g. 'A,D'))")
# parser.add_argument("--mpnn_out", type=str, default='mpnn/', help="Name of MPNN output folder")
parser.add_argument("--mpnn_samples", type=int, help="Number of ProteinMPNN sequences to generate.")
parser.add_argument("--temperature", type=float, help="Temperature factor for ProteinMPNN gen.")
parser.add_argument("--mpnn_pool_file", type=str, help="File to the ProteinMPNN pool of already previously-generated sequences.")
parser.add_argument("--interopt_path", type=str, help="Path to the InterOpt directory.")
parser.add_argument("--num_arrays", type=int, help="Number of arrays.")
parser.add_argument("--msa", action="store_true", help="Run with MSA (recycled from start pose's).")
parser.add_argument("--msa_dir", type=str, default="start_pose/msa", help="Folder (relative to the working dir) with *_<chain>_paired.a3m / *_unpaired.a3m per chain.")
parser.add_argument("--af3_extra", type=str, default="", help="Optional YAML list of extra AF3 sequence entries (e.g. a ligand).")
parser.add_argument("--fixed_residues", type=str, default="", help="Binder residues that must never be mutated, e.g. \"G:25,G:90-179\" (PDB numbering of the input pose). Empty = none.")
parser.add_argument("--design_strategy", type=str, default=None, choices=["all", "max_mutations"], help="all: redesign every designable interface residue (default); max_mutations: limit the number of mutations per batch. Default: design_strategy of the trajectory bundle.")
parser.add_argument("--max_mutations", type=int, default=None, help="Cap on mutations per batch (design_strategy max_mutations). Default: bundle.")
parser.add_argument("--min_mutations", type=int, default=None, help="Minimum mutations per batch (default: bundle, else 1).")
parser.add_argument("--max_iterations", type=int, default=None, help="Number of rounds over which the mutation number is annealed (default: bundle, else 20).")
parser.add_argument("--template", type=str, default="", help="YAML with the binder structural template(s) (mmcifPath/queryIndices/templateIndices). Empty = none.")
parser.add_argument("--target_template", type=str, default="", help="Comma-separated CIF template(s) for the target chains, in --target_chains order. Empty = none.")
parser.add_argument("-v", "--verbose", action="store_true", help="Run in verbose mode.")

args = parser.parse_args()

# --- Setup ---
INTEROPT_PATH = args.interopt_path     # InterOpt path
PATH = args.path                   # Working directory path

target_chains = args.target_chains.split(',')

input_pdbfilename = os.path.splitext(os.path.basename(args.input_pdb))[0].removesuffix('_model_0').removesuffix('_model').removesuffix('_seed-1_sample-0')

print(f"INPUT POSE: {args.input_pdb}")

current_dir = os.path.join(PATH, f"round_{args.iteration:03}", f"t{args.trajectory}")
os.makedirs(current_dir, exist_ok=True)
print(f"Trajectory folder {current_dir} was created for redesign of {args.input_pdb}.")

# --- Design strategy: command line, else trajectory bundle, else defaults (= v0.1.0 behaviour) ---
design_strategy = args.design_strategy or _bundle_setting(current_dir, 'design_strategy') or 'all'
_max_mut = args.max_mutations if args.max_mutations is not None else (_bundle_setting(current_dir, 'max_mutations') or None)
max_mutations = int(_max_mut) if _max_mut not in (None, '') else None
min_mutations = args.min_mutations if args.min_mutations is not None else int(_bundle_setting(current_dir, 'min_mutations') or 1)
max_iterations = args.max_iterations if args.max_iterations is not None else int(_bundle_setting(current_dir, 'max_iterations') or 20)
print(f"Design strategy: {design_strategy}" + (f" (max {max_mutations} / min {min_mutations} mutations, annealed over {max_iterations} rounds)" if design_strategy == 'max_mutations' else ""))

mpnn_out_dir = f"{current_dir}/mpnn/"
os.makedirs(mpnn_out_dir, exist_ok=True)
# shutil.copy(args.input_pdb, mpnn_out_dir)

# --- Fixed residues (never mutated), binder chain only ---
_fixed_by_chain = parse_residue_spec(args.fixed_residues)
fixed_residues = _fixed_by_chain.get(args.binder_chain, set())
_ignored = sorted(c for c in _fixed_by_chain if c != args.binder_chain)
if _ignored:
    print(f"[WARN] fixed_residues given for non-binder chain(s) {_ignored}: ignored (only the binder is redesigned).")

# --- Start ProteinMPNN protocol ---
mpnn_out_yaml = os.path.join(mpnn_out_dir, 'sequences_nr.yaml')
if not os.path.exists(mpnn_out_yaml):

    mpnn_sequences = gen_proteinmpnn_interface_designs(mpnn_out_dir, args.input_pdb, args.binder_chain, target_chains, args.mpnn_samples, args.temperature, fixed_residues, verbose=True,
                                                       design_strategy=design_strategy, max_mutations=max_mutations,
                                                       min_mutations=min_mutations, iteration=args.iteration, max_iterations=max_iterations)

    # -- Remove redundant ProteinMPNN sequences iteration-wise ---
    print(f"\nProteinMPNN generated {len(mpnn_sequences)} sequences.\n")
    time.sleep(random.random()) # desynchronize concurrent jobs and avoid generating duplicates
    mpnn_sequences_nr = mpnn_filter(mpnn_sequences, args.mpnn_pool_file)
    print(f"\nA total of {len(mpnn_sequences_nr)} non-redundant sequences were kept.\n")

    # --- Storing phylogeny ---
    print(f"\nStoring phylogeny tree for {args.input_pdb}")
    print(f"· Iteration: {args.iteration}")
    print(f"· Input PDB name: {input_pdbfilename}")

    parent_name = input_pdbfilename
    if (args.iteration == 0) or (not args.input_pdb.startswith('./round_')): # = parent PDB is start pose
        tree = parent_name
    else: # -----------------------------------------------------------------> = parent PDB is NOT start pose

        # 1) Retrieving parent tree
        parent_traj = args.input_pdb.split('/')[2]
        parent_yaml_file = os.path.join(args.path, f"round_{(args.iteration-1):03}/{parent_traj}/mpnn/sequences_nr.yaml")
        with open(parent_yaml_file, 'r') as f:
            parent_yaml = yaml.safe_load(f)
        parent_tree = parent_yaml['tree'] 

        # 2) Retrieving parent iteration
        parent_round = args.input_pdb.split('/')[1]
        parent_it = int(parent_round.split("_")[1])

        # 3) Assigning tree
        if parent_it != args.iteration-1:
            tree = parent_tree + '-' + 'X'
        else:
            tree = parent_tree + '-' + parent_name

    mpnn_sequences_nr['tree']=tree

    # Storing non-redundant data
    mpnn_yaml_nr = os.path.join(mpnn_out_dir, f'sequences_nr.yaml')
    with open(mpnn_yaml_nr, 'w') as o:
        yaml.dump(mpnn_sequences_nr, o)
    print(f"Phylogeny tree {tree} stored in {mpnn_yaml_nr}")

else:
    print("ProteinMPNN output file was encountered. Skipping sequence generation.")
    with open(mpnn_out_yaml) as f:
        mpnn_sequences_nr = yaml.safe_load(f)

# #################################
# 2. Prepare Boltz-2/AF3 input data
# #################################
# Target sequences are read from the input pose, in --target_chains order
_pose = parsePDB(args.input_pdb)
target_seqs = []
for c in target_chains:
    _sel = _pose.select(f"protein and chain {c}")
    if _sel is None:
        sys.exit(f"Target chain {c} not found in input pose {args.input_pdb}")
    target_seqs.append(_sel.ca.getSequence())

if args.verbose:
    print("\nPreparing AF3 input...")
    print(f"Target sequences:")
    for c, seq in zip(target_chains, target_seqs):
        print(f"· Chain {c}: {seq}")

mpnn_sequences_nr.pop("tree", None)
total_seqs = len(mpnn_sequences_nr)
chunk_size = math.ceil(total_seqs/args.num_arrays)
for part_idx, chunk in enumerate(chunked(mpnn_sequences_nr.items(), chunk_size)):
    for name, data in chunk:
        prepare_af3_json(current_dir, name, args.binder_chain, data['sequence'], target_chains, target_seqs,
                         args.iteration, part_idx, PATH, args.template, args.target_template,
                         args.msa, args.msa_dir, args.af3_extra)