import sys, os, shlex
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib"))   # InterOpt shared modules
from argparse import *
from pyrosetta import init
#from pyrosetta.rosetta.protocols.rosetta_scripts import XmlObjects
from pyrosetta import *
from pyrosetta.rosetta import *
import numpy as np
from prody import parsePDB
from prody import *
import glob
import json, yaml
import subprocess
import csv
from tqdm import tqdm
import copy
import re
from pathlib import Path
from itertools import chain
import tempfile
import math

from more_itertools import chunked

# from moleculekit.molecule import Molecule
# from moleculekit.writers import PDBwrite

# ANALYSIS
import pandas as pd

from ipsae_utils import calc_ipsae, read_ipsae, process_ipsae
from generic_utils.generic_utils import calc_rmsd, get_chain_lengths, mmcif_to_pdb
from generic_utils.pyrosetta_utils import calc_interface_pyrosetta

def _bundle_value(line: str) -> str:
    """Value of a shell-escaped `key=value` bundle line ('' if empty)."""
    parts = shlex.split(line.split('=', 1)[1])
    return parts[0] if parts else ''

def _resolve(work_path: str, p: str) -> str:
    """Resolve a config path against the working directory."""
    return p if os.path.isabs(p) else os.path.join(work_path, p)

def write_to_csv(data: dict, output_file: str):

    # file_exists = os.path.exists(output_file) and os.path.getsize(output_file) > 0
    print(f"\nWriting metrics in {output_file}...")

    with open(output_file, "w", newline="") as csvfile:
        writer = csv.DictWriter(csvfile, fieldnames=list(data.keys()))
        writer.writeheader()
        writer.writerow(data)
    
    print(f"Metrics were successfully saved!")


def structural_metrics(mod, bmod, ref, bref, binder_chain, target_chains, align_on):
    """
    L-RMSD against the reference pose.
      align_on='binder': superpose on the binder, RMSD of each target chain;
                         returns ({target chain: rmsd}, mean over target chains).
      align_on='target': superpose on all target chains together, RMSD of the binder;
                         returns ({}, rmsd).
    """
    if align_on == 'binder':
        by_chain = {}
        for cid in target_chains:
            by_chain[cid] = calc_rmsd(model=mod, ref=ref,
                                      mod_transform=bmod.ca, ref_transform=bref.ca,
                                      mod_selection=f"chain {cid}",
                                      ref_selection=f"chain {cid}")
        return by_chain, sum(by_chain.values())/len(by_chain)

    elif align_on == 'target':
        target_selector = ' '.join(target_chains)
        tmod = mod.select(f"protein and chain {target_selector}")
        tref = ref.select(f"protein and chain {target_selector}")
        lrmsd = calc_rmsd(model=mod, ref=ref,
                          mod_transform=tmod.ca, ref_transform=tref.ca,
                          mod_selection=f"chain {binder_chain}",
                          ref_selection=f"chain {binder_chain}")
        return {}, lrmsd

    raise ValueError(f"align_on must be 'binder' or 'target', got '{align_on}'")

def get_continuous_interface_idxs(interface_resnums : dict, chain_lengths : dict):

    prev_cid = ''
    prev_length = 0
    int_idxs_cont = {}
    for cid, int_resis in sorted(interface_resnums.items(), key=lambda x: x[0]):
        
        if prev_cid != '':
            prev_length += chain_lengths[prev_cid]
        
        int_idxs = [r-1 + prev_length for r in int_resis] # -1 bc we pass them to idxs
        int_idxs_cont[cid]=int_idxs

        prev_cid = cid

    return int_idxs_cont

def af3_metrics(name, mod, bmod, binder_chain, target_chains,
                interface_resnums : dict, chain_lengths : dict,
                confidences_json, summary_confidences_json):
    """
    AF3 confidence metrics of a binder vs any number of target chains.
    Per target chain X: iplddt, iptm and ipae (binder<->X). Aggregates: iptm (single non-empty
    target interface -> that chain's ipTM; several -> AF3's chain_iptm of the binder) and ipae
    (all target interface residues together). All averages are over both directions.
    """

    name = name.lower()

    with open(confidences_json, "r") as f:
        confidences = json.load(f)
    with open(summary_confidences_json, "r") as f:
        summary_confidences = json.load(f)

    out = {'iplddt_target': {}, 'iptm_target': {}, 'ipae_target': {}}

    # --- pLDDT ---
    print(f"\n --- Calculating pLDDT ---")
    out['plddt_binder'] = float(np.mean(bmod.getBetas()))
    print("binder pLDDT:", out['plddt_binder'])

    # --- ipLDDT (binder and every target chain) ---
    b_int_resnums = interface_resnums.get(binder_chain, [])
    bmod_int = (
        bmod.select(f"resnum {' '.join(map(str, b_int_resnums))}")
        if len(b_int_resnums) > 0 else None
    )
    out['iplddt_binder'] = float(np.mean(bmod_int.getBetas())) if bmod_int is not None else "None"
    print("binder ipLDDT:", out['iplddt_binder'])

    for cid in target_chains:
        t_int_resnums = interface_resnums.get(cid, [])
        if len(t_int_resnums) > 0:
            tmod_int = mod.select(f"protein and chain {cid}").select(f"resnum {' '.join(map(str, t_int_resnums))}")
            out['iplddt_target'][cid] = float(np.mean(tmod_int.getBetas())) if tmod_int is not None else "None"
        else:
            out['iplddt_target'][cid] = "None"
        print(f"target {cid} ipLDDT:", out['iplddt_target'][cid])

    # --- ipAE (binder <-> target) ---
    # Normalize interface residues to continuous numbering
    int_idxs_cont = get_continuous_interface_idxs(interface_resnums, chain_lengths)
    b_intres_idxs_cont = int_idxs_cont.get(binder_chain, [])
    pae_matrix = np.array(confidences['pae'])

    def _ipae(t_idxs):
        # mean of the binder->target and target->binder blocks (accounts for ipAE's asymmetry)
        if len(b_intres_idxs_cont) > 0 and len(t_idxs) > 0:
            return float(np.mean([
                pae_matrix[np.ix_(b_intres_idxs_cont, t_idxs)].mean(),
                pae_matrix[np.ix_(t_idxs, b_intres_idxs_cont)].mean()
            ]))
        return "None"

    for cid in target_chains:
        out['ipae_target'][cid] = _ipae(int_idxs_cont.get(cid, []))
    out['ipae'] = _ipae(list(chain.from_iterable(int_idxs_cont.get(cid, []) for cid in target_chains)))

    # --- pTM ---
    mod_all_chains = sorted([binder_chain] + list(target_chains))
    b_pos = mod_all_chains.index(binder_chain)
    out['ptm_binder'] = float(summary_confidences['chain_ptm'][b_pos])

    # --- ipTM ---
    for cid in target_chains:
        t_pos = mod_all_chains.index(cid)
        if len(b_int_resnums) > 0 and len(interface_resnums.get(cid, [])) > 0:
            iptm_bt = float(summary_confidences['chain_pair_iptm'][b_pos][t_pos])
            iptm_tb = float(summary_confidences['chain_pair_iptm'][t_pos][b_pos])
            out['iptm_target'][cid] = float(np.mean([iptm_bt, iptm_tb]))
        else:
            out['iptm_target'][cid] = "None"

    if len(b_int_resnums) > 0:
        contacting = [cid for cid in target_chains if len(interface_resnums.get(cid, [])) > 0]
        if len(contacting) == 0:
            out['iptm_binder'] = "None"
        elif len(contacting) == 1:
            out['iptm_binder'] = out['iptm_target'][contacting[0]]
        else:
            out['iptm_binder'] = float(summary_confidences['chain_iptm'][b_pos])
    else:
        out['iptm_binder'] = "None"

    return out


def get_ipsae(ipsae_script_path, pdb_path, confidences_json_path, metadata, binder_chain, target_chains, pae_cutoff=10, dist_cutoff=10):

    # --- 1. Calculate ipSAE ---
    calc_ipsae(ipsae_script_path, confidences_json_path, pdb_path, pae_cutoff, dist_cutoff, binder_chain, target_chains)

    # --- 2. Retrieve and process ipSAE metrics ---       
    # Read ipSAE data
    ipsae_pro_path = read_ipsae(metadata, pdb_path)

    # --- 3. Process ipSAE data ---
    return process_ipsae(ipsae_pro_path, binder_chain, target_chains)

# def split_structures(file1, output_file):
    
#     mol1 = Molecule(file1)
#     mol1.filter(np.where(mol1.chain == 'B')[0])
    
#     PDBwrite(mol1, output_file, mode='pdb')
#     print(f"Splitted structure saved to {output_file}")

def run_prefiltering(data : dict,
                     prefiltering_yaml : str,
                     verbose : bool = False):

    if verbose:
        print(f"\n· Calculating prefiltering metrics...")

    if not prefiltering_yaml:
        print("\nNo prefiltering_yaml set: prefiltering skipped (all designs pass).")
        return True

    with open(prefiltering_yaml) as f:
        prefiltering_metrics = yaml.safe_load(f)
    print(f"\nPrefiltering designs with following cutoffs ({prefiltering_yaml}):")
    print(prefiltering_metrics)

    for metric, cutoff in prefiltering_metrics.items():
        if 'plddt' in metric and 0 < float(cutoff) <= 1:
            print(f"[WARNING] Prefilter cutoff {metric}={cutoff}: pLDDT is on a 0-100 scale here, so this cutoff "
                  f"will never reject anything. Use e.g. {metric}: 70.")

    for metric, cutoff in prefiltering_metrics.items():

        if 'rmsd' in metric:
            if data[metric] > cutoff:
                return False
        else:
            if data[metric] < cutoff:
                return False

    return True

def af3_output_check(path, cif_path, output_dir, iteration, trajectory, array):

    reports_dir = os.path.join(path, "round_reports")
    os.makedirs(reports_dir, exist_ok=True)
    report_file = os.path.join(reports_dir, f"round_{iteration:03}_t{trajectory}_a{array}_af3.txt")
    if not os.path.exists(output_dir) or not os.path.exists(cif_path):
        print(f"AF3 output directory {output_dir} was either not found or has missing AF3 data. Reporting and skipping metrics calculation")
        open(report_file, "a").close()
        # sys.exit(1)
        return False
    else:
        try:
            os.remove(report_file)
        except FileNotFoundError:
            pass
        
    return True

def main(args=None):

    parser = ArgumentParser(description="Analyze AF3 predictions of a binder against one or more target chains.")
    parser.add_argument("path", type=str, help="Path to the working directory.")
    parser.add_argument("--interopt_path", type=str, help="Path to the InterOpt directory.")
    parser.add_argument("--iteration", type=int, required=True, help="Iteration.")
    parser.add_argument("-t", "--trajectory", type=int, required=True, help="Trajectory index.")
    # parser.add_argument("--parent_pdb_path", type=str, required=False, help="Path to the parent pose.")   
    parser.add_argument("--num_arrays", type=int, required=True, help="Number of arrays.")
    parser.add_argument("--array", type=int, required=True, help="Current array.")
    parser.add_argument("--binder_chain", "--binder_chain", type=str, required=True, help="Chain ID of the binder.")
    parser.add_argument("--target_chains", "--target_chains", type=str, required=True, help="Chain IDs of the receptor(s), comma separated.")
    # parser.add_argument("--scoring_function", type=str, help="Name of scoring function to evaluate through MCMC.")
    parser.add_argument("--af3_name", type=str, default='af3', help="AF3 directory name")
    # parser.add_argument("--seed_range", type=str, default="", help="Range of seeds to analyze (for parallelization purposes)")
    # parser.add_argument("--force", action="store_true", help="Recalculate all metrics regardless of existing values.")
    parser.add_argument("--align_on", type=str, default=None, choices=["target", "binder"], help="Superposition used for L-RMSD (default: bundle align_on, else target).")
    parser.add_argument("--force", action="store_true", help="Force metric calculation (regardless of preexisting csv file).")    
    parser.add_argument("-v", "--verbose", action="store_true", help="Whether to run in verbose mode.")

    if args is None:
        args = parser.parse_args()
    else:
        args = parser.parse_args(args)

    target_chains = args.target_chains.split(',')

    #####################################
    #           RUN ANALYSIS            #
    #####################################

    # --- paths ---
    INTEROPT_PATH = args.interopt_path
    WORK_PATH = os.path.abspath(args.path)

    # --- scripts ---
    ipsae_py_path = os.path.join(INTEROPT_PATH, 'tools/ipsae.py')

    # --- trajectory metadata --- (reading bundle)
    template = ref_pose = prefiltering_yaml = align_on = ''
    traj_dir = os.path.join(args.path, f"round_{args.iteration:03}/t{args.trajectory}")
    try:
        bundle   = glob.glob(os.path.join(traj_dir, '*.bundle'))[0]
        with open(bundle) as b:
            for l in b:
                l = l.strip()
                if l.startswith('template='):
                    template = _bundle_value(l)
                if l.startswith('ref_pose='):
                    ref_pose = _bundle_value(l)
                if l.startswith('prefiltering_yaml='):
                    prefiltering_yaml = _bundle_value(l)
                if l.startswith('align_on='):
                    align_on = _bundle_value(l)
                if l.startswith('msa'):
                    msa = l.split('=')[-1]
                if l.startswith('mpnn_t'):
                    mpnn_t = l.split('=')[-1]
                if l.startswith('boltzmann_t'):
                    boltzmann_t = l.split('=')[-1]
    except FileNotFoundError as e:
        print(f"[WARN] {e}")
        template = ref_pose = prefiltering_yaml = align_on = msa = mpnn_t = boltzmann_t = None
    
    # --- proDy data for reference structures ---
    align_on = args.align_on or align_on or 'target'
    print(f"· L-RMSD: superposing on the {align_on}")
    if not ref_pose:
        sys.exit("ref_pose is not set in the trajectory bundle (config.bundle: ref_pose=<path to reference pose>).")
    REF_POSE = _resolve(WORK_PATH, ref_pose)
    print(f"· Using ref pose: {REF_POSE}")
    ref  = parsePDB(REF_POSE)
    bref = ref.select(f"protein and chain {args.binder_chain}")

    # --- Sequence data (pt. 1) ---
    sequences_yaml = os.path.join(args.path, f"round_{args.iteration:03}/t{args.trajectory}/mpnn/sequences_nr.yaml")
    with open(sequences_yaml) as f:
        sequences = yaml.safe_load(f)
    sequences.pop("tree", None)
    items = list(sequences.items())
    print(len(items))
    print(args.num_arrays)
    size = math.ceil(len(items)/args.num_arrays)
    chunks = [dict(chunk) for chunk in chunked(items, size)]

    print(f"Current path: {args.path}")
    print(f"Current iteration: {args.iteration}")
    print(f"Current trajectory: {args.trajectory}")
    print(f"Path to sequences YAML: {sequences_yaml}")
    print(f"Total number of sequences: {len(items)}")
    print(f"Total number of arrays: {args.num_arrays}")
    print(f"Array size: {size}")
    print(f"Number of chunks: {len(chunks)}")
    print(f"Current array number {args.array}")

    if args.array >= len(chunks):
        print("Array out of scope, aborting")
        sys.exit()

    print(chunks[args.array])

    for name in chunks[args.array]:

        seed = 1
        sample = 0

        output_dir = os.path.join(args.path, f"round_{args.iteration:03}/t{args.trajectory}/{args.af3_name}/af3_output_i{args.iteration:03}_a{args.array}")
        pred_dir   = os.path.join(output_dir, f"{name}/seed-{seed}_sample-{sample}")
        cif_path = os.path.join(pred_dir, f'{name}_seed-{seed}_sample-{sample}_model.cif')

        # Sanity check
        check = af3_output_check(args.path, output_dir, cif_path, args.iteration, args.trajectory, args.array)
        if not check:
            continue
        
        # Starting analysis
        print("\nNow on:", pred_dir)
        pdb_path = os.path.splitext(cif_path)[0] + '.pdb'
        if not os.path.exists(pdb_path):
            pdb_path = mmcif_to_pdb(cif_path)

        print(f" - PDB path: {pdb_path}")
        pdb_dir = os.path.dirname(pdb_path)
        output_file = os.path.join(pdb_dir, "metrics.csv")

        if os.path.exists(output_file) and not args.force:
            print(f"Metrics already calculated for {pdb_path}. Skipping.")
            continue

        # --- Sequence data (pt. 2) ---
        sequence = sequences[name]["sequence"]
        pMPNN = float(sequences[name]["pMPNN"])
        seq_recovery = float(sequences[name]["seq_recovery"])

        # sample = pdb_file.split('_')[-1].split('.')[0]
        metadata = ['\t'.join(['id', 'seed', 'sample']), '\t'.join([name, str(seed), str(sample)])]
        chain_lengths = get_chain_lengths(pdb_path)
        interface_resnums = calc_interface_pyrosetta(pdb_path, args.binder_chain, target_chains, verbose=True)
        print(f"Interface resnums: {interface_resnums}")
        
        # --- Calculate metrics ---
        mod = parsePDB(pdb_path)
        bmod = mod.select(f"protein and chain {args.binder_chain}")
        # Confidence metrics
        ## Reading JSON files ##
        all_confidences_json_files = glob.glob(os.path.join(pred_dir, "*.json"))
        confidences_json = [f for f in all_confidences_json_files if ('confidences' in f and not 'summary_confidences' in f) or 'full_data' in f][0] # AF3 SERVER: *full_data* / AF3 LOCAL: *confidences.json
        summary_confidences_json = [f for f in all_confidences_json_files if 'summary_confidences' in f][0]

        metrics = af3_metrics(name=name,
                              mod=mod,
                              bmod=bmod,
                              binder_chain=args.binder_chain,
                              target_chains=target_chains,
                              interface_resnums=interface_resnums,
                              chain_lengths=chain_lengths,
                              confidences_json=confidences_json,
                              summary_confidences_json=summary_confidences_json)

        ipsae_data = get_ipsae(ipsae_py_path, pdb_path, confidences_json, metadata, args.binder_chain, target_chains)

        # Structural metrics
        lrmsd_by_target, lrmsd = structural_metrics(mod, bmod, ref, bref, args.binder_chain, target_chains, align_on)

        # --- Collect data in dictionary ---
        # metadata
        data = dict()
        data['id'] = name
        data['seed'] = seed
        data['sample'] = sample
        data['binder_cid'] = args.binder_chain
        data['target_cids'] = ','.join(target_chains)

        # confidence data
        for cid in target_chains:
            data[f'iptm_binder_target{cid}'] = metrics['iptm_target'][cid]
        data['iptm_binder'] = metrics['iptm_binder']
        data['plddt_binder'] = metrics['plddt_binder']
        data['iplddt_binder'] = metrics['iplddt_binder']
        for cid in target_chains:
            data[f'iplddt_target{cid}'] = metrics['iplddt_target'][cid]
        data['ptm_binder'] = metrics['ptm_binder']
        for cid in target_chains:
            data[f'ipae_binder_target{cid}'] = metrics['ipae_target'][cid]
        data['ipae'] = metrics['ipae']

        # ipsae
        data.update(ipsae_data)
        data['ipsae_min_avg'] = sum(data[f'ipsae_min_{cid}{args.binder_chain}'] for cid in target_chains)/len(target_chains)

        # structural data
        for cid, value in lrmsd_by_target.items():
            data[f'lrmsd_target{cid}'] = value
        data['lrmsd'] = lrmsd
        data['int_nres_binder'] = len(interface_resnums[args.binder_chain])
        for cid in target_chains:
            data[f'int_nres_target{cid}'] = len(interface_resnums[cid])

        # sequence data
        data['sequence']     = sequence
        data['pMPNN']        = pMPNN
        data['seq_recovery'] = seq_recovery

        # traj metadata
        data['template']    = os.path.splitext(os.path.basename(template))[0] if template else None
        data['msa']         = msa
        data['mpnn_t']      = mpnn_t
        data['boltzmann_t'] = boltzmann_t

        # more metadata
        data['model_pdb_path'] = pdb_path

        # --- 4. Pre-filter sequences ---
        prefilter_pass = run_prefiltering(data, _resolve(WORK_PATH, prefiltering_yaml) if prefiltering_yaml else '', args.verbose)
        if prefilter_pass:
            data['prefilter_pass']=True
        else:
            data['prefilter_pass']=False
        
        # --- 5. Store data ---
        write_to_csv(data, output_file)

if __name__ == '__main__':
    main()