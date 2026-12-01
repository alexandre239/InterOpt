from prody import *
from pyrosetta import *
import pyrosetta.rosetta.core.select.residue_selector as selector
from pyrosetta.rosetta.protocols.moves import DsspMover
import io
from contextlib import redirect_stdout


def get_prody_residues(pdbfile, chains):
    confProDy(verbosity='none')  # Suppress excessive output
    structure = parsePDB(pdbfile)
    chain_residues = {}
    
    for chain in structure.getHierView():
        if chain.getChid() in chains:
            res_indices = [res.getResnum() for res in chain]
            chain_residues[chain.getChid()] = res_indices
        # print(f"ProDy - Chain {chain.getChid()} residues: {res_indices}")

    return chain_residues

def update_interface_positions_with_resnames(pdbfile, interface_positions_by_chain):

    three_to_one_map = {
        'ALA': 'A', 'CYS': 'C', 'ASP': 'D', 'GLU': 'E', 'PHE': 'F',
        'GLY': 'G', 'HIS': 'H', 'ILE': 'I', 'LYS': 'K', 'LEU': 'L',
        'MET': 'M', 'ASN': 'N', 'PRO': 'P', 'GLN': 'Q', 'ARG': 'R',
        'SER': 'S', 'THR': 'T', 'VAL': 'V', 'TRP': 'W', 'TYR': 'Y'
    }

    updated_interface_positions_by_chain = {}
    struct = parsePDB(pdbfile)
    for chain_id, resnums in interface_positions_by_chain.items():
        resnum_dict = {}
        selection = struct.select(f"protein and chain {chain_id} and resnum {' '.join(map(str, resnums))}")
        hv = selection.getHierView()
        for residue in hv[chain_id]:
            resnum = residue.getResnum()
            resname = residue.getResname()
            resname_one = three_to_one_map[resname]
            resnum_dict[resnum] = resname_one
        updated_interface_positions_by_chain[chain_id] = resnum_dict
    
    return updated_interface_positions_by_chain

def calc_interface_pyrosetta(pdbfile, binder_chain, receptor_chains, get_resnames=False,
                             return_dict=True, verbose=False,
                             cb_dist_cut=11.0):
    
    with io.StringIO() as f, redirect_stdout(f):
        init('-mute all')

    chains = receptor_chains + [binder_chain]

    # Get residues from ProDy (accounts for gaps)
    prody_chain_residues = get_prody_residues(pdbfile, chains)

    pose = pose_from_pdb(pdbfile)
    if verbose:
        print("Defining chain selectors for all chains")

    chain_selectors = {}
    chain_residues = {}
    chain_positions_dict = {}
    receptor_selector = selector.OrResidueSelector()

    for chain_id, prody_resis in prody_chain_residues.items():
        chain_selector = selector.ChainSelector()
        chain_vector_string = pyrosetta.rosetta.utility.vector1_std_string()
        chain_vector_string.extend([chain_id])
        chain_selector.set_chain_strings(chain_vector_string)
        
        pyrosetta_residues = list(pyrosetta.rosetta.core.select.get_residues_from_subset(chain_selector.apply(pose)))
        if verbose:
            print(f"PyRosetta - Chain {chain_id} residues: {pyrosetta_residues}")

        chain_selectors[chain_id] = chain_selector
        chain_residues[chain_id] = pyrosetta_residues
        chain_positions_dict[chain_id] = {r: prody_resis[i] for i, r in enumerate(pyrosetta_residues)}

        if chain_id in receptor_chains:
            receptor_selector.add_residue_selector(chain_selector)

    if verbose:
        print(f"Chain positions dictionary: {chain_positions_dict}")

    # print(chain_selectors)
    binder_selector = chain_selectors[binder_chain]
    receptor_residues = list(pyrosetta.rosetta.core.select.get_residues_from_subset(receptor_selector.apply(pose)))
    if verbose:
        print(f"Receptor selector includes residues: {receptor_residues}")

    if verbose:
        print("Calculating residues at interface for multimer predictions")
    interface_by_vector_selector = selector.InterGroupInterfaceByVectorSelector()
    interface_by_vector_selector.group1_selector(binder_selector)
    interface_by_vector_selector.group2_selector(receptor_selector)
    interface_by_vector_selector.cb_dist_cut(cb_dist_cut)
    interface_by_vector_selector.nearby_atom_cut(5.5)
    
    interface_resis = list(pyrosetta.rosetta.core.select.get_residues_from_subset(interface_by_vector_selector.apply(pose)))
    if verbose:
        print(f"Interface residues: {interface_resis}")

    # Get pyRosetta's numbered interface residues per chain
    interface_resis_by_chain = {chain_id: [r for r in interface_resis if r in chain_residues[chain_id]] for chain_id in prody_chain_residues}

    # Translate pyRosetta's residue positions to proDy
    interface_positions_by_chain = {
        chain_id: [chain_positions_dict[chain_id][int_resi] for int_resi in int_resis]
        for chain_id, int_resis in interface_resis_by_chain.items()
    }

    for chain_id, positions in interface_positions_by_chain.items():
        if verbose:
            print(f"Chain {chain_id}: Interface positions starting from 1 and accounting for gaps: {positions}")

    interface_positions_by_chain_list = [interface_positions_by_chain[chain_id] for chain_id in sorted(interface_positions_by_chain.keys())]
    if verbose:
        print(f"Ordered interface positions by chain: {interface_positions_by_chain_list}")

    # Get resnames if desired
    if get_resnames:
        interface_positions_by_chain = update_interface_positions_with_resnames(pdbfile, interface_positions_by_chain)
            
    return interface_positions_by_chain if return_dict else interface_positions_by_chain_list


