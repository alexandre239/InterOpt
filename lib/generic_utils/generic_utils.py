import warnings
warnings.filterwarnings("ignore")

import os, sys
import json
import datetime
import re

# BioPython
from Bio import PDB
from Bio.PDB import PDBParser, MMCIFParser, PDBIO
from Bio.PDB.PDBIO import Select
from Bio import SeqIO
from Bio import pairwise2
from Bio.pairwise2 import format_alignment

# proDy
from prody import *

# pipeline modules
from .cif_parser_utils import (
    # ACCEPT_DEFAULT_TERMS,
    # DEFAULT_API_SERVER,
    # NO_GPU_FOUND,
    # CIF_REVISION_DATE,
    # get_commit,
    # safe_filename,
    # setup_logging,
    CFMMCIFIO
    )

# Copied from batch.py
modified_mapping = {
  "MSE" : "MET", "MLY" : "LYS", "FME" : "MET", "HYP" : "PRO",
  "TPO" : "THR", "CSO" : "CYS", "SEP" : "SER", "M3L" : "LYS",
  "HSK" : "HIS", "SAC" : "SER", "PCA" : "GLU", "DAL" : "ALA",
  "CME" : "CYS", "CSD" : "CYS", "OCS" : "CYS", "DPR" : "PRO",
  "B3K" : "LYS", "ALY" : "LYS", "YCM" : "CYS", "MLZ" : "LYS",
  "4BF" : "TYR", "KCX" : "LYS", "B3E" : "GLU", "B3D" : "ASP",
  "HZP" : "PRO", "CSX" : "CYS", "BAL" : "ALA", "HIC" : "HIS",
  "DBZ" : "ALA", "DCY" : "CYS", "DVA" : "VAL", "NLE" : "LEU",
  "SMC" : "CYS", "AGM" : "ARG", "B3A" : "ALA", "DAS" : "ASP",
  "DLY" : "LYS", "DSN" : "SER", "DTH" : "THR", "GL3" : "GLY",
  "HY3" : "PRO", "LLP" : "LYS", "MGN" : "GLN", "MHS" : "HIS",
  "TRQ" : "TRP", "B3Y" : "TYR", "PHI" : "PHE", "PTR" : "TYR",
  "TYS" : "TYR", "IAS" : "ASP", "GPL" : "LYS", "KYN" : "TRP",
  "CSD" : "CYS", "SEC" : "CYS"
}

# Copied from batch.py
class ReplaceOrRemoveHetatmSelect(Select):
  def accept_residue(self, residue):
    hetfield, _, _ = residue.get_id()
    if hetfield != " ":
      if residue.resname in modified_mapping:
        # set unmodified resname
        residue.resname = modified_mapping[residue.resname]
        # clear hetatm flag
        residue._id = (" ", residue._id[1], " ")
        t = residue.full_id
        residue.full_id = (t[0], t[1], t[2], residue._id)
        return 1
      return 0
    else:
      return 1

def mmcif_to_pdb(cif_file):
    """Convert an MMCIF file to a PDB file."""
    cif_dir = os.path.dirname(cif_file)
    cif_basename = os.path.basename(cif_file)
    cif_name = os.path.splitext(cif_basename)[0]
    # Parse CIF
    cif_parser = MMCIFParser(QUIET=True)
    structure = cif_parser.get_structure(cif_name, cif_file)
    # Convert CIF to PDB and save it
    pdb_file = os.path.join(cif_dir, f"{cif_name}.pdb")
    pdb_io = PDBIO()
    pdb_io.set_structure(structure)
    pdb_io.save(pdb_file)
    return pdb_file


def get_chain_lengths(pdb_path):
    chain_residues = {}

    with open(pdb_path, "r") as f:
        for line in f:
            if line.startswith("ATOM"):
                chain_id = line[21]
                res_uid = (line[17:20].strip(), line[22:26].strip())
                if chain_id not in chain_residues:
                    chain_residues[chain_id] = set()
                chain_residues[chain_id].add(res_uid)

    # convert residue sets to lengths
    return {chain: len(residues) for chain, residues in chain_residues.items()}


    

def get_aligned_idxs(aligned_query, aligned_template):

    query_indices = []
    template_indices = []

    query_pos, template_pos = 0, 0

    for aligned_q, aligned_t in zip(aligned_query, aligned_template):
        if aligned_q != '-' and aligned_t != '-':
            query_indices.append(query_pos)
            template_indices.append(template_pos)
        if aligned_q != '-':
            query_pos += 1
        if aligned_t != '-':
            template_pos += 1

    return query_indices, template_indices

def parse_residue_spec(spec):
    """Parse a residue specification such as "G:25,G:90-179,B:7" into
    {chain: set(resnums)}. Resnums are PDB numbering of the input pose. Empty -> {}."""
    out = {}
    for tok in (t.strip() for t in (spec or "").split(",")):
        if not tok:
            continue
        m = re.fullmatch(r"(\w+):(\d+)(?:-(\d+))?", tok)
        if not m:
            raise ValueError(f"Bad residue spec '{tok}' (expected <chain>:<n> or <chain>:<start>-<end>)")
        chain, a, b = m.group(1), int(m.group(2)), m.group(3)
        out.setdefault(chain, set()).update(range(a, int(b) + 1) if b else [a])
    return out


######################################
#        PROTEIN OPERATIONS          #
######################################

def calc_rmsd(model, ref, 
              mod_transform, ref_transform, 
              mod_selection, ref_selection, verbose=False):

    """
    Calculate RMSD (Root Mean Square Deviation) values for the given model and reference structures.
    Parameters:
    - model (object): The model structure object to be analyzed.
    - mod_transform (object): The model structure object for aligning.
    - ref_transform (object): The reference structure object for aligning.
    - ref_rmsd (object): The reference structure object for RMSD calculation.
    - mod_selection (str): The residue selection for the transformed model region to be used for RMSD calc.

    Returns:
    float: The calculated RMSD value between the reference structure and the selected region of the model.
    """

    # calc transformation
    transformation = calcTransformation(mod_transform, ref_transform)
    superimposed_model = applyTransformation(transformation, model)
    
    # select prody objects
    mod_sel_sup = superimposed_model.select(mod_selection)
    ref_sel = ref.select(ref_selection)

    if verbose:
        print("Model's residue selection for RMSD calculation:")
        print(mod_sel_sup.ca.getResnums())
        print("\nReference's residue selection for RMSD calculation:")
        print(ref_sel.ca.getResnums())

    # get rmsd
    rmsd = calcRMSD(ref_sel.ca, mod_sel_sup.ca)
    
    return rmsd


