import os, json, yaml
import shutil
import glob
import subprocess


def _abs(work_path, p):
    """Resolve p against the working directory (absolute paths pass through)."""
    return p if os.path.isabs(p) else os.path.abspath(os.path.join(work_path, p))


def load_templates(template, work_path):
    """Binder templates from a YAML file: one mapping or a list of mappings, each with
    mmcifPath / queryIndices / templateIndices. Empty -> no templates."""
    if not template:
        return []
    with open(_abs(work_path, template)) as f:
        data = yaml.safe_load(f)
    templates = data if isinstance(data, list) else [data]
    for t in templates:
        t["mmcifPath"] = _abs(work_path, t["mmcifPath"])
    return templates


def target_templates(target_template, target_seqs, work_path):
    """One full-length template per target chain, from a comma-separated list of CIFs
    (same order as target_chains). Empty -> no target templates."""
    paths = [x.strip() for x in (target_template or "").split(",") if x.strip()]
    if not paths:
        return [[] for _ in target_seqs]
    if len(paths) != len(target_seqs):
        raise ValueError(f"target_template has {len(paths)} CIF(s) for {len(target_seqs)} target chain(s)")
    return [[{"mmcifPath": _abs(work_path, p),
              "queryIndices": list(range(len(seq))),
              "templateIndices": list(range(len(seq)))}] for p, seq in zip(paths, target_seqs)]


def get_msa(input_msa_path, af3_input_dir, name, binder_seq, binder_chain):
    """Copy the start-pose alignments next to the AF3 input and write the design's sequence
    as the query of the binder's alignments."""
    output_msa_path = os.path.join(af3_input_dir, f"msa_{name}")
    os.makedirs(output_msa_path, exist_ok=True)

    for a3m in glob.glob(os.path.join(input_msa_path, "*.a3m")):
        shutil.copy(a3m, output_msa_path)

    for a3m in glob.glob(os.path.join(output_msa_path, f"*_{binder_chain}_*paired.a3m")):
        cmd = f"sed -i '2s|.*|{binder_seq}|' {a3m}"
        subprocess.run(cmd, shell=True, check=True)


def find_msa(msa_dir, chain_id, kind):
    """The alignment of one chain. Convention: <anything>_<chain id>_paired.a3m / _unpaired.a3m."""
    hits = glob.glob(os.path.join(msa_dir, f"*_{chain_id}_{kind}.a3m"))
    if len(hits) != 1:
        raise FileNotFoundError(f"Expected exactly one '*_{chain_id}_{kind}.a3m' in {msa_dir}, found {len(hits)}")
    return hits[0]


def prepare_af3_json(t_path, name, binder_chain, binder_seq, target_chains, target_seqs,
                     iteration_num, array, work_path, template="", target_template="",
                     msa=False, msa_dir="start_pose/msa", extra_sequences=""):
    """Write the AlphaFold3 input JSON for one design: the binder plus any number of target
    chains, for any protein system.

    - Chains are written in sorted chain-ID order (the analysis relies on this order).
    - Binder templates: YAML `template`; target templates: comma-separated CIFs `target_template`
      in `target_chains` order.
    - MSAs (if `msa`): looked up in `msa_dir` (relative to the working directory) as
      *_<chain id>_paired.a3m / *_<chain id>_unpaired.a3m for every chain.
    - `extra_sequences`: optional YAML list of additional AF3 sequence entries (e.g. a ligand or ion).
    """
    work_path = os.path.abspath(work_path)
    target_chains, target_seqs = list(target_chains), list(target_seqs)
    if len(target_chains) != len(target_seqs):
        raise ValueError("target_chains and target_seqs differ in length")
    if len({binder_chain, *target_chains}) != len(target_chains) + 1:
        raise ValueError(f"Chain IDs must be unique: binder {binder_chain}, targets {target_chains}")

    chains = {binder_chain: (binder_seq, load_templates(template, work_path))}
    for cid, seq, tpl in zip(target_chains, target_seqs, target_templates(target_template, target_seqs, work_path)):
        chains[cid] = (seq, tpl)

    # Create AF3 target directory
    iteration_num = int(iteration_num)
    af3_input_dir = os.path.join(t_path, f"af3/af3_i{iteration_num:03}_a{array}")
    os.makedirs(af3_input_dir, exist_ok=True)

    # --- MSA ---
    if msa:
        get_msa(_abs(work_path, msa_dir), af3_input_dir, name, binder_seq, binder_chain)
        out_msa = os.path.join(os.path.abspath(af3_input_dir), f"msa_{name}")
        pairedMsa_key, unpairedMsa_key = "pairedMsaPath", "unpairedMsaPath"
        paired = {cid: find_msa(out_msa, cid, "paired") for cid in chains}
        unpaired = {cid: find_msa(out_msa, cid, "unpaired") for cid in chains}
    else:
        pairedMsa_key, unpairedMsa_key = "pairedMsa", "unpairedMsa"
        paired = unpaired = {cid: "" for cid in chains}

    sequences = []
    for cid in sorted(chains):
        seq, templates = chains[cid]
        sequences.append({
            "protein": {
                "id": cid,
                "sequence": seq,
                "modifications": [],
                unpairedMsa_key: unpaired[cid],
                pairedMsa_key: paired[cid],
                "templates": templates
            }
        })

    if extra_sequences:
        with open(_abs(work_path, extra_sequences)) as f:
            sequences.extend(yaml.safe_load(f))

    data = {
        "dialect": "alphafold3",
        "version": 2,
        "name": name,
        "modelSeeds": [1],
        "sequences": sequences
    }

    # Store AF3 input JSON file
    af3_json_filename = f"{af3_input_dir}/{name}.json"
    with open(af3_json_filename, 'w') as file:
        json.dump(data, file, indent=2)

    print(f"AF3 input JSON written to: {af3_json_filename}")
