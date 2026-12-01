import os
import subprocess
import csv
from collections import defaultdict
from math import fsum
import glob

def calc_ipsae(ipsae_script_path, pae_file_path, model_path, pae_cutoff, dist_cutoff, binder_chain, target_chains):
    
    model_dir = os.path.dirname(model_path)
    model_name = os.path.splitext(os.path.basename(model_path))[0]
    ipsae_datafile = os.path.join(model_dir, f"{model_name}_10_10.txt")

    needs_build = True
    try:
        if os.path.getsize(ipsae_datafile) > 0:
            needs_build = False
    except OSError:  # file not found or inaccessible
        pass

    if needs_build:
        try:
            subprocess.run(
                ["python", 
                ipsae_script_path, 
                pae_file_path, 
                model_path, 
                str(pae_cutoff), 
                str(dist_cutoff),
                binder_chain,
                ','.join(target_chains)],

                check=True
            )
            print("ipSAE calculation completed.")
        except subprocess.CalledProcessError as e:
            print(f"ipSAE calculation failed: {e}")
    else:
        print("ipSAE output file was found. Skipping calculation.")

def read_ipsae(metadata, model_path):

    model_dir = os.path.dirname(model_path)
    model_name = os.path.splitext(os.path.basename(model_path))[0]
    ipsae_datafile = glob.glob(os.path.join(model_dir, f"{model_name}*_10_10.txt"))[0]
    ipsae_datafile_pro = os.path.join(model_dir, f"{model_name}_10_10_pro.txt")

    metadata_title, metadata_values = metadata

    with open(ipsae_datafile_pro, 'w') as o:
        with open(ipsae_datafile, 'r') as f:
            for l in f:
                if len(l) > 1:
                    l = '\t'.join(l.split())
                    if l.startswith('Chn1'):
                        o.write(metadata_title + '\t' + l + '\n')
                    else:
                        o.write(metadata_values + '\t' + l + '\n')

    return ipsae_datafile_pro

def process_ipsae(ipsae_tsv, binder_chain, target_chains):
    """
    Lowest / highest ipSAE (over both directions) of every binder<->target chain pair, read
    from the ipsae.py table. Columns are named by chain IDs, target first:
        ipsae_min_<target><binder>, ipsae_max_<target><binder>,
        ipsae_min_<target><binder>_chn1_chn2 (direction of the lowest value, e.g. "G->A").
    Target<->target pairs are ignored. Returns None if no usable pair was found.
    """
    pair_of = {"<->".join(sorted((t, binder_chain))): t for t in target_chains}
    min_by_pair = {}
    max_by_pair = {}

    with open(ipsae_tsv, newline='') as f:
        reader = csv.DictReader(f, delimiter='\t')
        for row in reader:
            pair = "<->".join(sorted((row['Chn1'], row['Chn2'])))
            if pair not in pair_of:
                continue

            row_ip = float(row['ipSAE'])
            row['ipSAE'] = row_ip

            cur_min = min_by_pair.get(pair)
            if (cur_min is None) or (row_ip < cur_min['ipSAE']):
                min_by_pair[pair] = row
            cur_max = max_by_pair.get(pair)
            if (cur_max is None) or (row_ip > cur_max['ipSAE']):
                max_by_pair[pair] = row

    if not max_by_pair:  # nothing usable
        return None

    rec = {}
    for pair, t in pair_of.items():
        tag = f"{t}{binder_chain}"
        rec[f"ipsae_min_{tag}"] = min_by_pair.get(pair, {}).get('ipSAE')
        rec[f"ipsae_max_{tag}"] = max_by_pair.get(pair, {}).get('ipSAE')
    for pair, t in pair_of.items():
        rec[f"ipsae_min_{t}{binder_chain}_chn1_chn2"] = (
            f"{min_by_pair[pair]['Chn1']}->{min_by_pair[pair]['Chn2']}" if pair in min_by_pair else None)

    return rec
