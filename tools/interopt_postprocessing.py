"""Post-processing of an InterOpt run.

    python interopt_postprocessing.py <working_dir> [--ref_pose PDB] [--binder_chain ID] [--force]

Collects the metrics of every trajectory of every round into <working_dir>/metrics.csv, adding
round / traj / tree / accepted / n_mutations. `ref_pose` and `binder_chain` default to the values
in <working_dir>/config.bundle; n_mutations counts the differences of each design's binder sequence
to the binder chain of the reference pose. All pLDDT columns are rescaled from 0-100 to 0-1.

`filter_designs(df, cutoffs)` filters the resulting table with {column: cutoff} thresholds
(e.g. loaded from a YAML) - for use from a notebook or script.
"""
import argparse
import glob
import os
import shlex

import numpy as np
import pandas as pd
import yaml
from prody import parsePDB


def filter_designs(df, cutoffs):
    """
    Keep the designs that pass every threshold in `cutoffs` ({column: cutoff}); a cutoff of None
    skips that column. Direction: 'rmsd' columns must be < cutoff, 'ipae' / '*pae*' columns
    <= cutoff, every other metric >= cutoff.
    """
    filters = []
    for column, cutoff in cutoffs.items():
        if cutoff is None:
            continue
        if column not in df.columns:
            raise KeyError(f"Cannot filter on '{column}': not a column of the table")
        if 'rmsd' in column:
            filters.append(df[column] < cutoff)
        elif 'pae' in column:
            filters.append(df[column] <= cutoff)
        else:
            filters.append(df[column] >= cutoff)

    # If no filters specified, return df unchanged
    if not filters:
        return df

    return df[np.logical_and.reduce(filters)]


def read_bundle(path):
    """key -> value of the shell-style KEY=VALUE lines of <path>/config.bundle."""
    bundle = {}
    bundle_file = os.path.join(path, "config.bundle")
    if os.path.exists(bundle_file):
        for line in open(bundle_file):
            line = line.strip()
            if line and not line.startswith("#") and "=" in line:
                key, value = line.split("=", 1)
                parts = shlex.split(value)
                bundle[key] = parts[0] if parts else ""
    return bundle


def main(path, ref_seq, force=False):

    metrics_list=[]
    for round in glob.glob(os.path.join(path, 'round_*')):

        if round=='round_reports':
            continue

        roundname=os.path.basename(round.rstrip('/'))
        print(f"\nRound: {roundname}")

        for traj in glob.glob(os.path.join(round, 't*')):

            trajname=os.path.basename(traj.rstrip('/'))
            print(f"Traj {trajname}")

            traj_table_pro=os.path.join(traj, "af3/af3_metrics_all_pro.csv")
            if not os.path.exists(os.path.join(traj, 'mpnn')) or not os.path.exists(os.path.join(traj, 'af3')):
                print(f"- Empty; skipping")
                continue
            if os.path.exists(traj_table_pro) and not force:
                print(f"- Already completed; skipping")
                traj_df = pd.read_csv(traj_table_pro)
                metrics_list.append(traj_df)
                continue

            mpnn_yaml = os.path.join(traj, 'mpnn/sequences_nr.yaml')
            if os.path.exists(mpnn_yaml):
                with open(mpnn_yaml) as f:
                    mpnn_data = yaml.safe_load(f)
                    tree = mpnn_data["tree"]
            else:
                tree = np.nan

            # AF3 metrics all
            traj_table = os.path.join(traj, "af3/af3_metrics_all.csv")
            if not os.path.exists(traj_table):
                print(f"- Empty; skipping")
                continue
            traj_df = pd.read_csv(traj_table)
            traj_df["round"]=roundname
            traj_df["traj"]=trajname
            traj_df["tree"]=tree

            # AF3 metrics top10 (get "Accepted" bool)
            traj_df["accepted"]=False
            traj_table_topk = os.path.join(traj, "af3/af3_metrics_top10.csv")
            traj_df_topk = pd.read_csv(traj_table_topk)
            if not traj_df_topk.empty:
                traj_df_topk["accepted"]=traj_df_topk["accepted"].astype(bool)
                traj_df_topk_acc=traj_df_topk[traj_df_topk["accepted"]==True]
                traj_df.loc[traj_df['id'].isin(traj_df_topk_acc['id']), 'accepted'] = True

            # Process some metrics
            for m in traj_df.columns:
                if 'plddt' in m:
                    traj_df[m]=traj_df[m]*0.01
            traj_df["n_mutations"] = traj_df["sequence"].apply(
                lambda s: sum(a != b for a, b in zip(s, ref_seq))
            )

            # Store it back
            traj_df.to_csv(traj_table_pro, index=False)

            # Collect it
            metrics_list.append(traj_df)

    print("\nStoring master metrics.csv table...")
    metrics=pd.concat(metrics_list)
    metrics.to_csv(os.path.join(path, "metrics.csv"), index=False)
    print("Done!")


if __name__ == "__main__":

    ap = argparse.ArgumentParser(description="Collect the metrics of an InterOpt run into metrics.csv.")
    ap.add_argument("path", help="Working directory of the run.")
    ap.add_argument("--ref_pose", default=None, help="Reference pose (default: ref_pose of config.bundle).")
    ap.add_argument("--binder_chain", default=None, help="Binder chain ID (default: binder_chain of config.bundle).")
    ap.add_argument("--force", action="store_true", help="Recompute trajectories that already have a processed table.")
    args = ap.parse_args()

    bundle = read_bundle(args.path)
    ref_pose = args.ref_pose or bundle.get("ref_pose")
    binder_chain = args.binder_chain or bundle.get("binder_chain")
    if not ref_pose or not binder_chain:
        raise SystemExit("ref_pose and binder_chain are required (give them as arguments or set them in config.bundle).")
    if not os.path.isabs(ref_pose):
        ref_pose = os.path.join(args.path, ref_pose)

    ref_seq = parsePDB(ref_pose).select(f"protein and chain {binder_chain}").ca.getSequence()

    main(args.path, ref_seq, force=args.force)
