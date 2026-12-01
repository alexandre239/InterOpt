import pandas as pd
import os, sys
import glob
import numpy as np
import shutil

def _get_bundlenames(df, r):

    return [f"{r}_{t}_{mpnn_seq}" for mpnn_seq, t in zip(df['id'], df['traj'])]

def _move_bundles(bundles, inbox, waitlist):
    error_flag=False
    for b in bundles:
        try:
            inpath = glob.glob(os.path.join(waitlist, f"{b}*.bundle"))[0]
            dest = os.path.join(inbox, os.path.basename(inpath))
            if not os.path.exists(dest):
                shutil.move(inpath, dest)
            print(f"[LOG] -  · Moved {inpath} to {inbox}.")
        except IndexError:
            error_flag=True
            print(f"[WARNING] -  · Could not move {b} to {inbox} - bundle not found.")
        # except FileNotFoundError:
        #     error_flag=True
        #     print(f"[WARNING] -  · Could not move {inpath} to {inbox} - file not found.")

    if not error_flag:
        print(f"\n[LOG] - All bundles were successfully moved from {waitlist} to {inbox}!")

def main(round_path, scoring_function, top_n=50, verbose=False):

    print(f"\n[LOG] - RUNNING round_top_score_selector.py on {round_path} using top{top_n}...")

    # --- Defining paths ---
    wpath    = os.path.dirname(round_path)
    r = os.path.basename(round_path.rstrip('/'))
    next_r = f"round_{(int(r.split('_')[-1])+1):03}"

    next_round_inbox     = os.path.join(wpath, f'job_factory/inbox/{next_r}')
    next_round_waitlist  = os.path.join(wpath, f'job_factory/waitlist/{next_r}')
    os.makedirs(next_round_waitlist, exist_ok=True)
    os.makedirs(next_round_inbox, exist_ok=True)
    
    topn_metrics = os.path.join(round_path, f'metrics_top{top_n}.csv')

    all_traj_topk_lst = []
    if not os.path.exists(topn_metrics):
        for i, traj in enumerate(glob.glob(os.path.join(round_path, 't*'))):

            traj_topk_file = os.path.join(traj, "af3/af3_metrics_top10.csv")
            if not os.path.exists(traj_topk_file):
                continue
            
            df = pd.read_csv(traj_topk_file)
            if df.empty:
                continue

            # --- Keeping only accepted designs ---
            accepted_designs_file = os.path.join(traj, 'accepted_designs_pdb_paths.txt')
            if not os.path.exists(accepted_designs_file):
                print(f"FILE NOT FOUND - {accepted_designs_file}. Skipping...")
                continue
            
            acc_designs = []
            with open(accepted_designs_file) as f:
                for l in f:
                    acc_designs.append(l.strip())

            df_acc = df[df['model_pdb_path'].isin(acc_designs)].copy()

            if verbose:
                print(f"TRAJECTORY: {traj}")
                print(f"Top 10 df has {len(df)} TOTAL designs.")
                print(f"Top 10 df has {len(df_acc)} ACCEPTED designs.")

            trajname=os.path.basename(traj.rstrip('/'))
            if not df_acc.empty:
                df_acc.loc[:,'traj']=trajname
                all_traj_topk_lst.append(df_acc)
        all_traj_topk = pd.concat(all_traj_topk_lst, axis=0)
        topn_df = all_traj_topk.sort_values(by=scoring_function, ascending=False).head(int(top_n))
        topn_df.to_csv(topn_metrics, index=False)
    else:
        topn_df = pd.read_csv(topn_metrics)
        
    topn_bundles = _get_bundlenames(topn_df, r)
    
    # --- Move bundles from waitlist to inbox ---
    _move_bundles(topn_bundles, next_round_inbox, next_round_waitlist)

if __name__ == "__main__":

    round_path = sys.argv[1]
    scoring_function = sys.argv[2]
    top_n      = int(sys.argv[3])

    main(round_path, scoring_function, top_n)