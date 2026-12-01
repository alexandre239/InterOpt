#!/usr/bin/env python3
import sys, os
from pathlib import Path
import pandas as pd


def main(wpath: str) -> None:
    from glob import glob
    import os

    wpath = Path(wpath)

    # Loop over round_* directories just like: for r in "${wpath}"/round_[0-9]*;
    for r in sorted(wpath.glob("round_[0-9]*")):
        if not r.is_dir():
            continue

        rname = r.name
        rnum = int(rname.split('_')[-1])

        print(f"\nCurrent round: {rname}")

        # --- 1) Checking if all trajectories have been completed ---
        # Skip if already completed
        round_completed_flag = r / "ROUND_COMPLETED"
        if round_completed_flag.is_file():
            continue

        # --- 2) Special handling for round_000 ---
        if rnum == 0:
            accepted_file_t0 = r / 't0/accepted_designs_pdb_paths.txt'
            if accepted_file_t0.is_file():
                round0_completed_flag = r / 'ROUND_COMPLETED'
                round0_completed_flag.touch()
                print(f"{rname} COMPLETED!")
            continue

        # --- 3) Handling all next rounds ---
        # Get grandparents' top50 file
        parent_rnum  = rnum - 1
        parent_rname = f"round_{parent_rnum:03}"
        parent_r = r.parent / parent_rname

        parent_top50f = parent_r / 'metrics_top50.csv'
        if not parent_top50f.is_file():
            continue
        parent_top50  = pd.read_csv(parent_top50f)
        
        all_parent_pdb_paths = parent_top50['model_pdb_path'].tolist()

        # Iterate through all round trajs and check for completed trajs
        all_trajs_done = True
        parent_pdb_paths = []
        t_folders = [p for p in r.iterdir() if p.is_dir() and p.name.startswith("t")]
        if not t_folders:
            all_trajs_done = False
        else:
            for t in t_folders:

                accepted_file = t / "accepted_designs_pdb_paths.txt"
                if not accepted_file.is_file():
                    all_trajs_done = False
                    print(f"At least one trajectory ({t}) is not completed - declaring round as incomplete.")
                    return

                parent_pathf   = t / "parent_pdb.txt"
                with open(parent_pathf) as f:
                    parent_path = f.readline().strip()
                    parent_pdb_paths.append(parent_path)

        # Print results to user
        print(f"Parent PDBs (from {parent_rname}) of completed trajs (total={len(parent_pdb_paths)}):")
        for p in parent_pdb_paths:
            print(p)
        print(f"Top50 parent PDBs in {parent_top50f}: {len(all_parent_pdb_paths)}")
                
        # --- Final check ---
        # only complete round if all trajs contemplated in parent round's top50 are done
        if all_trajs_done and all(pdb_path in parent_pdb_paths for pdb_path in all_parent_pdb_paths):
            round_completed_flag.touch()
            print(f"{rname} COMPLETED!")

if __name__ == "__main__":
    wpath=sys.argv[1]
    main(wpath)
