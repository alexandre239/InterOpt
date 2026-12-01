#!/usr/bin/env python3
import os, re, sys, glob, argparse
from pathlib import Path
import pandas as pd
import numpy as np
import csv
import subprocess

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "lib"))   # InterOpt shared modules
from count_designs import count_designs
from design_schedule import next_mpnn_temperature, next_max_mutations

def find_metrics_files(base_af3_dir, iteration, verbose=False):
    pattern = os.path.join(
        base_af3_dir, f"af3_output_i{iteration:03}_a*", "mpnn_seq*/", "seed-*/", "metrics.csv"
    )
    files = glob.glob(pattern, recursive=True)
    return files


def coerce_bool_series(s):
    # Accept bools or "True"/"False"/"true"/"false"/1/0
    return s.astype(str).str.lower().map({"true": True, "false": False, "1": True, "0": False})


def compute_acceptance_prob(Δscore, temperature, distribution):
    if distribution == 'Boltzmann':
        return min(1, np.exp(Δscore / temperature))
    
def run_mh_mcmc(score, prev_score, temperature, distribution='Boltzmann'):

    # Compute Δscore
    print(f"Current score: {score}")
    print(f"Previous score: {prev_score}")
    Δscore = float(score) - float(prev_score)
    print(f"Δscore: {Δscore}")

    # Compute acceptance prob using Boltzmann distribution
    acceptance_prob = compute_acceptance_prob(Δscore, temperature, distribution=distribution)
    print(f"Acceptance probability ({distribution}): {acceptance_prob}")

    # Accept
    if np.random.default_rng().random() < acceptance_prob:  # type: ignore
        print("Accepted sequence")
        return True
    else:  # Reject
        print("Rejected sequence")
        return False
    
def _apply_boltzmann_decay(bt, btd, min_bt=0.001):
    next_bt = float(bt) * float(btd)
    return next_bt if next_bt >= min_bt else min_bt
    
import os, shlex, tempfile, time, random

def write_pipeline_bundle(
    path, unique_id, next_iteration, pdb, max_iterations, max_designs, num_arrays,
    mpnn_t, next_boltzmann_t, boltzmann_decay, scoring_function, mpnn_samples, msa, template, target_template, ref_pose, prefiltering_yaml, fixed_residues, msa_dir, af3_extra, align_on, full_output,
    binder_chain, target_chains,
    mpnn_decay=1.0, design_strategy='all', max_mutations='', min_mutations=1, mutation_decay=1.0,
    t=0, force=0,
    verbose="verbose",
    interopt_path="/gpfs/projects/ehpc350/alexandre/proteinmpnn_pipeline",
):
    """
    Create a *.bundle file with shell-safe VAR=VALUE lines and atomically
    move it into queue_root/inbox/ for the job manager to consume.
    Returns the final bundle path.
    """

    queue_root=os.path.join(path, 'job_factory')
    round_waitlist = os.path.join(queue_root, f"waitlist/round_{next_iteration:03}")
    os.makedirs(round_waitlist, exist_ok=True)

    # tool/script paths
    count_designs_py = os.path.join(interopt_path, "lib/count_designs.py")
    mpnn_sh         = os.path.join(interopt_path, "pipeline/1_proteinmpnn/proteinmpnn_redesign.sh")
    af3_sh          = os.path.join(interopt_path, "pipeline/2_folding/folding_af3.sh")
    analysis_sh     = os.path.join(interopt_path, "pipeline/3_analysis/model_analysis.sh")
    topk_mcmc_sh    = os.path.join(interopt_path, "pipeline/4_selection/topk_mcmc.sh")

    def w(k, v):
        return f"{k}={shlex.quote(str(v))}\n"

    # Write to a hidden temp file in inbox/, then atomic rename
    tmp = tempfile.NamedTemporaryFile(
        dir=round_waitlist, prefix=".bundle.part.", delete=False, mode="w"
    )
    try:
        ts_iso = time.strftime("%Y-%m-%dT%H:%M:%S")
        tmp.write(f"# BUNDLE v1 - created {ts_iso}\n")
        tmp.write(w("BUNDLE_TYPE",    "pipeline_v1"     ))
        # core params
        tmp.write(w("path",           path              ))
        tmp.write(w("iteration",      next_iteration         ))
        tmp.write(w("pdb",            pdb               ))
        tmp.write(w("t",              t                 ))
        tmp.write(w("force",          force             ))
        tmp.write(w("full_output",    full_output       ))
        # variables
        tmp.write(w("binder_chain",   binder_chain      ))
        tmp.write(w("target_chains",  target_chains     ))
        tmp.write(w("max_iterations", max_iterations    ))
        tmp.write(w("max_designs",    max_designs       ))
        tmp.write(w("verbose",        verbose           ))
        tmp.write(w("num_arrays",     num_arrays        ))
        tmp.write(w("mpnn_t",         mpnn_t            ))
        tmp.write(w("boltzmann_t",    next_boltzmann_t       ))
        tmp.write(w("mpnn_decay",     mpnn_decay        ))
        tmp.write(w("design_strategy", design_strategy  ))
        tmp.write(w("max_mutations",  max_mutations     ))
        tmp.write(w("min_mutations",  min_mutations     ))
        tmp.write(w("mutation_decay", mutation_decay    ))
        tmp.write(w("boltzmann_decay",    boltzmann_decay       ))
        tmp.write(w("scoring_function", scoring_function))
        tmp.write(w("mpnn_samples",   mpnn_samples      ))
        tmp.write(w("template",       template          ))
        tmp.write(w("target_template", target_template  ))
        tmp.write(w("ref_pose",       ref_pose          ))
        tmp.write(w("prefiltering_yaml", prefiltering_yaml))
        tmp.write(w("fixed_residues", fixed_residues))
        tmp.write(w("msa_dir", msa_dir))
        tmp.write(w("af3_extra", af3_extra))
        tmp.write(w("align_on", align_on))
        # msa
        tmp.write(w("msa",            msa               ))
        # tools
        tmp.write(w("interopt_path",    interopt_path       ))
        tmp.write(w("count_designs_py", count_designs_py))
        tmp.write(w("mpnn_sh",        mpnn_sh           ))
        tmp.write(w("af3_sh",         af3_sh            ))
        tmp.write(w("analysis_sh",    analysis_sh       ))
        tmp.write(w("topk_mcmc_sh",   topk_mcmc_sh      ))
        tmp.flush(); os.fsync(tmp.fileno())
    finally:
        tmp.close()

    # bundle_name = f"bundle_{time.strftime('%Y%m%d_%H%M%S')}_{os.getpid()}_{random.randint(0,99999)}.bundle"
    bundle_name = f"{unique_id}.bundle"
    final_path = os.path.join(round_waitlist, bundle_name)
    os.rename(tmp.name, final_path)
    return final_path


def main():

    parser = argparse.ArgumentParser(
        description="Concatenate AF3 metrics, filter prefilter_pass, and rank top candidates."
    )
    parser.add_argument("path", type=str, help="Working base path.")
    parser.add_argument("--iteration", "-i", type=int, required=True, help="Iteration number.")
    parser.add_argument("-t", "--trajectory", type=int, required=True, help="Trajectory index.")
    parser.add_argument("--interopt_path", type=str, default='output', help="Path to the InterOpt directory.")
    parser.add_argument("--parent_pdb_path", type=str, required=False, help="Path to the parent pose.")
    parser.add_argument("--topk", type=int, default=10, help="How many top candidates to keep (default: 10).")
    parser.add_argument("--boltzmann_t", type=float, help="Temperature factor for MCMC evaluation.")
    parser.add_argument("--boltzmann_decay", type=float, help="Decay factor for progressive decrease of Boltzmann T.")
    parser.add_argument("--scoring_function", type=str, help="Name of scoring function to evaluate through MCMC.")
    parser.add_argument("--max_iterations", type=int, required=True, help="Max. iteration number.")
    parser.add_argument("--max_designs", type=int, required=True, help="Max. number of designs.")
    parser.add_argument("--num_arrays", type=int, required=True, help="Number of arrays.")
    parser.add_argument("--mpnn_samples", type=int, help="Number of ProteinMPNN sequences to generate.")
    parser.add_argument("--mpnn_t", type=float, help="Temperature factor for ProteinMPNN gen.")
    parser.add_argument("--mpnn_decay", type=float, default=1.0, help="Per-round factor applied to the ProteinMPNN temperature (1 = no decay).")
    parser.add_argument("--design_strategy", type=str, default="all", choices=["all", "max_mutations"], help="ProteinMPNN design strategy.")
    parser.add_argument("--max_mutations", type=int, default=None, help="Mutation cap per batch (design_strategy max_mutations).")
    parser.add_argument("--min_mutations", type=int, default=1, help="Floor for the mutation cap and the per-batch mutation number.")
    parser.add_argument("--mutation_decay", type=float, default=1.0, help="Per-round factor applied to the mutation cap (1 = no decay).")
    parser.add_argument("--msa", action="store_true", help="Run with MSA (recycled from start pose's).")
    parser.add_argument("--template", type=str, default="", help="YAML with the binder structural template(s).")
    parser.add_argument("--target_template", type=str, default="", help="Comma-separated target-chain template CIF(s).")
    parser.add_argument("--ref_pose", type=str, default="", help="Reference pose for L-RMSD.")
    parser.add_argument("--msa_dir", type=str, default="start_pose/msa", help="MSA folder, relative to the working dir.")
    parser.add_argument("--af3_extra", type=str, default="", help="Optional YAML with extra AF3 sequence entries.")
    parser.add_argument("--align_on", type=str, default="target", choices=["target", "binder"], help="Superposition used for L-RMSD.")
    parser.add_argument("--fixed_residues", type=str, default="", help="Binder residues never mutated, e.g. \"G:25,G:90-179\".")
    parser.add_argument("--prefiltering_yaml", type=str, default="", help="YAML with prefiltering cutoffs.")
    parser.add_argument("--full_output", action="store_true", help="Conserve full output.")
    parser.add_argument("--force", action="store_true", help="Force metric calculation (regardless of preexisting csv file).")
    parser.add_argument("-v", "--verbose", action="store_true", help="Verbose output.")

    args = parser.parse_args()

    # --- trajectory metadata --- (reading bundle)
    traj_dir = os.path.join(args.path, f"round_{args.iteration:03}/t{args.trajectory}")
    try:
        bundle   = glob.glob(os.path.join(traj_dir, '*.bundle'))[0]
        with open(bundle) as b:
            for l in b:
                l = l.strip()
                if l.startswith('binder_chain'):
                    binder_chain = l.split('=')[-1]
                if l.startswith('target_chains'):
                    target_chains = l.split('=')[-1].replace('\\,', ',')
                # if l.startswith('conf'):
                #     conf = l.split('=')[-1]
                # if l.startswith('msa'):
                #     msa = l.split('=')[-1]
                # if l.startswith('mpnn_t'):
                #     mpnn_t = l.split('=')[-1]
                # if l.startswith('boltzmann_t'):
                #     boltzmann_t = l.split('=')[-1]
    except FileNotFoundError as e:
        print(f"[WARN] {e}")
        msa = mpnn_t = boltzmann_t = None

    print("--------------------------")
    print("\nRunning Boltzmann selection protocol under the following params:")
    print("--------------------------")
    print(f"  · TopK designs: {args.topk}")
    print(f"  · Boltzmann T: {args.boltzmann_t}")
    print(f"  · Boltzmann decay: {args.boltzmann_decay}")

    accepted_designs_path = os.path.join(args.path, f"round_{args.iteration:03}/t{args.trajectory}/accepted_designs_pdb_paths.txt")
    if os.path.exists(accepted_designs_path) and not args.force:
        pass
    else:
        parent_dir = os.path.dirname(args.parent_pdb_path)
        parent_name = os.path.splitext(os.path.basename(args.parent_pdb_path))[0].removesuffix('_seed-1_sample-0_model').removesuffix('_model_0').removesuffix('_model')
        # score
        with open(os.path.join(parent_dir, "metrics.csv")) as f:
            reader = csv.DictReader(f)
            parent_score = None
            for row in reader:
                print(parent_name)
                if row["id"] == parent_name:
                    parent_score = float(row[args.scoring_function])
                    break

        base_round_dir = os.path.join(args.path, f"round_{args.iteration:03}", f"t{args.trajectory}")
        base_af3_dir   = os.path.join(base_round_dir, "af3")

        csv_files = find_metrics_files(base_af3_dir, args.iteration, args.verbose)
        if not csv_files:
            print("No metrics.csv files found. Nothing to do.")
            sys.exit(1)

        df_list = []
        for f in csv_files:
            try:
                df = pd.read_csv(f)
                df_list.append(df)
            except Exception as e:
                print(f"WARNING: failed reading {f}: {e}", file=sys.stderr)

        if len(df_list) == 0:
            print("No readable metrics found after scanning files.", file=sys.stderr)
            sys.exit(1)

        all_df = pd.concat(df_list, ignore_index=True)
        # print(len(all_df))

        # Ensure expected columns exist
        for col in ["prefilter_pass", "id", "seed", "sample"]:
            if col not in all_df.columns:
                all_df[col] = None

        # Coerce types
        try:
            all_df["prefilter_pass"] = coerce_bool_series(all_df["prefilter_pass"])
        except Exception:
            pass

        # score may be string — coerce to float, invalid becomes NaN
        all_df[args.scoring_function] = pd.to_numeric(all_df[args.scoring_function], errors="coerce")

        # Output 1: concatenated
        out_all = os.path.join(base_af3_dir, "af3_metrics_all.csv")
        if os.path.exists(out_all):
            os.remove(out_all)
        all_df.to_csv(out_all, index=False, mode='w')

        # --- 4. Prefiltering ---
        filt_df = all_df[all_df["prefilter_pass"] == True].copy()
        out_pref = os.path.join(base_af3_dir, "af3_prefilter_pass.csv")
        if os.path.exists(out_pref):
            os.remove(out_pref)
        filt_df.to_csv(out_pref, index=False, mode='w')

        # --- 5. TopK selection ---
        topk_df = filt_df.sort_values(args.scoring_function, ascending=False).head(args.topk).copy()
        print(f"\nAll metrics  -> {out_all}")
        print(f"Prefiltered  -> {out_pref}")

        # --- 6. Calculate MCMC ---
        accepted_pdb_paths = set()

        for idx, row in topk_df.iterrows():
            print()
            print(row['id'])
            score = float(row[args.scoring_function]) if pd.notna(row[args.scoring_function]) else float("-inf")
            pdb_path = row["model_pdb_path"]
            mc_pass = run_mh_mcmc(score, parent_score, args.boltzmann_t, distribution="Boltzmann")
            if mc_pass:
                topk_df.at[idx, "accepted"] = True
                accepted_pdb_paths.add(pdb_path)
            else:
                topk_df.at[idx, "accepted"] = False

        out_top = os.path.join(base_af3_dir, f"af3_metrics_top{args.topk}.csv")
        print(f"Top {args.topk}     -> {out_top}")
        if os.path.exists(out_top):
            os.remove(out_top)
        topk_df.to_csv(out_top, index=False, mode='w')

        # # 7. Store accepted list
        # · If there is nothing in the topk df, nothing will be added into this set. So, we append the parent pdb path if it's empty at this point
        if len(accepted_pdb_paths)==0:
            if (args.trajectory) < 2:
                accepted_pdb_paths.add(args.parent_pdb_path)
        
        if len(accepted_pdb_paths) > 0:
            with open(accepted_designs_path, "w") as o:
                for p in accepted_pdb_paths:
                    o.write(f"{p}\n")
        else:
            open(accepted_designs_path, "w").close()

    # --- Update parameters for next round ---
    next_iteration   = int(args.iteration)+1
    next_boltzmann_t = _apply_boltzmann_decay(args.boltzmann_t, args.boltzmann_decay)
    next_mpnn_t      = next_mpnn_temperature(args.mpnn_t, args.mpnn_decay)
    next_max_mut     = (next_max_mutations(args.max_mutations, args.mutation_decay, args.min_mutations)
                        if args.design_strategy == 'max_mutations' and args.max_mutations is not None
                        else (args.max_mutations if args.max_mutations is not None else ''))

    if os.path.exists(accepted_designs_path):
        with open(accepted_designs_path, 'r') as f:
            for l in f:
                pdb = l.strip()

                # get unique id data
                if '/start_pose/' not in pdb:
                    pdb_r    = pdb.split('/')[1]
                    pdb_t    = pdb.split('/')[2]
                    mpnn_seq = pdb.split('/')[5]
                    unique_id = f"{pdb_r}_{pdb_t}_{mpnn_seq}"
                else:   # the starting pose itself: name it like the enqueuer does
                    unique_id = os.path.splitext(os.path.basename(pdb))[0]
                
                # enqueue next iteration bundle
                print("Queuing next iteration via bundle...")
                bundle_path = write_pipeline_bundle(

                    # Metadata
                    path=args.path,
                    unique_id=unique_id,
                    pdb=pdb,
                    binder_chain=binder_chain,
                    target_chains=target_chains,

                    # Variable params
                    next_iteration   = next_iteration,
                    next_boltzmann_t = next_boltzmann_t,
                    mpnn_t           = next_mpnn_t,
                    mpnn_decay       = args.mpnn_decay,
                    design_strategy  = args.design_strategy,
                    max_mutations    = next_max_mut,
                    min_mutations    = args.min_mutations,
                    mutation_decay   = args.mutation_decay,
                    scoring_function = args.scoring_function,
                    
                    # Constant params
                    max_iterations=args.max_iterations,
                    max_designs=args.max_designs,
                    num_arrays=args.num_arrays,
                    boltzmann_decay=args.boltzmann_decay,
                    mpnn_samples=args.mpnn_samples,
                    msa=args.msa,
                    template=args.template,
                    target_template=args.target_template,
                    ref_pose=args.ref_pose,
                    prefiltering_yaml=args.prefiltering_yaml,
                    fixed_residues=args.fixed_residues,
                    msa_dir=args.msa_dir,
                    af3_extra=args.af3_extra,
                    align_on=args.align_on,
                    full_output=args.full_output,
                    t=0,                
                    force=0,             
                )
                print(f"Enqueued redesign iteration {next_iteration} for PDB {pdb}: {bundle_path}")
    else:
        print(f"Could not find accepted designs file: {accepted_designs_path}")
        print("Exiting pipeline...")
        sys.exit(1)


if __name__ == "__main__":
    main()
