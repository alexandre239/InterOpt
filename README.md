# InterOpt

**v0.2.0** — an iterative protein–protein interface optimisation pipeline.

InterOpt redesigns a **binder** against one or more fixed **target** chains over successive
generations. Each round proposes sequences with ProteinMPNN, folds the complexes with
AlphaFold3, scores the predicted interface, and keeps parents for the next round by
Metropolis–Hastings acceptance on a score. The loop is driven by SLURM job dependencies, so a
campaign is launched once and runs unattended. Nothing in the code is specific to a protein
system: everything system-specific lives in the run's working directory and `config.bundle`.

## Quick start

```sh
mkdir my_run && cd my_run                 # the working directory
# ... put the input data in it (next section) ...
/path/to/InterOpt/interopt.sh . 0 20 start_pose/complex.pdb     # <workdir> <iteration> <max_iterations> <start_pose>
```

Run it **from inside the working directory** and pass `.`; SLURM job logs go to `./logs/`.
Iteration `0` needs the starting complex; later rounds are submitted automatically. To
continue an existing run, call it again with the round to resume: `interopt.sh . <iteration> <max_iterations>`.

## The working directory

InterOpt reads all of its inputs from one directory and writes all of its outputs there.
`config.bundle`, `start_pose/`, `mpnn_pool/`, `logs/`, `job_factory/` and `round_*` are fixed names.
Everything else is wherever `config.bundle` points (paths relative to this directory, or absolute);
`structures/` and `data/` below are only the suggested names.

```
my_run/
├── config.bundle          REQUIRED  run settings (reference below)
├── start_pose/
│   ├── complex.pdb        REQUIRED  starting complex (path given on the command line)
│   └── msa/               if msa="True": per-chain alignments (see below)
├── structures/            (suggested) structure files config.bundle points to: reference pose, templates
├── data/                  (suggested) other files it points to: template / prefilter YAML, ...
├── mpnn_pool/             created automatically: mpnn_seq_pool.db, remembers every sequence
│                          already generated so none is folded twice (link it to share a pool)
└── (created by the run)   logs/  job_factory/  round_000/ round_001/ ...
```

What the inputs must contain:

- **Starting complex** — the binder (`binder_chain`) and the target chain(s) (`target_chains`) in
  one PDB. The target sequences are read from it, so it defines exactly what is predicted.
- **Reference pose** (`ref_pose`) — a complex with the same chain IDs, used for L-RMSD.
- **Alignments** (only with `msa="True"`) — in `start_pose/msa/` (or `msa_dir`), exactly one
  `*_<chain>_paired.a3m` and one `*_<chain>_unpaired.a3m` for the binder and for every target
  chain, e.g. `x_A_paired.a3m`, `x_A_unpaired.a3m`, `x_G_paired.a3m`, ... The binder's query
  sequence is replaced by each design.
- **Templates** (optional) — `template`: a YAML of AlphaFold3 template entries for the binder
  (`mmcifPath`, `queryIndices`, `templateIndices`; one mapping or a list); `target_template`:
  one CIF per target chain, comma-separated in `target_chains` order.

## `config.bundle`

Shell-style `KEY="value"` lines; a commented template is in [`examples/config.bundle`](examples/config.bundle).

| Key | Required | Meaning |
|---|---|---|
| `binder_chain` | yes | chain ID to redesign |
| `target_chains` | yes | chain ID(s) kept fixed, comma-separated (`"A"` or `"A,D"` ...) |
| `ref_pose` | yes | reference complex for L-RMSD |
| `max_designs` | yes | stop after this many designs |
| `mpnn_samples` | yes | ProteinMPNN sequences per parent (divisible by 10) |
| `mpnn_t` | yes | ProteinMPNN sampling temperature |
| `boltzmann_t`, `boltzmann_decay` | yes | Metropolis–Hastings temperature and its per-round factor |
| `scoring_function` | yes | metric column to maximise (default choice: `ipsae_min_avg`) |
| `msa` | yes | `"True"` to use alignments, otherwise `"False"` (single-sequence) |
| `fixed_residues` | no | binder residues that are never mutated, e.g. `"G:25,G:90-179"` (PDB numbering of the starting complex) |
| `template`, `target_template` | no | structural templates (above) |
| `prefiltering_yaml` | no | `{metric: cutoff}` YAML; a design must pass every cutoff to be selected. Metrics containing `rmsd` must be ≤ cutoff, the others ≥. pLDDT is on a **0–100** scale (e.g. `plddt_binder: 70`); a warning is printed if a pLDDT cutoff is ≤ 1 |
| `align_on` | no | `target` (default): superpose on the target chain(s), L-RMSD of the binder; `binder`: superpose on the binder, L-RMSD of each target chain (reported as their mean) |
| `msa_dir` | no | alignment folder (default `start_pose/msa`) |
| `af3_extra` | no | YAML list of extra AlphaFold3 sequence entries (e.g. a ligand or ion) |
| `design_strategy` | no | `all` (default): redesign every designable interface residue each round. `max_mutations`: see below |
| `max_mutations`, `min_mutations` | with `max_mutations` | cap on residues changed per batch in round 0 (required), and the lowest allowed (default 1) |
| `mutation_decay`, `mpnn_decay` | no | per-round factors on the mutation cap and on `mpnn_t` (default 1.0 = constant) |

### Design strategies

- **`all`** (default) redesigns all designable interface residues of the parent in every round.
- **`max_mutations`** splits the ProteinMPNN samples into 20 batches. Each batch may change at most *N* residues, picked at random from the designable interface residues (never a fixed residue). *N* is drawn between `min_mutations` and the cap with probability proportional to *N*<sup>α</sup>, where α moves linearly from +1 in round 0 (many mutations favoured) to −1 in the last round, `max_iterations` (few mutations favoured). `mutation_decay` additionally shrinks the cap each round, and `mpnn_decay` lowers the sampling temperature (it stops at 0.1; a value already below 0.1 is only held, never raised).

With the default keys, v0.2.0 behaves like v0.1.0.

If none of a parent's children is accepted, the parent stays in the chain and is tried again in the next round (for the first two trajectories, t0 and t1). The round selector ranks it with its own metrics.

## How it works

Four SLURM stages per round, driven by a persistent job manager and a file-based queue
(`inbox/` → `processing/` → `processed/` / `skipped/`); a round finishes before its best
designs (`max_parents=50`) become the next round's parents.

1. **ProteinMPNN** (`pipeline/1_proteinmpnn/`) — redesigns the interface residues of the binder (all except `fixed_residues`) and drops sequences already in the pool.
2. **Folding** (`pipeline/2_folding/`) — AlphaFold3 on every new sequence.
3. **Analysis** (`pipeline/3_analysis/`) — computes the metrics and applies the prefilter.
4. **Selection** (`pipeline/4_selection/`) — top-k designs, accepted or rejected by Metropolis–Hastings on `scoring_function`.

## Outputs and metrics

`round_NNN/t<N>/` holds each trajectory's sequences, AlphaFold3 inputs/outputs and metrics.
`tools/interopt_postprocessing.py <workdir>` collects them into `metrics.csv`; its
`filter_designs(df, {column: cutoff})` filters that table.

Per design, with `binder` the redesigned chain and `target<ID>` each target chain by its chain ID:

| Column | |
|---|---|
| `plddt_binder`, `iplddt_binder`, `iplddt_target<ID>` | pLDDT, and interface pLDDT |
| `ptm_binder`, `iptm_binder`, `iptm_binder_target<ID>` | pTM, ipTM |
| `ipae`, `ipae_binder_target<ID>` | interface PAE |
| `ipsae_min_<target><binder>`, `ipsae_max_...` | ipSAE per binder–target pair (min / max over both directions; e.g. `ipsae_min_AG`) |
| `ipsae_min_avg` | mean of the `ipsae_min` values over the target chains (default score) |
| `lrmsd`, `lrmsd_target<ID>` | L-RMSD to `ref_pose` |
| `int_nres_binder`, `int_nres_target<ID>` | interface residue counts |

ipSAE is computed by `tools/ipsae.py` (Dunbrack lab, MIT — see [LICENSE](LICENSE)).

## Repository layout

```
interopt.sh                 start or resume a run
examples/                   commented config.bundle, prefilter / template / extra-sequence YAMLs
pipeline/                   what SLURM runs: manager/, 1_proteinmpnn/, 2_folding/, 3_analysis/, 4_selection/
lib/                        shared Python modules (incl. design_schedule.py: mutation-number sampling, annealing)
tools/                      interopt_postprocessing.py, ipsae.py, mpnn_pool/ (pool maintenance)
```

## Requirements

- A SLURM cluster with GPUs, and AlphaFold3 (run through Singularity in `pipeline/2_folding/folding_af3.sh`)
- A conda environment built from [environment.yml](environment.yml) (NumPy, Pandas, PyYAML, ProDy, BioPython, tqdm, more-itertools, JAX, [ColabDesign](https://github.com/sokrypton/ColabDesign) for ProteinMPNN):

  ```sh
  conda env create -f environment.yml -p /path/to/interopt_env
  export INTEROPT_ENV=/path/to/interopt_env   # activated by the pipeline scripts
  ```

- PyRosetta (interface residues), installed separately under its own licence

## Before first use

The scripts carry site-specific settings that you must edit for your cluster. List them with

```sh
grep -rnE "ehpc|/gpfs/" --include=*.sh --include=*.py .
```

namely the `#SBATCH --account` / `--qos` lines, the absolute `interopt_path` (the location of
this repository), the conda environment (set `INTEROPT_ENV`), and the AlphaFold3 module / container
paths in `pipeline/2_folding/folding_af3.sh` and `af3_child_retry.sh`.

## License

MIT — see [LICENSE](LICENSE), which also records third-party attribution.
