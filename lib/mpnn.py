import os
import sqlite3

from colabdesign.mpnn import mk_mpnn_model


def run_proteinmpnn_cf(pdbfile, binder_chain, to_design_positions, samples, temperature):

    # initialise MPNN model
    mpnn_model = mk_mpnn_model(backbone_noise=0.0,          # default
                               model_name="v_48_020",       # default
                               weights="original")          # default (NOT soluble)

    # prepare inputs for MPNN
    mpnn_model.prep_inputs(pdb_filename=pdbfile, chain=binder_chain, fix_pos=to_design_positions, inverse=True)

    # sample MPNN sequences in parallel
    mpnn_sequences = mpnn_model.sample(temperature=temperature, num=samples, batch=1)

    return mpnn_sequences


def _ensure_db(db_path: str):

    """
    Open (or create) the SQLite database, configure concurrency-friendly pragmas,
    and ensure the 'pool' table exists with a UNIQUE key on 'seq'.
    """

    new = not os.path.exists(db_path)

    # Connect with a generous timeout so writers wait instead of failing
    # isolation_level=None -> autocommit mode; but 'with con:' starts a txn explicitly
    con = sqlite3.connect(db_path, timeout=60, isolation_level=None)

    # WAL enables concurrent readers and a single writer with minimal blocking
    con.execute("PRAGMA journal_mode=WAL")

    # Tuning: NORMAL is a solid default (FULL is safer but slower; OFF is risky)
    con.execute("PRAGMA synchronous=NORMAL")

    # Create the pool table; PRIMARY KEY -> unique + indexed
    con.execute("CREATE TABLE IF NOT EXISTS pool(seq TEXT PRIMARY KEY)")

    # Optional one-time vacuum when creating a fresh DB
    if new:
        con.execute("VACUUM")

    return con


def mpnn_filter(mpnn_data: dict, db_path: str):

    """
    Returns (mpnn_data_filt, pool_list)

    mpnn_data_filt contains ONLY sequences that were *truly new at commit time*.
    It is safe under arbitrary parallelism: duplicates accepted by other jobs
    will NOT appear here because their INSERTs will fail/ignore.
    """

    con = _ensure_db(db_path)

    # Deterministic per-call order
    items = sorted(mpnn_data.items(), key=lambda x: x[0])

    accepted = {}  # original_key -> data (only for rows that actually got inserted)

    # One transaction: INSERT is the arbiter of "newness"
    with con:
        for k, d in items:
            seq = d["sequence"]
            # INSERT OR IGNORE won't error on duplicates; rowcount==1 only if it was new
            cur = con.execute("INSERT OR IGNORE INTO pool(seq) VALUES (?)", (seq,))
            if cur.rowcount == 1:
                accepted[k] = d  # only sequences atomically inserted are returned

    # Reindex
    mpnn_data_filt = {
        f"mpnn_seq_{i:03}": accepted[k] for i, k in enumerate(sorted(accepted))
    }

    # Optional: full pool (for diagnostics/metrics)
    cur = con.execute("SELECT seq FROM pool ORDER BY seq")
    con.close()

    return mpnn_data_filt
