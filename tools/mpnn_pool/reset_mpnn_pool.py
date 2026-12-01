#!/usr/bin/env python3

"""
reset_mpnn_pool.py

Reset an existing mpnn 'pool' SQLite database to a curated list of sequences.

Features:
- Backs up the existing DB (compressed .gz) with a timestamp and optional tag.
- Recreates the DB with the same schema/PRAGMAs as in your mpnn_filter code.
- Inserts the curated set of sequences into pool(seq TEXT PRIMARY KEY).

Usage (CLI):
    python reset_mpnn_pool.py /path/to/pool.db /path/to/sequences.txt --tag mytag

The sequences file is expected to contain one sequence per line. Blank lines
and lines starting with '#' are ignored.
"""

import argparse
import datetime
import gzip
import os
import shutil
import sqlite3
from typing import Iterable, List


def _ensure_db(db_path: str) -> sqlite3.Connection:
    """
    Create a fresh mpnn pool database with the expected schema/PRAGMAs.
    If the file already exists it is used as-is (no backup here).
    """
    new = not os.path.exists(db_path)

    con = sqlite3.connect(db_path, timeout=60, isolation_level=None)
    con.execute("PRAGMA journal_mode=WAL")
    con.execute("PRAGMA synchronous=NORMAL")
    con.execute("CREATE TABLE IF NOT EXISTS pool(seq TEXT PRIMARY KEY)")

    if new:
        con.execute("VACUUM")

    return con


def _backup_existing_db(db_path: str, tag: str | None = None) -> str | None:
    """
    If db_path exists, checkpoint WAL and create a compressed backup (.gz)
    in the same directory. Returns the backup path or None if no backup done.
    """
    if not os.path.exists(db_path):
        return None

    # Try to checkpoint WAL so all data is flushed into the main DB file
    try:
        con = sqlite3.connect(db_path, timeout=60, isolation_level=None)
        con.execute("PRAGMA wal_checkpoint(FULL)")
        con.close()
    except Exception as e:
        # We don't fail hard on checkpoint errors; the DB is still backed up
        print(f"[WARN] WAL checkpoint failed: {e!r}. Proceeding with backup anyway.")

    dir_name = os.path.dirname(db_path)
    base_name = os.path.basename(db_path)

    ts = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
    tag_part = f"-{tag}" if tag else ""
    backup_name = f"{base_name}.backup{tag_part}-{ts}.gz"
    backup_path = os.path.join(dir_name, backup_name)

    print(f"[INFO] Creating compressed backup: {backup_path}")

    # Compress the current DB file into .gz
    with open(db_path, "rb") as f_in, gzip.open(backup_path, "wb") as f_out:
        shutil.copyfileobj(f_in, f_out)

    return backup_path


def reset_mpnn_pool(db_path: str, seqs: Iterable[str], tag: str | None = None) -> None:
    """
    Reset the mpnn pool SQLite database to contain exactly the given sequences.

    Steps:
    1. If db_path exists, checkpoint & backup the DB to a compressed .gz file
       in the same directory, with an optional tag.
    2. Remove the existing DB file.
    3. Recreate the DB with the expected schema/PRAGMAs.
    4. Insert all provided sequences into pool(seq TEXT PRIMARY KEY).

    :param db_path: Path to the mpnn pool SQLite database.
    :param seqs: Iterable of sequence strings.
    :param tag: Optional tag string to include in the backup filename.
    """
    # Backup existing DB (if any)
    backup_path = _backup_existing_db(db_path, tag=tag)
    if backup_path:
        print(f"[INFO] Backup stored at: {backup_path}")

    # Remove existing DB file so we start clean
    if os.path.exists(db_path):
        print(f"[INFO] Removing existing database: {db_path}")
        os.remove(db_path)

    # Recreate DB with schema
    con = _ensure_db(db_path)

    # Normalize / deduplicate sequences
    # Strip whitespace and drop empties
    cleaned: List[str] = []
    seen = set()
    for s in seqs:
        s = s.strip()
        if not s:
            continue
        if s.startswith("#"):
            # Allow comment lines if seqs come from a file
            continue
        if s in seen:
            continue
        seen.add(s)
        cleaned.append(s)

    print(f"[INFO] Inserting {len(cleaned)} unique sequences into new pool.")

    # Insert in a single transaction for performance
    with con:
        con.executemany(
            "INSERT INTO pool(seq) VALUES (?)",
            ((s,) for s in cleaned),
        )

    con.close()
    print(f"[INFO] Reset complete. New database at: {db_path}")


def _load_seqs_from_file(path: str) -> List[str]:
    """
    Load sequences from a plain text file: one sequence per line.
    Blank lines and lines starting with '#' are ignored later in reset_mpnn_pool.
    """
    if not os.path.exists(path):
        raise FileNotFoundError(f"Sequences file not found: {path}")
    with open(path, "r", encoding="utf-8") as f:
        return f.readlines()


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Reset an mpnn pool SQLite database from a curated list of sequences."
    )
    parser.add_argument(
        "db_path",
        help="Path to the mpnn pool SQLite database (will be backed up and recreated).",
    )
    parser.add_argument(
        "seqs_file",
        help="Path to a text file with one sequence per line. "
             "Lines starting with '#' and blank lines are ignored.",
    )
    parser.add_argument(
        "--tag",
        help="Optional tag to embed in the backup filename (e.g. 'pre_refactor').",
        default=None,
    )

    args = parser.parse_args()

    seqs = _load_seqs_from_file(args.seqs_file)
    reset_mpnn_pool(args.db_path, seqs, tag=args.tag)


if __name__ == "__main__":
    main()