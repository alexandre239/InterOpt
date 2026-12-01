#!/usr/bin/env python3
"""
txt_to_sqlite_pool.py

Convert a TXT pool (one sequence per line) into a SQLite DB with a UNIQUE pool.
- Duplicates in the TXT are ignored.
- Safe to run multiple times; only new sequences are added.

Usage:
  python txt_to_sqlite_pool.py --txt /path/to/pool.txt --db /path/to/mpnn_pool.db
  # optional flags:
  #   --trim-empty (default: on)  --no-trim-empty to keep blank lines
  #   --strip (default: on)       --no-strip to avoid stripping whitespace
"""

import argparse
import os
import sqlite3
from typing import Iterable

def ensure_db(db_path: str) -> sqlite3.Connection:
    new = not os.path.exists(db_path)
    con = sqlite3.connect(db_path, timeout=60, isolation_level=None)  # autocommit
    con.execute("PRAGMA journal_mode=WAL")
    con.execute("PRAGMA synchronous=NORMAL")
    con.execute("CREATE TABLE IF NOT EXISTS pool(seq TEXT PRIMARY KEY)")
    if new:
        con.execute("VACUUM")
    return con

def iter_sequences_from_txt(txt_path: str,
                            strip: bool = True,
                            trim_empty: bool = True) -> Iterable[str]:
    with (open(txt_path, 'r', encoding='utf-8', errors='strict')
          if txt_path != '-' else
          __import__('sys').stdin) as f:
        for line in f:
            seq = line.rstrip("\n")
            if strip:
                seq = seq.strip()
            if trim_empty and not seq:
                continue
            yield seq

def import_txt_into_db(txt_path: str,
                       db_path: str,
                       strip: bool = True,
                       trim_empty: bool = True) -> tuple[int, int, int]:
    """
    Returns (total_read, inserted, ignored_duplicates)
    """
    con = ensure_db(db_path)
    total = inserted = dup_ignored = 0

    # Use a single transaction for speed + atomicity
    with con:
        for seq in iter_sequences_from_txt(txt_path, strip=strip, trim_empty=trim_empty):
            total += 1
            cur = con.execute("INSERT OR IGNORE INTO pool(seq) VALUES (?)", (seq,))
            if cur.rowcount == 1:
                inserted += 1
            else:
                dup_ignored += 1
    con.close()
    return total, inserted, dup_ignored

def count_rows(db_path: str) -> int:
    con = ensure_db(db_path)
    n, = con.execute("SELECT COUNT(*) FROM pool").fetchone()
    con.close()
    return n

def main():
    ap = argparse.ArgumentParser(description="Convert TXT pool to SQLite (deduplicated).")
    ap.add_argument("--txt", required=True, help="Path to TXT file (or '-' for stdin).")
    ap.add_argument("--db", required=True, help="Path to output SQLite DB (e.g., mpnn_pool.db).")
    ap.add_argument("--strip", action=argparse.BooleanOptionalAction, default=True,
                    help="Strip surrounding whitespace from each line (default: True).")
    ap.add_argument("--trim-empty", action=argparse.BooleanOptionalAction, default=True,
                    help="Drop empty/blank lines (default: True).")
    args = ap.parse_args()

    # Ensure parent dir exists
    os.makedirs(os.path.dirname(os.path.abspath(args.db)) or ".", exist_ok=True)

    total, ins, dups = import_txt_into_db(
        txt_path=args.txt,
        db_path=args.db,
        strip=args.strip,
        trim_empty=args.trim_empty
    )
    final_count = count_rows(args.db)

    print(f"[OK] Read: {total:,}  Inserted: {ins:,}  Duplicates ignored: {dups:,}")
    print(f"[OK] Final DB row count: {final_count:,}")
    print(f"[OK] Database at: {os.path.abspath(args.db)}")

if __name__ == "__main__":
    main()
