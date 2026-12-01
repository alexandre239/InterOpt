import sqlite3, sys

db_path = sys.argv[1]  # <working_dir>/mpnn_pool/mpnn_seq_pool.db

with sqlite3.connect(db_path) as con:
    n, = con.execute("SELECT COUNT(*) FROM pool").fetchone()

print(f"Total sequences: {n}")
