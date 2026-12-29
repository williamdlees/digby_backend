import json
import sqlite3
import sys
con = sqlite3.connect(sys.argv[1])
con.row_factory = sqlite3.Row
cur = con.cursor()
tables = [r[0] for r in cur.execute("SELECT name FROM sqlite_master WHERE type='table' AND name NOT LIKE 'sqlite_%' ORDER BY name").fetchall()]
out = {}
for t in tables:
    cols = [c[1] for c in cur.execute(f"PRAGMA table_info({t})").fetchall()]
    rows = [dict(zip(cols, [str(v) if v is not None else None for v in row])) for row in cur.execute(f"SELECT * FROM {t} ORDER BY 1").fetchall()]
    out[t] = rows
print(json.dumps(out, indent=1))
