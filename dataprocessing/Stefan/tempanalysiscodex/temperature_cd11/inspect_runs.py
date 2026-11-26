import json
import sqlite3
from pathlib import Path

from survey import local

DB = Path(r"D:\databases CD11_D7_C1\CD11_D7_C1.db")
OUT = Path(__file__).resolve().parent


def main():
    with sqlite3.connect(DB.as_uri() + "?mode=ro", uri=True) as c:
        c.execute("PRAGMA query_only=ON")
        c.row_factory = sqlite3.Row
        print("RUN COLUMNS", [r[1] for r in c.execute("PRAGMA table_info(runs)")], flush=True)
        rows = c.execute("SELECT r.run_id,r.exp_id,e.name AS experiment,r.name,r.result_table_name,r.run_timestamp,r.completed_timestamp,r.parameters FROM runs r LEFT JOIN experiments e ON e.exp_id=r.exp_id ORDER BY r.run_id").fetchall()
        target = []
        for r in rows:
            dt = local(r["run_timestamp"])
            if dt and "2024-10-15" <= dt[:10] <= "2024-10-17":
                d = {**dict(r), "start_local": dt, "end_local": local(r["completed_timestamp"])}
                target.append(d)
                if dt[:10] in ("2024-10-16", "2024-10-17"):
                    print(r["run_id"], dt[:19], r["experiment"], "|", r["parameters"], flush=True)
        (OUT / "target_runs.json").write_text(json.dumps(target, indent=2), encoding="utf-8")
        chosen = [r for r in target if "thermal" in r["experiment"] and not r["experiment"].endswith("aux") and "spectrum_vs_time" in r["experiment"]]
        chosen += [r for r in target if r["experiment"].startswith("Conductance_rf_")]
        for r in chosen:
            table = '"' + r["result_table_name"].replace('"', '""') + '"'
            cols = [v[1] for v in c.execute(f"PRAGMA table_info({table})")]
            sample = [dict(v) for v in c.execute(f"SELECT * FROM {table} LIMIT 2")]
            count = c.execute(f"SELECT count(*) FROM {table}").fetchone()[0]
            r.update(columns=cols, sample=sample, table_rows=count)
            print("DETAIL", r["run_id"], count, cols, sample, flush=True)
        (OUT / "selected_runs.json").write_text(json.dumps(chosen, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
