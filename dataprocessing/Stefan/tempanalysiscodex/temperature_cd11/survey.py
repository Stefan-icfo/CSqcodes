import json
import sqlite3
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from zoneinfo import ZoneInfo

DB_DIR = Path(r"D:\databases CD11_D7_C1")
OUT = Path(__file__).resolve().parent
TZ = ZoneInfo("Europe/Paris")


def local(ts):
    return datetime.fromtimestamp(ts, timezone.utc).astimezone(TZ).isoformat() if ts else None


def main():
    survey = []
    for path in sorted(DB_DIR.glob("*.db")):
        print(f"DATABASE {path.name} {path.stat().st_size / 1e9:.2f} GB", flush=True)
        try:
            with sqlite3.connect(path.as_uri() + "?mode=ro", uri=True) as c:
                c.execute("PRAGMA query_only=ON")
                c.row_factory = sqlite3.Row
                if not c.execute("SELECT 1 FROM sqlite_master WHERE name='runs'").fetchone():
                    continue
                rows = c.execute("SELECT r.run_id,r.exp_id,e.name AS experiment,r.name,r.result_table_name,r.run_timestamp,r.completed_timestamp,r.parameters FROM runs r LEFT JOIN experiments e ON e.exp_id=r.exp_id ORDER BY r.run_id").fetchall()
                runs = [{**dict(r), "start_local": local(r["run_timestamp"]), "end_local": local(r["completed_timestamp"])} for r in rows]
                dates = [r["start_local"] for r in runs if r["start_local"]]
                specs = [r for r in runs if any(s in (r["parameters"] or "").lower() for s in ("psd", "spectrum", "spectral")) or "spectr" in (r["experiment"] or "").lower()]
                target = [r for r in runs if r["start_local"] and r["start_local"][5:10] in ("10-16", "10-17")]
                print(f"  {len(runs)} runs; {min(dates) if dates else None} to {max(dates) if dates else None}; {len(specs)} spectra", flush=True)
                print("  October 16/17 years:", dict(Counter(r["start_local"][:10] for r in target)), flush=True)
                print("  Target experiments:", dict(Counter(r["experiment"] for r in target)), flush=True)
                survey.append({"database": str(path), "runs": runs})
        except Exception as exc:
            print(f"  ERROR {type(exc).__name__}: {exc}", flush=True)
    (OUT / "database_inventory.json").write_text(json.dumps(survey, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
