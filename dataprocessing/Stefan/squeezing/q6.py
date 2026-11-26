import json
IDX = json.load(open("db_index.json"))
volts = lambda g: None if g is None else (g/1e3 if abs(g) > 10 else g)
gcs, ts, db = 0.95748, None, "CD12_B5_F4v11"
# ladder start ts
lad = [r for r in IDX if r["db"]==db and r["kind"]=="mech" and r["rid"]==3034]
print("ladder run 3034:", lad[0]["ts"], lad[0]["gcs"], lad[0]["name"][:60] if lad else "-")
ts = lad[0]["ts"]
th = [r for r in IDX if r["db"]==db and r["ts"] and "thermal" in (r["name"] or "").lower()
      and volts(r["gcs"]) is not None and abs(volts(r["gcs"]) - gcs) < 5e-5
      and abs(r["ts"] - ts) < 36*3600]
print("matching thermals:", [(r["rid"], r["gcs"], round((r["ts"]-ts)/3600,1)) for r in th[:6]])
bg = [r for r in IDX if r["db"]==db and r["ts"] and "background" in (r["name"] or "").lower()
      and abs(r["ts"] - ts) < 36*3600]
print("candidate bgs:", [(r["rid"], round((r["ts"]-ts)/3600,1)) for r in bg[:6]])
