"""higher_order.csv of the workspace: rows 3, 4, 5 from the v33 rerun, the others from the default table"""
import os, csv
W = os.path.dirname(os.path.abspath(__file__))
new = {r["ds"]: r for r in csv.DictReader(open(os.path.join(W, "higher_order.csv")))}
old = list(csv.DictReader(open(os.path.join(W, "higher_order_default.csv"))))
rows = [new.get(r["ds"], r) for r in old]
with open(os.path.join(W, "higher_order.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
print("merged:", [(r["ds"], "v33" if r["ds"] in new else "default") for r in rows])
