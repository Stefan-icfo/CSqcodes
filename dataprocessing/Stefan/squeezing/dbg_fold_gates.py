import kerr_fit as K
from gate_table import gates, fmt
db = [d[1] for d in K.DATASETS if d[0].startswith("7 ")][0]
for rid, what in ((1074, "satellite drive (#7 first)"), (1154, "satellite drive (#7 last)"),
                  (1160, "foldover first"), (1169, "foldover last"),
                  (1156, "thermal"), (1158, "background")):
    g, src = gates(db, rid)
    print("%-28s run %4d (snap %s): %s" % (what, rid, src, "  ".join(fmt(v) for v in g)))
