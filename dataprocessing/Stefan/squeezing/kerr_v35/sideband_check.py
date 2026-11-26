import os, sys, json, sqlite3
D = r'D:\databases CD12_B5_F4'
def osc(db, run):
    c = sqlite3.connect(f'file:{os.path.join(D, db)}.db?mode=ro', uri=True)
    r = c.execute('select snapshot, name from runs where run_id=?', (run,)).fetchone(); c.close()
    if r is None or r[0] is None: return None
    z = json.loads(r[0])['station']['instruments']['zurich']['submodules']
    f = lambda n: z['oscs']['channels'][f'zurich_oscs{n}']['parameters']['freq']['value'] / 1e6
    return f(0), f(1), r[1]
K = [("1 v2 951 A", "CD12_B5_F4v2", [951, 1025, 1185, 1187]), ("3 v4 29 A", "CD12_B5_F4v4_compacted", [29, 115, 117, 119]),
     ("4 v4 152 A", "CD12_B5_F4v4_compacted", [152, 224]), ("5 v5 4 A", "CD12_B5_F4v5", [4, 64, 154, 156]),
     ("6 v5 66 A", "CD12_B5_F4v5", [66, 152]), ("7 v8 1074 B", "CD12_B5_F4v8", [1074, 1154, 1156, 1158]),
     ("8 v8 1381 C", "CD12_B5_F4v8", [1381, 1461, 1463, 1465]), ("9 v8 1708 C", "CD12_B5_F4v8", [1708, 1788, 1790, 1792]),
     ("10 v11 2948 D", "CD12_B5_F4v11", [2948, 3028, 3030, 3032]),
     ("soft v2", "CD12_B5_F4v2", [416, 446, 471, 513]), ("soft v3", "CD12_B5_F4v3", [132, 192, 260, 372]),
     ("soft v7", "CD12_B5_F4v7", [742, 780]), ("soft v8", "CD12_B5_F4v8", [1323, 1371, 1490, 1640, 1976, 2230]),
     ("soft v39", "CD12_B5_F4v39_29_11_25", [16, 161, 174, 319, 332, 477, 490, 635, 646, 747]),
     ("soft v40", "CD12_B5_F4v40_30_11_25", [84, 231]), ("soft v41", "CD12_B5_F4v41_01_12_25_repaired", [126, 273, 285, 412]),
     ("v23 acf", "CD12_B5_F4v23_23_10_25_repaired", [55, 155]), ("v3 acf", "CD12_B5_F4v3", [380, 385])]
for lab, db, runs in K:
    for r in runs:
        try:
            o = osc(db, r)
            if o is None: print(f"{lab:14s} {r:5d}  no snapshot"); continue
            s = 'ABOVE' if o[0] > o[1] else 'below'
            print(f"{lab:14s} {r:5d}  osc0 {o[0]:9.4f}  osc1 {o[1]:9.4f}  {s}  {o[2][:55]}")
        except Exception as e: print(f"{lab:14s} {r:5d}  ERR {e!r}"[:120])
    sys.stdout.flush()
