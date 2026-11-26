# -*- coding: utf-8 -*-
"""Autocorrelation (x/y time-trace) runs in v8: name, size, dt, demod-4 rate, T, quick quadrature Gamma."""
import sqlite3, json, numpy as np
import acf_core as A
from acf_filter import demod_settings

DB = "CD12_B5_F4v8.db"
c = sqlite3.connect("file:%s\\%s?mode=ro" % (A.DB_DIR, DB), uri=True)
rows = c.execute("select r.run_id, e.name, r.result_table_name from runs r join experiments e "
                 "on r.exp_id=e.exp_id where e.name like '%autocorr%' order by r.run_id").fetchall()
out = []
print("%-5s %-42s %9s %8s %9s %6s %9s %9s %7s" % ("run", "name", "nx", "dt(us)", "rate", "T(mK)",
                                                  "tau(ms)", "Gamma", "rms"))
for run, name, T in rows:
    nx = c.execute("select count(*) from '%s' where x is not null" % T).fetchone()[0]
    o = dict(run=run, name=name, nx=nx)
    if nx > 20000:
        d = A.load(DB, run, maxsamp=1200000)
        ds = demod_settings(A.DB_DIR, DB, run)
        lag = np.arange(1500) * d["dt"]
        Cz = np.abs(A.acf_stack(d["x"] + 1j * d["y"], d["bursts"], 1500).mean(0))
        f = A.fit_exp(lag, Cz, 12e-3)
        o.update(dt=d["dt"], rate=ds.get("rate"), T_mK=d["T_mK"], tau=f["tau"],
                 Gamma=1 / (2 * np.pi * f["tau"]), rms=f["rms"], nburst=len(d["bursts"]))
        print("%-5d %-42s %9d %8.3f %9.2f %6.1f %9.4f %9.1f %7.4f" % (run, name[:42], nx, d["dt"] * 1e6,
              ds.get("rate") or np.nan, d["T_mK"], f["tau"] * 1e3, o["Gamma"], f["rms"]), flush=True)
    else:
        print("%-5d %-42s %9d   (too short / empty)" % (run, name[:42], nx), flush=True)
    out.append(o)
json.dump(out, open("acf_find_v8.json", "w"), indent=1, default=float)
