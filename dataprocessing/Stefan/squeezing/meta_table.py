"""Compare the custom metadata of the interleaved runs across the K/K_th sign split."""
import json, os
import kerr_fit as K

SIGN = {"1": "same", "5": "same", "6": "same", "7": "same",
        "3": "INV", "4": "INV", "9": "INV", "10": "INV"}
M = json.load(open(os.path.join(K.HERE, "meta_custom.json")))
ORDER = [n for n in ("1", "5", "6", "7", "3", "4", "9", "10") if n in M]
KEYS = ["rbw", "filter_bw", "nr_bursts", "nr_reps_nodrive", "center_freq", "freq_mech_corrected",
        "probe_freq", "rlc_freq", "max_avg_avg_psd_", "gateampatinstr",
        "self_sigouts_sigouts0_amplitudes_amplitudes0_value",
        "self_sigout0_amp0_enabled_param", "self_sigout1_amp1_enabled_param"]

for src in ("drive-1", "thermal-1"):
    print("\n" + "=" * 100)
    print("custom metadata from the interleaved run at %s" % src)
    print("=" * 100)
    print("%-42s %s" % ("key", "  ".join("%-13s" % ("#%s(%s)" % (n, SIGN[n][:3])) for n in ORDER)))
    for k in KEYS:
        vals = []
        for n in ORDER:
            m = M[n].get(src, {})
            v = m.get(k)
            if "__error__" in m:
                v = "n/a"
            if v is None:
                v = "-"
            try:
                v = "%.6g" % float(v)
            except (TypeError, ValueError):
                v = str(v)[:13]
            vals.append(v)
        if len(set(vals)) == 1:
            continue
        have = [(n, v) for n, v in zip(ORDER, vals) if v not in ("n/a", "-")]
        sv = {v for n, v in have if SIGN[n] == "same"}
        iv = {v for n, v in have if SIGN[n] == "INV"}
        sep = "   <== SEPARATES" if (sv and iv and sv.isdisjoint(iv)) else ""
        print("%-42s %s%s" % (k, "  ".join("%-13s" % v for v in vals), sep))
print("\nn/a = the interleaved runs were removed when the database was compacted (v4).")
