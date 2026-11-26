import qcodes as qc, os
import foldover_fit as F
db = r"D:\databases CD12_B5_F4\CD12_B5_F4v11.db"
qc.config["core"]["db_location"] = db
qc.initialise_or_create_database_at(db)
for rid in (2470, 3030):
    ds = qc.load_by_id(rid)
    p = ds.get_parameter_data()
    print("run %d exp=%r" % (rid, ds.exp_name[:55]))
    print("   params:", list(p.keys()))
    try:
        x, y, _ = F.load_psd(rid)
        print("   load_psd OK, n=%d" % len(x))
    except Exception as e:
        print("   load_psd FAILED: %r" % (e,))
