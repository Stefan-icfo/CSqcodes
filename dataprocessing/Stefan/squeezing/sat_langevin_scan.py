"""The Langevin model of sat_langevin.py at the measured u, dw, Gamma but a thermal-to-driven ratio reduced by FAC:
which ratio reproduces the measured group A satellites (position, width, A_s/A_w), and is the outward step still there?"""
import sys, os, json, time
import sat_langevin as L

FAC = (0.3, 0.1, 0.03)

if __name__ == "__main__":
    for lab in sys.argv[1:] or ["4 v4 152", "1 v2 951"]:
        G, dw, nb, R = L.rows_for(lab)
        out = []
        for r in R[1:]:
            u, nd = float(r["u_kHz"]), float(r["n_d"])
            for fac in FAC:
                t0 = time.time()
                nu, P, fj = L.simulate(u, dw, G, fac * nb / nd)
                out.append(dict(drive=float(r["drive_uV"]), u=u, nd=nd, fac=fac, ratio=fac * nb / nd, w_meas=float(r["wsat_kHz"]),
                                w_sim=fj, nu=nu.tolist(), P=P.tolist()))
                print("%-12s %6.0f uV  ratio x%.2f = %.3f  (%.0f s)" % (lab, float(r["drive_uV"]), fac, fac * nb / nd, time.time() - t0), flush=True)
        json.dump(out, open(os.path.join(L.HERE, "rowdata", "langevin_scan_%s.json" % lab.replace(" ", "_")), "w"))
