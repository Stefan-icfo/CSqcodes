"""Run any #1 analysis script with the readout-filter correction (memos/readout_filter/README.md) switched on for this run only.
usage: python with_filter.py TAG path/to/script.py [args ...]
  TAG: emp (h divided out, thermal fit of #1 within +-40 kHz), empw<W> (thermal fit within +-W kHz, eta free; e.g. empw15),
       tank (finite_exc fits only: measured tank x lock-in instead of the background shape)
FE_FILTER is set only for the child process, so later runs stay on the baseline. Outputs go to out_filter/<TAG>/ next to the script's
usual output folder; nothing of the baseline is written."""
import os, re, sys, shutil, subprocess
if len(sys.argv) < 3:
    sys.exit(__doc__)
TAG, SCRIPT = sys.argv[1], os.path.abspath(sys.argv[2])
if not re.fullmatch(r"emp(w\d+(\.\d+)?)?|tank", TAG):
    sys.exit("unknown tag %s\n%s" % (TAG, __doc__))
SQ = os.path.dirname(os.path.abspath(__file__)); H = os.path.join(SQ, "finite_exc", "out_filter", TAG, "h_%s.npz" % TAG)
if TAG.startswith("emp") and not os.path.exists(H):     # a new window tag: the same empirical h as emp
    os.makedirs(os.path.dirname(H), exist_ok=True); shutil.copy(os.path.join(SQ, "finite_exc", "out_filter", "emp", "h_emp.npz"), H)
sys.exit(subprocess.call([sys.executable, "-B", SCRIPT] + sys.argv[3:], cwd=os.path.dirname(SCRIPT), env=dict(os.environ, FE_FILTER=TAG)))
