set -e
cd /c/Users/sforstner/csqcodes/dataprocessing/Stefan/squeezing
P=/c/Users/sforstner/anaconda3/envs/qcodes/python
echo "### dataset 10"; $P -u kerr_fit.py 10
echo "### dataset 5 (Gamma fixed 450 Hz)"; $P -u kerr_fit.py 5
echo "### dataset 1 as-is"; $P -u kerr_fit.py 1
python - <<'PY'
import io; p="kerr_fit.py"; s=io.open(p,encoding="utf-8").read()
a='"drive_min_uV": 250, "drive_max_uV": 6000}),'
s=s.replace(a,'"drive_min_uV": 250, "drive_max_uV": 6000, "dw_valid": True}),',1)
io.open(p,"w",encoding="utf-8").write(s)
PY
echo "### dataset 1 WITH the conditioning criterion (trial only)"; $P -u kerr_fit.py 1
python - <<'PY'
import io; p="kerr_fit.py"; s=io.open(p,encoding="utf-8").read()
s=s.replace('"drive_min_uV": 250, "drive_max_uV": 6000, "dw_valid": True}),','"drive_min_uV": 250, "drive_max_uV": 6000}),',1)
io.open(p,"w",encoding="utf-8").write(s)
PY
echo "### done"
