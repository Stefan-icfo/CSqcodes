"""point explicit figs_short_v23/<name> references of the v33 source to figs_short_v33/<name> where that file exists"""
import io, os
M = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "memos")
p = os.path.join(M, "kerr_memo_short_v33.tex"); s = io.open(p, encoding="utf-8").read()
for f in sorted(os.listdir(os.path.join(M, "figs_short_v33"))):
    n = s.count("figs_short_v23/" + f)
    if n:
        s = s.replace("figs_short_v23/" + f, "figs_short_v33/" + f); print("%d x %s" % (n, f))
io.open(p, "w", encoding="utf-8", newline="\n").write(s)
