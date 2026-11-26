"""apply a marker-format patch (@@@OLD / @@@NEW / @@@END blocks) to a text file; every OLD must occur exactly once.
python apply_patch.py target.tex patch.txt"""
import io, sys
tgt, pf = sys.argv[1:3]
s = io.open(tgt, encoding="utf-8").read()
blocks, cur, mode = [], None, None
for ln in io.open(pf, encoding="utf-8").read().split("\n"):
    if ln == "@@@OLD":
        cur, mode = {"old": [], "new": []}, "old"
    elif ln == "@@@NEW":
        mode = "new"
    elif ln == "@@@END":
        blocks.append(("\n".join(cur["old"]), "\n".join(cur["new"]))); mode = None
    elif mode:
        cur[mode].append(ln)
bad = [(i, o[:90].replace("\n", " | "), s.count(o)) for i, (o, n) in enumerate(blocks) if s.count(o) != 1]
for b in bad:
    print("block %d: %d matches: %s" % (b[0], b[2], b[1]))
if bad:
    sys.exit("nothing written")
for o, n in blocks:
    s = s.replace(o, n)
io.open(tgt, "w", encoding="utf-8", newline="\n").write(s)
print("applied %d blocks" % len(blocks))
