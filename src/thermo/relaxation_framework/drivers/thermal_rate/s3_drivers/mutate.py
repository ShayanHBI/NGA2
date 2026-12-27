"""Exact single-match string replacement: mutate.py SRC DST OLD NEW (aborts unless OLD occurs exactly once)."""
import sys
src, dst, old, new = sys.argv[1:5]
text = open(src).read()
n = text.count(old)
if n != 1:
    sys.exit("ABORT: pattern matches %d times (need exactly 1): %r" % (n, old))
open(dst, "w").write(text.replace(old, new))
