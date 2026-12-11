"""Search over three-stratum laws (weights 1,2,1) for the 100-test design of Section 10.
Uses the supplied integer evaluator continuous.enclose (check=False skips only the
small-case cross-check; the structural assertions still run). Target masses are
(A, D, L-A-D)/L. Prints L, A, D, lower and upper enclosure, seconds.
Usage, from this folder:
  python3 -B family_search.py 20000 0,5,8,10,12,15,20 20,30,40,50,60,70,80
  python3 -B family_search.py 40000 20 100,102,104,106,108,110,112
  python3 -B family_search.py 40000 19,21 104
About 6 s per law on one thread."""
import sys, time, io, contextlib
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from continuous import enclose
L = int(sys.argv[1]); As = [int(x) for x in sys.argv[2].split(',')]; Ds = [int(x) for x in sys.argv[3].split(',')]
for A in As:
    for D in Ds:
        t = time.time()
        with contextlib.redirect_stdout(io.StringIO()):
            lo, hi = enclose(A=A, D=D, L=L, check=False)
        print(L, A, D, "%.15f %.15f" % (float(lo), float(hi)), "%.1fs" % (time.time() - t), flush=True)
