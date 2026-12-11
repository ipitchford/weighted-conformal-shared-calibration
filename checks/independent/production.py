"""Independent floating-point dynamic programme for the two three-stratum laws of Section 10
(weights 1,2,1; m=100, n=19,999, q=0.05). Agrees with the integer certificate continuous.py
to about 3e-14. About 20 minutes per law on one thread; about 0.5 GB of memory.
Run from this folder: uv run --with numpy --with mpmath python3 -I production.py"""
import sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from fractions import Fraction as F
from three_stratum import rejection
for A, D, L in [(1, 5, 2000), (20, 108, 40000)]:
    t0 = time.time()
    lo, hi = rejection(19999, 100, F(1, 20), (F(A, L), F(D, L), F(L - A - D, L)), (1, 2, 1), verbose=True)
    print("Q=(%d,%d,%d)/%d weights (1,2,1): R in [%.15f, %.15f]  %.0f s" % (A, D, L - A - D, L, lo, hi, time.time() - t0), flush=True)
