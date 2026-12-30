# compare_flow_h5_claude.py
# Compare two flow measurements of the SAME configuration at common flow times (e.g. flow_polyakov_claude against wflow_q_h5_claude).
# A wrong flow normalization (3.0 instead of N_c = 4) shows up as a 25-30 % difference in t2E_plaq.
# Usage: python3 compare_flow_h5_claude.py <new.h5> <reference.h5>
import sys

import h5py
import numpy as np

with h5py.File(sys.argv[1]) as a, h5py.File(sys.argv[2]) as b:
    ta = a["t"][:]
    tb = b["t"][:]
    pairs = [(i, int(np.argmin(np.abs(tb - t)))) for i, t in enumerate(ta) if np.abs(tb - t).min() < 1.0e-9]
    i = [p[0] for p in pairs]
    j = [p[1] for p in pairs]
    print(f"{len(pairs)} common flow times, t = {ta[i[0]]:.2f} ... {ta[i[-1]]:.2f}")
    ok = len(pairs) > 1
    for name, tol in (("t2E_plaq", 1.0e-3), ("t2E_clover", 1.0e-3), ("Q_clover", 2.0e-2), ("Q5Li", 2.0e-2)):
        d = np.abs(a[name][:][i] - b[name][:][j]).max()
        ok = ok and d < tol
        print(f"  {name:11s} largest difference {d:.2e}  (allowed {tol:.0e})")
print("PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
