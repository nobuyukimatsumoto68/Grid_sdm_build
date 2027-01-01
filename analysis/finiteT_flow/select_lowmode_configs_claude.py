# select_lowmode_configs_claude.py
# Choose a few hot configurations by topological charge for the zero-mode solver (propagator_lowmode_claude), from existing
# flow_polyakov_claude output. Only configs whose flow charge is close to an integer are used (|Q5Li - round| < 0.1 at t = 1.8 a^2).
# Usage: python3 select_lowmode_configs_claude.py <flow dir of one stream> <config dir of the stream> <output dir> <list file> [n0 n1 n2]
#        n0, n1, n2 = number of configs with |Q| = 0, 1, 2 (default 3 4 3), evenly spaced in trajectory number
# Env: PBP = condensate table of the stream (first column: trajectory); then only configs that are in the table are used
import glob
import os
import re
import sys

import h5py
import numpy as np

flow, conf, out, listfile = sys.argv[1:5]
want = [int(x) for x in sys.argv[5:8]] or [3, 4, 3]
stream = os.path.basename(os.path.normpath(conf))
if os.path.exists(listfile):
    sys.exit(f"{listfile} exists; nothing written")
have = {0: [], 1: [], 2: []}
pbp = None
if os.environ.get("PBP"):
    pbp = set()
    with open(os.environ["PBP"]) as fh:
        for line in fh:
            w = line.split()
            if w and w[0].isdigit():
                pbp.add(int(w[0]))
    print(f"{len(pbp)} trajectories in {os.environ['PBP']}")
for f in glob.glob(f"{flow}/flow.*.h5"):
    c = int(re.search(r"flow\.(\d+)\.h5$", f).group(1))
    if pbp is not None and c not in pbp:
        continue
    with h5py.File(f) as h:
        q = float(h["Q5Li"][int(np.argmin(np.abs(h["t"][:] - 1.8)))])
    k = abs(round(q))
    if k in have and abs(q - round(q)) < 0.1 and os.path.exists(f"{conf}/{stream}_lat.{c}"):
        have[k].append((c, q))
lines = []
for k, n in zip((0, 1, 2), want):
    v = sorted(have[k])
    n = min(n, len(v))
    if n == 0:
        pick = []
    elif n == 1:
        pick = [v[len(v) // 2]]
    else:
        pick = [v[round(i * (len(v) - 1) / (n - 1))] for i in range(n)]
    print(f"|Q| = {k}: {len(v)} candidates, using " + ", ".join(f"{c} (Q = {q:+.2f})" for c, q in pick))
    lines += [f"{conf}/{stream}_lat.{c} {out}/lowmode.{c}.h5" for c, q in pick]
os.makedirs(os.path.dirname(os.path.abspath(listfile)), exist_ok=True)
with open(listfile, "w") as fh:
    fh.write("\n".join(lines) + "\n")
print(f"wrote {len(lines)} configs to {listfile}")
