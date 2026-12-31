# select_flow_configs_claude.py
# Step 1 of 3 of the new flow measurement (flow_polyakov_claude): choose configurations and write the lists that
# retrieve_flow_configs_claude.sh and run_flow_polyakov_tuo_claude.sh use. Reads only saved "htar -tf" listings; no HPSS access.
#
# Hot 24^3x8 streams: first THERM trajectories dropped, then one config per SPACING trajectories (about one autocorrelation time of Q).
# T=0 24^3x48 streams: NT0 evenly spaced configs after the cut (scale setting).
#
# Usage: python3 select_flow_configs_claude.py            (existing lists are left alone; use a new FLOW_LISTS directory to change them)
#   Additional streams go into their own list directory, e.g. m = 0.05 at higher temperature:
#     FLOW_SET=highT FLOW_LISTS=$FLOW_OUT/lists_highT python3 select_flow_configs_claude.py
#   and the same FLOW_LISTS must then be set for the retrieval and run scripts.
# Env: FLOW_SET (main, highT), FLOW_IDX (listings), FLOW_CONF (configs go here), FLOW_OUT (h5 output), FLOW_LISTS (lists go here)
import os
import re
import sys

BASE = "/p/lustre5/matsumoto5"
IDX = os.environ.get("FLOW_IDX", f"{BASE}/ensemble_inventory_claude/hpss/idx")
CONF = os.environ.get("FLOW_CONF", f"{BASE}/conf_finiteT_claude")
OUT = os.environ.get("FLOW_OUT", f"{BASE}/flow_finiteT_claude")
LISTS = os.environ.get("FLOW_LISTS", f"{OUT}/lists")

HOT = "conf_nc4nf1_248"
COLD = "conf_nc4nf1_2448"
NT0 = 40
SIZE_GB = {HOT: 0.1132, COLD: 0.6795}

# (set, stream tag, first trajectory kept, spacing); spacing 0 = NT0 evenly spaced configs
STREAMS = []
for b in ("10p75", "10p75c", "10p80", "10p80c", "10p850", "10p850c", "10p90", "10p90c"):
    STREAMS.append((HOT, f"b{b}_m0p0100", 1000, 60))
for b in ("10p830", "10p830c", "10p840", "10p840c", "10p85", "10p85c", "10p870", "10p870c"):
    STREAMS.append((HOT, f"b{b}_m0p0500", 1000, 160))
for b in ("10p750", "10p850"):
    STREAMS.append((COLD, f"b{b}_m0p0100", 160, 0))
for b in ("10p830", "10p850"):
    STREAMS.append((COLD, f"b{b}_m0p0500", 500, 0))

if os.path.exists(LISTS):
    sys.exit(f"{LISTS} exists; nothing written")

allidx = os.listdir(IDX)

FLOW_SET = os.environ.get("FLOW_SET", "main")
if FLOW_SET == "highT":
    # m = 0.05, 24^3x8 above the crossover, h and c; stream names are taken from the listings (beta has 2 or 3 decimals there)
    want = (10.90, 11.00)
    found = set()
    for f in allidx:
        k = re.match(HOT + r"_(b(\d+)p(\d+)c?_m0p0500)\.\d+xxx\.tar", f)
        if k and any(abs(float(f"{k.group(2)}.{k.group(3)}") - b) < 1.0e-6 for b in want):
            found.add(k.group(1))
    if len(found) != 2 * len(want):
        sys.exit(f"expected {2 * len(want)} streams for highT, found {sorted(found)}: are their listings in {IDX}?")
    STREAMS = [(HOT, tag, 1000, 80) for tag in sorted(found)]
elif FLOW_SET != "main":
    sys.exit(f"unknown FLOW_SET {FLOW_SET}")
total = 0.0
plan = []
for cset, tag, first, spacing in STREAMS:
    stream = f"{cset}_{tag}"
    traj = {}
    for f in allidx:
        k = re.match(re.escape(stream) + r"\.(\d+)xxx\.tar", f)
        if not k:
            continue
        with open(f"{IDX}/{f}", errors="replace") as fh:
            for line in fh:
                g = re.search(re.escape(stream) + r"_lat\.(\d+)\s*$", line)
                if g:
                    traj[int(g.group(1))] = f"{stream}.{k.group(1)}xxx.tar"
    have = sorted(t for t in traj if t >= first)
    if not have:
        sys.exit(f"no configs found for {stream} in {IDX}")
    if spacing > 0:
        pick = [have[0]]
        for t in have[1:]:
            if t >= pick[-1] + spacing:
                pick.append(t)
    else:
        n = min(NT0, len(have))
        pick = sorted({have[round(i * (len(have) - 1) / (n - 1))] for i in range(n)})
    gb = len(pick) * SIZE_GB[cset]
    total += gb
    plan.append((cset, stream, pick, traj))
    print(f"{stream:36s} {len(pick):4d} configs  traj {pick[0]}-{pick[-1]}  {gb:6.1f} GB")
print(f"total {sum(len(p[2]) for p in plan)} configs, {total:.0f} GB")

os.makedirs(f"{LISTS}/members")
os.makedirs(f"{LISTS}/flow")
for cset, stream, pick, traj in plan:
    tars = {}
    for t in pick:
        tars.setdefault(traj[t], []).append(t)
    for tar, ts in tars.items():
        with open(f"{LISTS}/members/{tar}.txt", "w") as fh:
            fh.write("".join(f"{stream}_lat.{t}\n" for t in ts))
    with open(f"{LISTS}/flow/{stream}.txt", "w") as fh:
        fh.write("".join(f"{CONF}/{cset}/{stream}/{stream}_lat.{t} {OUT}/{cset}/{stream}/flow.{t}.h5\n" for t in pick))
print(f"lists written to {LISTS}")
