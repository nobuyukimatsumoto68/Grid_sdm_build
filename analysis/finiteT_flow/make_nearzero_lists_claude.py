# make_nearzero_lists_claude.py
# Lists for the near-zero mode solver (submit_hermitian_tuolumne_claude.sh) from the configurations that already have a flow measurement:
# per stream, configurations at least SPACING trajectories apart. Reads the flow lists only; copies nothing.
# tuolumne sees only /p/lustre5, the configurations are on /p/lustre1: the rsync command for oslic is printed at the end.
# The order is every second one first, then the rest, so that a half-finished stream is still evenly spaced.
#
# Usage: python3 make_nearzero_lists_claude.py <spacing> [stream ...]      (default: all hot 24^3x8 streams found)
#   e.g. python3 make_nearzero_lists_claude.py 120 conf_nc4nf1_248_b10p850_m0p0100 conf_nc4nf1_248_b10p850c_m0p0100
# Env: FLOW_OUT (flow output with lists*/flow/<stream>.txt), DEST (configs and results on lustre5)
# Existing lists are left alone.
import glob
import os
import re
import sys

OUT = os.environ.get("FLOW_OUT", "/p/lustre1/matsumoto5/flow_finiteT_claude")
DEST = os.environ.get("DEST", "/p/lustre5/matsumoto5/lowmode_claude")
HOT = "conf_nc4nf1_248_"

spacing = int(sys.argv[1])
want = sys.argv[2:]
found = {}
for f in sorted(glob.glob(f"{OUT}/lists*/flow/{HOT}*.txt")):
    found.setdefault(os.path.basename(f)[:-4], []).append(f)
if not want:
    want = sorted(found)
missing = [s for s in want if s not in found]
if missing:
    sys.exit(f"no flow list for {missing} in {OUT}/lists*/flow")

total = 0
src_root = {}
for stream in want:
    conf = {}
    nolist = 0
    for f in found[stream]:
        with open(f) as fh:
            for line in fh:
                cfg, h5 = line.split()
                if os.path.isfile(cfg) and os.path.isfile(h5):
                    conf[int(re.search(r"_lat\.(\d+)$", cfg).group(1))] = cfg
                else:
                    nolist += 1
    if not conf:
        sys.exit(f"{stream}: no configuration with flow output")
    traj = sorted(conf)
    pick = [traj[0]]
    for t in traj[1:]:
        if t >= pick[-1] + spacing:
            pick.append(t)
    gaps = [b - a for a, b in zip(pick, pick[1:])]
    order = pick[::2] + pick[1::2]
    outdir = f"{DEST}/{stream}"
    name = f"{outdir}/list_every{spacing}.txt"
    state = "exists, left alone"
    if not os.path.exists(name):
        os.makedirs(outdir, exist_ok=True)
        with open(name, "w") as fh:
            fh.write("".join(f"{outdir}/{os.path.basename(conf[t])} {outdir}/every{spacing}/lowmode.{t}.h5\n" for t in order))
        with open(f"{outdir}/copy_every{spacing}.txt", "w") as fh:
            fh.write("".join(f"{os.path.basename(conf[t])}\n" for t in order))
        state = "written"
    src_root[stream] = os.path.dirname(conf[pick[0]])
    total += len(pick)
    print(f"{stream:36s} {len(pick):4d} of {len(traj):4d} configs  traj {pick[0]}-{pick[-1]}  spacing {min(gaps, default=0)}-{max(gaps, default=0)}"
          f"  {len(pick) * 0.1132:5.1f} GB  without flow output {nolist}  list {state}")
print(f"total {total} configs, {total * 0.1132:.0f} GB")
print("copy on oslic (complete files are skipped):")
for stream in want:
    print(f"rsync -a --files-from={DEST}/{stream}/copy_every{spacing}.txt {src_root[stream]}/ {DEST}/{stream}/")
