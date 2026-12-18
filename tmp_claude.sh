#!/bin/bash
# tmp_claude.sh
#
# Chunk 6 step 2 (source frames in two_baryon_mom_contract_claude; plan
# src/gauge_gen_Nc4/two_baryon_irrep_ops_impl_plan_claude.md):
#   (1) compile two_baryon_mom_contract_claude.cc (Grid build_cuda129)
#   (2) COLD frame 0 (ColdConfig.prop.lime): must equal the OLD-binary ColdConfig.frame0.mom.h5 exactly
#   (3) COLD frame (2,2,2,3) (ColdConfig.o2_2_2_3.prop.lime): must now equal frame 0 for ALL datasets
#       (P=0, single baryon AND fixed-point sinks), with NO roll (binary writes t - t_origin and
#       translates the fixed-point sink corners); SELF-CHECK must be PASSED (natural-scale floor)
#   (4) REAL lat.1000 (archived m0.4 M5 1.5 q00, code test only): frame 0 must equal the archived
#       gevp_mom.1000.h5 (old binary) exactly
#
# NOTE: uses GPU device 0 -- run only when device 0 is free.
# Run:  ./tmp_claude.sh
# Then Claude reads: frames_contract_check_claude.log
set -u

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LOG="${ROOT}/frames_contract_check_claude.log"
BINDIR="${ROOT}/src/gauge_gen_Nc4"
ARCH="/mnt/baracuda_14/grid_claude/archive_M5wrong_claude/Grid_sdm_build/src/gauge_gen_Nc4"

export PATH=/mnt/hdd_barracuda/opt/openmpi_cuda129/bin:${PATH}
export LD_LIBRARY_PATH=/mnt/hdd_barracuda/opt/openmpi_cuda129/lib:${LD_LIBRARY_PATH:-}
export OMPI_CXX=g++-12
export OMPI_CC=gcc-12
export OMP_NUM_THREADS=4

{
  echo "=================================================================="
  echo " (1) COMPILE two_baryon_mom_contract_claude.cc"
  date
  echo "=================================================================="
  GRID=/mnt/baracuda_14/grid_claude/build_cuda129 "${ROOT}/compile_two_baryon_claude.sh" two_baryon_mom_contract_claude.cc || { echo "COMPILE FAILED"; exit 1; }

  echo
  echo "=================================================================="
  echo " (2)+(3) COLD frame 0 and frame (2,2,2,3), new binary"
  date
  echo "=================================================================="
  ( cd "${BINDIR}" && ./bin/two_baryon_mom_contract_claude --grid 8.8.8.8 --mpi 1.1.1.1 \
      --src ColdConfig.prop.lime --out ColdConfig.frame0.v2.mom.h5 --sink-smear 2.0 20 --check 4 ) || { echo "CONTRACT 0 FAILED"; exit 1; }
  ( cd "${BINDIR}" && ./bin/two_baryon_mom_contract_claude --grid 8.8.8.8 --mpi 1.1.1.1 \
      --src ColdConfig.o2_2_2_3.prop.lime --out ColdConfig.o2_2_2_3.v2.mom.h5 --sink-smear 2.0 20 --check 4 ) || { echo "CONTRACT 1 FAILED"; exit 1; }

  echo
  echo "=================================================================="
  echo " (4) REAL lat.1000 frame 0 (archived 1.5 q00; code regression only)"
  date
  echo "=================================================================="
  ( cd "${BINDIR}" && ./bin/two_baryon_mom_contract_claude --grid 24.24.24.48 --mpi 1.1.1.1 \
      --src "${ARCH}/props_2448_b11p045_m0p4000/conf_nc4nf1_2448_b11p045_m0p4000.1000.prop.lime" \
      --out gevp_mom.1000.v2.h5 --check 4 ) || { echo "LAT.1000 FAILED"; exit 1; }

  echo
  echo "=================================================================="
  echo " (5) python comparisons"
  echo "=================================================================="
  cd "${BINDIR}" || exit 1
  ARCH="${ARCH}" python3 - <<'PY'
import os
import h5py
import numpy as np
def rc(f, n):
    d = f[n]["data"][()]
    return np.asarray(d["re"]) + 1j * np.asarray(d["im"])
def compare(fa, fb, label, prefixes):
    a = h5py.File(fa, "r")
    b = h5py.File(fb, "r")
    worst = 0.0
    n = 0
    for k in a.keys():
        if not k.startswith(prefixes):
            continue
        x = rc(a, k)
        y = rc(b, k)
        r = np.max(np.abs(x - y)) / max(np.max(np.abs(x)), 1e-300)
        worst = max(worst, r)
        n += 1
    print(f"{label}: {n} datasets, worst rel/max = {worst:.3e}", "PASSED" if worst < 1e-6 else "FAILED")
compare("ColdConfig.frame0.mom.h5", "ColdConfig.frame0.v2.mom.h5", "(2) cold frame 0, new vs old binary", ("C2B", "CB"))
compare("ColdConfig.frame0.v2.mom.h5", "ColdConfig.o2_2_2_3.v2.mom.h5", "(3) cold frame (2,2,2,3) vs frame 0, no roll", ("C2B", "CB"))
compare(os.environ["ARCH"] + "/gevp_mom.1000.h5", "gevp_mom.1000.v2.h5", "(4) lat.1000 frame 0, new vs old binary", ("C2B", "CB"))
for f in ("ColdConfig.frame0.v2.mom.h5", "ColdConfig.o2_2_2_3.v2.mom.h5", "gevp_mom.1000.v2.h5"):
    m = h5py.File(f, "r")["meta"]
    o = m.attrs["origin"] if "origin" in m.attrs else m["origin"][()]
    print(f, "meta origin", o, "checkMaxRel", m.attrs["checkMaxRel"])
PY
  grep -h "SELF-CHECK" "${LOG}" | tail -n 3

  echo
  echo "=================================================================="
  echo " frames contraction check finished"
  date
  echo "=================================================================="
} 2>&1 | tee "${LOG}"
