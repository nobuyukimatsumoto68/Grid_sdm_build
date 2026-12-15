#!/bin/bash
# tmp_claude.sh
#
# Two-baryon momentum-projected sinks, Chunk 2 validation
# (src/gauge_gen_Nc4/two_baryon_irrep_ops_impl_plan_claude.md):
#   (1) compile two_baryon_mom_contract_claude.cc (Grid build_cuda129)
#   (2) COLD 8^4, existing ColdConfig.prop.lime (point source, NOT re-dumped), passed twice as
#       two source sets; sink kinds point + smeared (2.0 20, same as the old ColdConfig.gevp.h5);
#       --check 6 --brute                                   -> ColdConfig.mom.h5
#   (3) REAL m0.4 lat.1000 (24^3x48, smeared source w=3), point sink only (no local gauge
#       config for sink smearing); --check 4; timing          -> gevp_mom.1000.h5
#   (4) python checks: regression vs ColdConfig.gevp.h5 / gevp.1000.h5, set1 == set0 (cold),
#       effective masses (P=0 vs fixed-point vs 2 m_B)
#
# NOTE: uses GPU device 0 -- run only when device 0 is free.
# Run:  ./tmp_claude.sh
# Then Claude reads: two_baryon_mom_chunk2_claude.log
set -u

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LOG="${ROOT}/two_baryon_mom_chunk2_claude.log"
BINDIR="${ROOT}/src/gauge_gen_Nc4"
BIN="./bin/two_baryon_mom_contract_claude"
PROP1000="props_2448_b11p045_m0p4000/conf_nc4nf1_2448_b11p045_m0p4000.1000.prop.lime"
CHECK="two_baryon_mom_check_claude.py"

# Open MPI rebuilt for the upgraded OS (the old openmpi_cuda hangs at launch).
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
  ls -la /mnt/baracuda_14/grid_claude/build_cuda129/lib/libGrid.a || { echo "libGrid.a MISSING"; exit 1; }
  GRID=/mnt/baracuda_14/grid_claude/build_cuda129 "${ROOT}/compile_two_baryon_claude.sh" two_baryon_mom_contract_claude.cc || { echo "COMPILE FAILED"; exit 1; }

  echo
  echo "=================================================================="
  echo " (2) COLD 8^4: 2 sets (same file), point + smeared sink 2.0 20, --check 6 --brute -> ColdConfig.mom.h5"
  date
  echo "=================================================================="
  ( cd "${BINDIR}" && ${BIN} --grid 8.8.8.8 --mpi 1.1.1.1 \
      --src ColdConfig.prop.lime --src ColdConfig.prop.lime --out ColdConfig.mom.h5 \
      --sink-smear 2.0 20 --check 6 --brute ) || { echo "COLD RUN FAILED"; exit 1; }

  echo
  echo "=================================================================="
  echo " (3) REAL m0.4 lat.1000 24^3x48: point sink, --check 4 -> gevp_mom.1000.h5"
  date
  echo "=================================================================="
  ( cd "${BINDIR}" && ${BIN} --grid 24.24.24.48 --mpi 1.1.1.1 \
      --src "${PROP1000}" --out gevp_mom.1000.h5 --check 4 ) || { echo "LAT.1000 RUN FAILED"; exit 1; }
  date

  echo
  echo "=================================================================="
  echo " (4) python checks"
  echo "=================================================================="
  cd "${BINDIR}" || exit 1
  echo "---- cold: regression vs ColdConfig.gevp.h5 + set1 == set0 + effective masses"
  python3 ${CHECK} ColdConfig.mom.h5 ColdConfig.gevp.h5 --sets-identical
  echo "---- lat.1000: regression vs gevp.1000.h5 + effective masses"
  python3 ${CHECK} gevp_mom.1000.h5 gevp.1000.h5
  echo "---- C++ built-in checks (grep)"
  grep -h -E "SELF-CHECK|max rel/max|expect 0\)|pairs done in|wrote " "${LOG}" 2>/dev/null | tail -n 40

  echo
  echo "=================================================================="
  echo " chunk 2 (two-baryon P=0 sink) run finished"
  date
  echo "=================================================================="
} 2>&1 | tee "${LOG}"
