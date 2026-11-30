#!/bin/bash
# validate_bvar_32c_B_rerun_flux_claude.sh
# Step-B (contraction) RERUN for the 9 configs that failed in the 32c validation f3ncGPWY2LvT (2026-11-29): GPU out of
# memory ("hipMalloc failed for 8589934592", "HSA_STATUS_ERROR_OUT_OF_RESOURCES ... Available Free mem : 6 MB") when all
# 12 contractions ran at once in the 8-node job; the 3 that survived (m0.1/m0.3/m0.4 smeared) took 11-12.5 min.
# Plan: grid_claude/bvar_32c_port_impl_plan_claude.md Sec. 7. ONE node:
#   phase 1: m0p0100 point traj 400 ALONE (does one 32c contraction fit one GPU?);
#   phase 2: the other 8 FOUR AT A TIME on the node (= production: 4 slots per node); rerun 2 (2026-11-30): mpibind off
#            in the contraction driver (all tasks were on gpus 3); phase 1 self-skips if its output exists; binding printed
#            (BINDVERBOSE=1) and rocm-smi VRAM snapshots every 60 s into val32cB_vram_claude.log.
# The dumps exist (step A passed); outputs are the production files (self-skip later). Claude does NOT submit.
#
# Submit yourself (on tuolumne, from this directory):
#   flux batch validate_bvar_32c_B_rerun_flux_claude.sh
#FLUX: -t 120m
#FLUX: --output=validate_bvar_32c_B_rerun_{{id}}.out
#FLUX: -q pbatch
#FLUX: -N 1
#FLUX: -n 4
#FLUX: -g 1
#FLUX: --exclusive

set -u

date
hostname
HERE=${BVAR32C_DIR:-$(pwd)}
if [ ! -f "${HERE}/run_bvar_mom_contract_32c_flux_claude.sh" ]; then
    echo "ERROR: ${HERE}/run_bvar_mom_contract_32c_flux_claude.sh not found -- submit from run_bvar_32c or set BVAR32C_DIR" >&2
    exit 1
fi
echo "driver dir = ${HERE}"
flux resource list

# VRAM snapshots in the background (read-only monitoring; ends with the job)
( while true; do
      date
      # ORIGINAL: rocm-smi --showmeminfo vram 2>&1 | grep -i "vram total\|used"   (matched nothing on tuolumne)
      rocm-smi --showmeminfo vram 2>&1 | tail -20
      sleep 60
  done ) > "${HERE}/val32cB_vram_claude.log" 2>&1 &

echo "=== phase 1: m0p0100 point traj 400 alone  $(date)"
ENS=m0p0100 SRC=point CLIST=400 NSLOTS=1 MEMCHECK=1 BINDVERBOSE=1 \
    bash "${HERE}/run_bvar_mom_contract_32c_flux_claude.sh" > "${HERE}/val32cB_m0p0100_point_claude.log" 2>&1
grep -h "FAILED\|SKIP" "${HERE}/val32cB_m0p0100_point_claude.log"

echo "=== phase 2: 8 configs, 4 at a time  $(date)"
n=0
pids=""
for job in "m0p0100 smeared 400" "m0p0500 point 400" "m0p0500 smeared 400" "m0p1000 point 2000" \
           "m0p2000 point 2000" "m0p2000 smeared 2000" "m0p3000 point 2000" "m0p4000 point 2000"; do
    set -- ${job}
    ENS=$1 SRC=$2 CLIST=$3 NSLOTS=1 MEMCHECK=1 BINDVERBOSE=1 \
        bash "${HERE}/run_bvar_mom_contract_32c_flux_claude.sh" > "${HERE}/val32cB_$1_$2_claude.log" 2>&1 &
    pids="${pids} $!"
    n=$(( n + 1 ))
    if [ "${n}" -ge 4 ]; then
        wait -n
        n=$(( n - 1 ))
    fi
done
# wait for the contraction processes only (the VRAM monitor loop runs until the job ends)
wait ${pids}
echo "=== summary  $(date)"
grep -h "FAILED" "${HERE}"/val32cB_m0p*_claude.log
for f in /p/lustre5/matsumoto5/obs_bvar_3264_*_ss_mom/bvarmom.all.*.h5; do
    ls -l "${f}" | awk '{printf "output %s %.1f MB\n", $9, $5 / 1e6}'
done
echo "=== done  $(date)"
