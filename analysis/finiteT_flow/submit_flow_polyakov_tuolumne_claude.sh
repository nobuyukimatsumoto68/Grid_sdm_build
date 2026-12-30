#!/bin/bash
# submit_flow_polyakov_tuolumne_claude.sh
# FLUX batch script, submitted by run_flow_polyakov_tuo_claude.sh (which sets JOBDIR LATT NPROC FLOW_*). NPROC independent single-rank
# flow_polyakov_claude processes on one node, 1 GPU each, no communication; process p reads JOBDIR/list_p<p>.txt. One h5 per config,
# finished ones are skipped, clean stop before the wall. Modeled on Grid/scripts/submit_wflow_q_h5_tuolumne_claude.sh.
#FLUX: -N 1
#FLUX: --exclusive

set -u

BIN=${BIN:-/usr/workspace/lsd/matsumoto5/su4_32c/Grid_sdm_build/src/gauge_gen_Nc4/flow_polyakov_claude}

date
hostname
export FASTLOAD_VERBOSE=1
export SPINDLE_FLUXOPT=off
export HDF5_USE_FILE_LOCKING=FALSE
source /usr/workspace/lsd/matsumoto5/su4_32c/env.sh

if [ ! -x "${BIN}" ]; then
    echo "ERROR: binary not found: ${BIN} (see the build line in run_flow_polyakov_tuo_claude.sh)" >&2
    exit 1
fi

BLOCKER_OVERHEAD=${BLOCKER_OVERHEAD:-120}
TIMELEFT=$(flux job timeleft 2>/dev/null)
case "${TIMELEFT}" in ''|*[!0-9.]*) TIMELEFT=0 ;; esac
TIMELEFT=${TIMELEFT%.*}
if [ "${TIMELEFT}" -gt 0 ]; then
    export FLOW_DEADLINE_EPOCH=$(( $(date +%s) + TIMELEFT - BLOCKER_OVERHEAD ))
    echo "timeleft=${TIMELEFT}s -> FLOW_DEADLINE_EPOCH=${FLOW_DEADLINE_EPOCH}"
fi

PARAMS="--grid ${LATT} --mpi 1.1.1.1 --threads 8 --accelerator-threads 8 --decomposition --debug-mem --shm 2048"
echo "--start $(date) $(date +%s)"
for ((p = 0; p < NPROC; p++)); do
    if [ ! -s "${JOBDIR}/list_p${p}.txt" ]; then
        continue
    fi
    flux run -N 1 -n 1 -g 1 --verbose "${BIN}" --list "${JOBDIR}/list_p${p}.txt" ${PARAMS} > "${JOBDIR}/log_p${p}_claude.log" 2>&1 &
done
wait
echo "--end $(date) $(date +%s)"
grep -h -c "# done" "${JOBDIR}"/log_p*_claude.log | awk '{ s += $1 } END { print "configs done:", s }'
