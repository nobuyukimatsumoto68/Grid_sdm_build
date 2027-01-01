#!/bin/bash
# submit_lowmode_tuolumne_claude.sh
# FLUX job for tuolumne: zero-mode solver (propagator_lowmode_claude, Arnoldi on the domain-wall propagator S) on the configurations of a
# list ("<gauge file> <output h5>" per line). One node, 4 independent single-GPU processes, each taking every 4th line. Finished configs are
# skipped: resubmit to continue. No configuration is started when the time left is shorter than the longest one so far.
# The USER submits:
#   LIST=<list file> flux batch -q pdebug -t 60m submit_lowmode_tuolumne_claude.sh
#   LIST=<list file> NMAX=1 flux batch -q pdebug -t 30m submit_lowmode_tuolumne_claude.sh        # test: one config per GPU
# Build (once, in a TUOLUMNE login shell; on other machines hipcc does not exist):
#   source /usr/workspace/lsd/matsumoto5/su4_32c/env.sh ; which hipcc
#   make -C ../../src/gauge_gen_Nc4 -f Makefile_claude propagator_lowmode_claude
# Env: LIST, NMAX (configs per GPU, 0 = all), GRIDSIZE (24.24.24.8), MASS (0.01, sea and valence), M5 (1.5), NSTOP NK NM (8 16 32), MAXIT (6),
#      MIXED (0 = double CG, 1 = mixed-precision CG; same solver tolerance)
#FLUX: -N 1
#FLUX: --exclusive
#FLUX: --output=lowmode_{{id}}.out

set -u

LIST=${LIST:?LIST=<list file>}
NMAX=${NMAX:-0}
BIN=${BIN:-/usr/workspace/lsd/matsumoto5/su4_32c/Grid_sdm_build/src/gauge_gen_Nc4/propagator_lowmode_claude}
GRIDSIZE=${GRIDSIZE:-24.24.24.8}
MASS=${MASS:-0.01}
M5=${M5:-1.5}
NSTOP=${NSTOP:-8}
NK=${NK:-16}
NM=${NM:-32}
MAXIT=${MAXIT:-6}
MIXED=${MIXED:-0}
NGPU=4

date
hostname
export FASTLOAD_VERBOSE=1
export SPINDLE_FLUXOPT=off
export HDF5_USE_FILE_LOCKING=FALSE
if [ -z "${NOENV:-}" ]; then
    source /usr/workspace/lsd/matsumoto5/su4_32c/env.sh
fi
if [ ! -x "${BIN}" ]; then
    echo "ERROR: binary not found: ${BIN}" >&2
    exit 1
fi
LEFT=$(flux job timeleft 2>/dev/null)
case "${LEFT}" in ''|*[!0-9.]*) LEFT=0 ;; esac
LEFT=${LEFT%.*}
END=0
if [ "${LEFT}" -gt 0 ]; then
    END=$(( $(date +%s) + LEFT - 60 ))
fi
STAMP=$(date +%Y%m%d_%H%M%S)

worker() {
    local p=$1
    local n=0
    local line=-1
    local longest=0
    while read -r cfg h5 <&3; do
        line=$((line + 1))
        if [ $((line % NGPU)) -ne "${p}" ] || [ -f "${h5}" ]; then
            continue
        fi
        if [ "${NMAX}" -gt 0 ] && [ "${n}" -ge "${NMAX}" ]; then
            break
        fi
        if [ "${END}" -gt 0 ] && [ $(( $(date +%s) + longest )) -gt "${END}" ]; then
            echo "GPU ${p}: not enough time left, stopping before $(basename "${cfg}")"
            break
        fi
        n=$((n + 1))
        mkdir -p "$(dirname "${h5}")/logs"
        local log=$(dirname "${h5}")/logs/$(basename "${h5}" .h5)_${STAMP}.log
        local t0=$(date +%s)
        if flux run -N 1 -n 1 -g 1 "${BIN}" --config "${cfg}" --out "${h5}" --mv "${MASS}" --msea "${MASS}" --M5 "${M5}" --Ls 16 \
            --nstop "${NSTOP}" --nk "${NK}" --nm "${NM}" --eresid 1e-6 --maxit "${MAXIT}" --inner_tol 1e-8 --mixed "${MIXED}" \
            --grid "${GRIDSIZE}" --mpi 1.1.1.1 --threads 8 --accelerator-threads 8 --debug-mem --shm 2048 > "${log}" 2>&1; then
            local dt=$(( $(date +%s) - t0 ))
            if [ "${dt}" -gt "${longest}" ]; then
                longest=${dt}
            fi
            echo "GPU ${p}: done $(basename "${cfg}") in ${dt} s"
        else
            echo "GPU ${p}: FAILED $(basename "${cfg}"), see ${log}"
        fi
    done 3< "${LIST}"
}

for ((p = 0; p < NGPU; p++)); do
    worker "${p}" &
done
wait
echo "finished: $(while read -r cfg h5; do [ -f "${h5}" ] && echo x; done < "${LIST}" | wc -l) of $(wc -l < "${LIST}") configs"
date
