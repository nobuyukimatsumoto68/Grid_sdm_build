#!/bin/bash
# submit_lowmode_dane_claude.sh
# SLURM job for dane: zero-mode solver (propagator_lowmode_claude, Arnoldi on the domain-wall propagator S) on the configurations of a list
# ("<gauge file> <output h5>" per line), one after the other, 8 ranks x 14 threads. Finished configs are skipped: resubmit to continue.
# The USER submits:
#   sbatch -A latticgc -p pdebug -t 60 submit_lowmode_dane_claude.sh <list file> 1              # timing test: one config
#   for p in 0 1 2 3 4; do sbatch -A latticgc -p pbatch -t 120 submit_lowmode_dane_claude.sh <list file> 0 $p 5; done
# arguments: list file, number of configs (0 = all), part and number of parts (several jobs share one list without overlap)
# Build (once, on dane):
#   GRID=/usr/workspace/lsd/matsumoto5/su4_32c/build_dane ./compile_two_baryon_claude.sh propagator_lowmode_claude.cc
# Env: GRIDSIZE (24.24.24.8), MASS (0.01, sea and valence), M5 (1.5), NSTOP NK NM (8 16 32), MAXIT (6)
#SBATCH -J lowmode
#SBATCH -N 1
#SBATCH --exclusive
#SBATCH -o lowmode_%j.out

set -u

LIST=${1:?list file}
NMAX=${2:-0}
PART=${3:-0}
NPARTS=${4:-1}
BIN=${BIN:-/usr/workspace/lsd/matsumoto5/su4_32c/Grid_sdm_build/src/gauge_gen_Nc4/bin/propagator_lowmode_claude}
GRIDSIZE=${GRIDSIZE:-24.24.24.8}
MASS=${MASS:-0.01}
M5=${M5:-1.5}
NSTOP=${NSTOP:-8}
NK=${NK:-16}
NM=${NM:-32}
MAXIT=${MAXIT:-6}

if [ -z "${NOMODULES:-}" ]; then
    module load clang/14.0.6-magic mvapich2/2.3.7
fi
if [ ! -x "${BIN}" ]; then
    echo "ERROR: binary not found: ${BIN}" >&2
    exit 1
fi
export OMP_NUM_THREADS=14
export HDF5_USE_FILE_LOCKING=FALSE
date
hostname
n=0
line=-1
while read -r cfg h5 <&3; do
    line=$((line + 1))
    if [ $((line % NPARTS)) -ne "${PART}" ]; then
        continue
    fi
    if [ -f "${h5}" ]; then
        echo "have ${h5}"
        continue
    fi
    if [ "${NMAX}" -gt 0 ] && [ "${n}" -ge "${NMAX}" ]; then
        break
    fi
    n=$((n + 1))
    mkdir -p "$(dirname "${h5}")/logs"
    log=$(dirname "${h5}")/logs/$(basename "${h5}" .h5)_${SLURM_JOB_ID}.log
    t0=$(date +%s)
    srun --mpi=pmi2 -N 1 -n 8 -c 14 --cpu-bind=cores "${BIN}" --config "${cfg}" --out "${h5}" --mv "${MASS}" --msea "${MASS}" --M5 "${M5}" --Ls 16 \
        --nstop "${NSTOP}" --nk "${NK}" --nm "${NM}" --eresid 1e-6 --maxit "${MAXIT}" --inner_tol 1e-8 \
        --grid "${GRIDSIZE}" --mpi 2.2.2.1 --threads 14 > "${log}" 2>&1 || { echo "FAILED: ${cfg}, see ${log}"; continue; }
    echo "done $(basename "${cfg}")  $(( $(date +%s) - t0 )) s"
    grep -E "CHECK S|IRA Nconv|PROP s" "${log}" | sed 's/^Grid : Message : [0-9.]* s : //'
done 3< "${LIST}"
date
