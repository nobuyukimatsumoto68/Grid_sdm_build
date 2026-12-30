#!/bin/bash
# run_flow_polyakov_dane_claude.sh
# Step 3 of 3 on DANE (CPU, SLURM): submit flow_polyakov_claude, one 1-node job (or a chain) per stream. The USER runs this on a dane login
# node, from this directory. dane does not mount /p/lustre5: selection and retrieval must have used the lustre1 paths, on oslic:
#   export FLOW_CONF=/p/lustre1/matsumoto5/conf_finiteT_claude FLOW_OUT=/p/lustre1/matsumoto5/flow_finiteT_claude
#   python3 select_flow_configs_claude.py  ;  bash retrieve_flow_configs_claude.sh
# Build (once, on dane; the binary goes to src/gauge_gen_Nc4/bin/, separate from an in-place tuolumne build):
# after the CPU build of the current Grid, su4_32c/build_dane, exists:
#   module load clang/14.0.6-magic mvapich2/2.3.7
#   cd /usr/workspace/lsd/matsumoto5/su4_32c/Grid_sdm_build
#   GRID=/usr/workspace/lsd/matsumoto5/su4_32c/build_dane ./compile_two_baryon_claude.sh flow_polyakov_claude.cc
# Usage:
#   DRYRUN=1 bash run_flow_polyakov_dane_claude.sh
#   ONLY=conf_nc4nf1_248_b10p80_m0p0100 NMAX=4 PART=pdebug WALLMIN=60 bash run_flow_polyakov_dane_claude.sh             # 8 ranks x 14 threads
#   ONLY=... NMAX=8 PART=pdebug WALLMIN=60 NPROC=8 RANKS=1 MPI=1.1.1.1 bash run_flow_polyakov_dane_claude.sh            # 8 x (1 rank x 14)
#   CHAIN=3 bash run_flow_polyakov_dane_claude.sh
# Standby jobs can be cancelled at any time: finished configs are kept, a rerun (or the next link of a CHAIN) does what is missing.
# A stream with an active job is skipped.

set -u

OUT=${FLOW_OUT:-/p/lustre1/matsumoto5/flow_finiteT_claude}
LISTS=${FLOW_LISTS:-${OUT}/lists}
ACCOUNT=${ACCOUNT:-latticgc}
PART=${PART:-pbatch}
WALLMIN=${WALLMIN:-240}
ONLY=${ONLY:-}              # exact stream name
NMAX=${NMAX:-0}             # 0 = all
CHAIN=${CHAIN:-1}           # number of consecutive jobs per stream
NPROC=${NPROC:-1}           # independent processes per node, each with its own list
RANKS=${RANKS:-8}           # MPI ranks per process
MPI=${MPI:-2.2.2.1}
THREADS=${THREADS:-14}
DRYRUN=${DRYRUN:-0}
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
script=${here}/submit_flow_polyakov_dane_claude.sh
stamp=$(date +%Y%m%d_%H%M%S)

if [ ! -d "${LISTS}/flow" ]; then
    echo "no lists in ${LISTS}: run select_flow_configs_claude.py first (with the lustre1 paths)" >&2
    exit 1
fi
if [ $((NPROC * RANKS * THREADS)) -gt 112 ]; then
    echo "NPROC x RANKS x THREADS = $((NPROC * RANKS * THREADS)) exceeds 112 cores" >&2
    exit 1
fi

for f in "${LISTS}"/flow/*.txt; do
    stream=$(basename "${f}" .txt)
    if [ -n "${ONLY}" ] && [ "${ONLY}" != "${stream}" ]; then
        continue
    fi
    # hot lattices: t = 0 ... 2.0 (sqrt(8t) < Nt/2); T=0: t = 0 ... 4.0 to pass t^2 E = 0.42
    case "${stream}" in
        conf_nc4nf1_248_*)  grid=24.24.24.8;  steps=100; tpt=120; minsize=113246208 ;;
        conf_nc4nf1_2448_*) grid=24.24.24.48; steps=200; tpt=600; minsize=679477248 ;;
        *) echo "unknown stream ${stream}" >&2; exit 1 ;;
    esac
    total=0
    missing=0
    todo=()
    while read -r cfg h5; do
        total=$((total + 1))
        if [ -f "${h5}" ]; then
            continue
        fi
        if [ ! -f "${cfg}" ] || [ "$(stat -c %s "${cfg}")" -lt "${minsize}" ]; then
            missing=$((missing + 1))
            continue
        fi
        todo+=("${cfg} ${h5}")
    done < "${f}"
    if [ "${NMAX}" -gt 0 ] && [ ${#todo[@]} -gt "${NMAX}" ]; then
        todo=("${todo[@]:0:${NMAX}}")
    fi
    echo "${stream}: ${total} selected, ${missing} not on disk, ${#todo[@]} to run"
    if [ ${#todo[@]} -eq 0 ] || [ "${DRYRUN}" = "1" ]; then
        continue
    fi
    job=flowpol_${stream}
    if [ -n "$(squeue -h -u "${USER}" -n "${job}" -o %i 2>/dev/null)" ]; then
        echo "   job ${job} is already active: skipped"
        continue
    fi
    jobdir=${OUT}/jobs/${stream}_${stamp}
    mkdir -p "${jobdir}"
    for ((p = 0; p < NPROC; p++)); do
        for ((i = p; i < ${#todo[@]}; i += NPROC)); do
            echo "${todo[$i]}"
        done > "${jobdir}/list_p${p}.txt"
    done
    prev=""
    for ((k = 1; k <= CHAIN; k++)); do
        dep=()
        if [ -n "${prev}" ]; then
            dep=(--dependency=afterany:"${prev}")
        fi
        prev=$(sbatch --parsable -A "${ACCOUNT}" -p "${PART}" -N 1 --exclusive -t "${WALLMIN}" -J "${job}" \
               -o "${jobdir}/slurm_%j.out" "${dep[@]}" \
               --export=ALL,JOBDIR="${jobdir}",LATT="${grid}",NPROC="${NPROC}",RANKS="${RANKS}",MPI="${MPI}",THREADS="${THREADS}",WALLMIN="${WALLMIN}",FLOW_STEPS="${steps}",FLOW_STEP_SIZE=0.02,FLOW_MEAS=10,FLOW_TPT_SECONDS="${tpt}" \
               "${script}") || { echo "sbatch failed for ${job}" >&2; exit 1; }
        echo "   job ${prev} (${k}/${CHAIN})  ${jobdir}"
    done
done
