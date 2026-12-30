#!/bin/bash
# run_flow_polyakov_tuo_claude.sh
# Step 3 of 3: submit flow_polyakov_claude, one 1-node job per stream (4 single-rank processes, 1 GPU each). The USER runs this on a
# tuolumne login node, from this directory. Only configs that are on disk and have no output yet are put into a job, so a rerun does
# what is missing; a stream with an active job is skipped.
# Build first (once):
#   source /usr/workspace/lsd/matsumoto5/su4_32c/env.sh
#   make -C ../../src/gauge_gen_Nc4 -f Makefile_claude flow_polyakov_claude
# Then:
#   DRYRUN=1 bash run_flow_polyakov_tuo_claude.sh
#   ONLY=conf_nc4nf1_248_b10p80_m0p0100 NMAX=8 QUEUE=pdebug WALL=30m bash run_flow_polyakov_tuo_claude.sh    # test: 8 configs
#   bash run_flow_polyakov_tuo_claude.sh

set -u

BASE=/p/lustre5/matsumoto5
OUT=${FLOW_OUT:-${BASE}/flow_finiteT_claude}
LISTS=${FLOW_LISTS:-${OUT}/lists}
QUEUE=${QUEUE:-pbatch}
WALL=${WALL:-240m}
ONLY=${ONLY:-}              # exact stream name
NMAX=${NMAX:-0}             # 0 = all
DRYRUN=${DRYRUN:-0}
NPROC=4
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
script=${here}/submit_flow_polyakov_tuolumne_claude.sh
stamp=$(date +%Y%m%d_%H%M%S)

if [ ! -d "${LISTS}/flow" ]; then
    echo "no lists in ${LISTS}: run select_flow_configs_claude.py first" >&2
    exit 1
fi

for f in "${LISTS}"/flow/*.txt; do
    stream=$(basename "${f}" .txt)
    if [ -n "${ONLY}" ] && [ "${ONLY}" != "${stream}" ]; then
        continue
    fi
    # hot lattices: t = 0 ... 2.0 (sqrt(8t) < Nt/2); T=0: t = 0 ... 4.0 to pass t^2 E = 0.42
    case "${stream}" in
        conf_nc4nf1_248_*)  grid=24.24.24.8;  steps=100; tpt=150; minsize=113246208 ;;
        conf_nc4nf1_2448_*) grid=24.24.24.48; steps=200; tpt=700; minsize=679477248 ;;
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
    if flux jobs --filter=pending,running --no-header --format="{name}" 2>/dev/null | grep -qx "${job}"; then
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
    flux batch --job-name="${job}" -q "${QUEUE}" -t "${WALL}" --output="${jobdir}/flux_{{id}}.out" \
        --env=JOBDIR="${jobdir}" --env=LATT="${grid}" --env=NPROC="${NPROC}" \
        --env=FLOW_STEPS="${steps}" --env=FLOW_STEP_SIZE=0.02 --env=FLOW_MEAS=10 --env=FLOW_TPT_SECONDS="${tpt}" "${script}"
done
