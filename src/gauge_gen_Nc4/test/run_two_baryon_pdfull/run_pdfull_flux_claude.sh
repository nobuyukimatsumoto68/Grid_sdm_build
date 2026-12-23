#!/bin/bash
# run_pdfull_flux_claude.sh
# FLUX batch launcher (tuolumne / MI300A), 4 NODES: FULL-SPIN (all 16 Pauli-Dirac blocks) point-to-all propagators at the
# 8 corners {0, L/2}^3, t = 0 (frame 0), for the two-baryon spin channels (S=0 BB first). Plan:
# two_baryon_spin_channels_impl_plan_claude.md (user decisions 2026-12-17/19/21).
#
# Copy of test/run_bvar_dumper_heavy_point/run_bvar_dumper_heavy_point_flux_claude.sh (left untouched) with:
#   - 4 nodes / 16 GCDs (user 2026-12-21: 8-node jobs starve): --mpi 2.2.2.2 --split 1 1 1 2 -> nrhs = 8 | 16,
#     2 split-grid batches per corner (the 8-node layout 2.2.2.4 / 1 1 1 4 also had nrhs = 8)
#   - NSRC = 8 corners (128 records/config, ~10.9 GB), block (0,0) = the q00 dumper's record
#   - ENS and SRC REQUIRED; default OUTDIR = two_baryon_pdfull_2448_<ens>[_point] (never the bvar_2448_* dirs, which
#     hold nsrc=1 files of the same name)
#   - config range knobs CONF_MIN / CONF_MAX (or CLIST) to split an ensemble into ~4 h jobs
# 8-node timing (pdebug f3sNWzQhG6wR, m0.3 cfg 1000 point): 159 s/config -> 4 nodes ~320 s/config.
#
# Self-skips configs whose final .pdfull.lime exists (never rm/overwrite); atomic .inprogress -> rename in the binary;
# graceful wall blocker (shell + in-binary PROP_DEADLINE_EPOCH). Claude does NOT submit.
#
# Binary: ${ROOT}/Grid_sdm_build/src/gauge_gen_Nc4/bin/point2all_prop_dumper_full_claude (already built on tuo).
# From this directory:
#   VALIDATION (4-node layout, one config):
#     flux batch -q pdebug -t 20m --env=ENS=m0p3000 --env=SRC=point --env=CLIST=1080 run_pdfull_flux_claude.sh
#   PRODUCTION m0.3 (88 cfgs 1000..7960 step 80) in halves of 44 cfgs (~3.9 h each):
#     flux batch --env=ENS=m0p3000 --env=SRC=point   --env=CONF_MAX=4440 run_pdfull_flux_claude.sh
#     flux batch --env=ENS=m0p3000 --env=SRC=point   --env=CONF_MIN=4520 run_pdfull_flux_claude.sh
#     flux batch --env=ENS=m0p3000 --env=SRC=smeared --env=CONF_MAX=4440 run_pdfull_flux_claude.sh
#     flux batch --env=ENS=m0p3000 --env=SRC=smeared --env=CONF_MIN=4520 run_pdfull_flux_claude.sh
#   (resubmit the same line to continue after the wall)
#   CHAINS (2026-12-22, fewer jobs): SRC=both does point then smeared in one job; submit K links tied with
#   --dependency=afterany (each link skips finished configs), e.g. near frame m0.3 in 4 links:
#     J=$(flux batch --env=ENS=m0p3000 --env=SRC=both --env=ORIGIN="6 0 0 0" run_pdfull_flux_claude.sh)
#     J=$(flux batch --dependency=afterany:$J --env=ENS=m0p3000 --env=SRC=both --env=ORIGIN="6 0 0 0" run_pdfull_flux_claude.sh)
#   ALWAYS add --job-name=pdfull_<ens>_<frame> (frame o6_0_0_0, or o0_0_0_0 for frame 0) to hand-submitted links:
#   topup_pdfull_claude.sh detects active chains by that name and refuses to top up while any generic-name job runs.
#   NEAR-POINT FRAME (2026-12-22, after the dumper rebuild with --origin): add --env=ORIGIN="6 0 0 0"
#     -> out two_baryon_pdfull_2448_<ens>[_point]_o6_0_0_0/
#FLUX: -t 240m
#FLUX: --output=pdfull_{{id}}.out
#FLUX: -q pbatch
#FLUX: -N 4
#FLUX: -n 16
#FLUX: -g 1
#FLUX: --exclusive

set -u

date
hostname
export FASTLOAD_VERBOSE=1
export SPINDLE_FLUXOPT=off

ROOT=/usr/workspace/lsd/matsumoto5/su4_32c
source ${ROOT}/env.sh
APP=${ROOT}/Grid_sdm_build/src/gauge_gen_Nc4/bin/point2all_prop_dumper_full_claude

# ---------------- ensemble (REQUIRED, one per job); valence M5 = sea M5 ----------------
ENS=${ENS:-none}
case "${ENS}" in
    *m0p1*|*10p865*)  betastr=10p865; massstr=0p1000; mass=0.1000; CMIN_DEF=1000; CMAX_DEF=4640; CSTRIDE_DEF=40; M5=1.8 ;;
    *m0p2*|*10p990*)  betastr=10p990; massstr=0p2000; mass=0.2000; CMIN_DEF=1000; CMAX_DEF=4680; CSTRIDE_DEF=40; M5=1.5 ;;
    *m0p3*|*11p035*)  betastr=11p035; massstr=0p3000; mass=0.3000; CMIN_DEF=1000; CMAX_DEF=7960; CSTRIDE_DEF=80; M5=1.5 ;;
    *m0p4*|*11p045*)  betastr=11p045; massstr=0p4000; mass=0.4000; CMIN_DEF=1000; CMAX_DEF=9960; CSTRIDE_DEF=80; M5=1.8 ;;
    *) echo "ERROR: ENS='${ENS}' not one of m0p1000/m0p2000/m0p3000/m0p4000 (pass --env=ENS=...)" >&2; exit 1 ;;
esac
cfgfilename=conf_nc4nf1_2448_b${betastr}_m${massstr}
CFGPATH=${CFGPATH:-/p/lustre5/matsumoto5/conf_nc4nf1_2448/${cfgfilename}}

# ---------------- source type (REQUIRED): smeared (= q00 production w3/N40) or point ----------------
# SRC=both (2026-12-22, fewer jobs): point then smeared in ONE job, each into its own out dir.
SRC=${SRC:-none}
case "${SRC}" in
    smeared) SRCLIST="smeared" ;;
    point)   SRCLIST="point" ;;
    both)    SRCLIST="point smeared" ;;
    *) echo "ERROR: SRC='${SRC}': smeared | point | both (pass --env=SRC=...)" >&2; exit 1 ;;
esac
if [ "${SRC}" = "both" ] && [ -n "${OUTDIR:-}" ]; then
    echo "ERROR: OUTDIR override needs a single SRC" >&2
    exit 1
fi
NSRC=${NSRC:-8}

# Source frame (2026-12-22, near points): ORIGIN="x y z t" -> --origin x y z t, out dir suffix _o<x>_<y>_<z>_<t>.
# Unset / empty = frame 0 (no --origin, original out dir). Needs the dumper rebuilt with --origin (2026-12-22).
ORIGIN=${ORIGIN:-}
FSUF=""
OARGS=""
if [ -n "${ORIGIN}" ]; then
    set -- ${ORIGIN}
    [ $# -eq 4 ] || { echo "ERROR: ORIGIN='${ORIGIN}' must be 4 integers 'x y z t'" >&2; exit 1; }
    OX=$1
    OY=$2
    OZ=$3
    OT=$4
    FSUF="_o${OX}_${OY}_${OZ}_${OT}"
    OARGS="--origin ${OX} ${OY} ${OZ} ${OT}"
fi


# ---------------- config set (= the q00 frame-0 dump configs) ----------------
CONF_MIN=${CONF_MIN:-${CMIN_DEF}}
CONF_MAX=${CONF_MAX:-${CMAX_DEF}}
CONF_STRIDE=${CONF_STRIDE:-${CSTRIDE_DEF}}
if [ -z "${CLIST:-}" ]; then
    CLIST=""
    i=${CONF_MIN}
    while [ "${i}" -le "${CONF_MAX}" ]; do
        CLIST="${CLIST} ${i}"
        i=$(( i + CONF_STRIDE ))
    done
fi

# ---------------- decomposition: 4 nodes x 4 GCDs, nrhs = prod(mpi/split) = 8 ----------------
NNODES=4
LATT="24.24.24.48"
MPIGRID="2.2.2.2"
SPLIT="1 1 1 2"
OPTIONS="--decomposition --comms-concurrent --comms-overlap --debug-mem --shm 2048 --shm-mpi 1"

if [ ! -x "${APP}" ]; then
    echo "ERROR: binary not found/executable: ${APP} -- build on tuolumne first" >&2
    exit 1
fi
# Frame guard (lesson of the 2026-12-16 q00 pilot: a stale binary ignored --origin and wrote frame-0 data):
# with ORIGIN set, refuse to start unless the binary knows --origin.
if [ -n "${ORIGIN}" ]; then
    if ! strings "${APP}" | grep -q "source frame origin"; then
        echo "ERROR: ${APP} has no --origin support (rebuild point2all_prop_dumper_full_claude.cc, commit 410bae3+)" >&2
        exit 1
    fi
fi

echo "--start " "$(date)" "$(date +%s)"
echo "ensemble = ${cfgfilename}  (M5=${M5}, mass=${mass})   src=${SRCLIST}  nsrc=${NSRC}  origin=${ORIGIN:-0}  nodes=${NNODES} mpi=${MPIGRID} split=${SPLIT}"
echo "cfgdir   = ${CFGPATH}"
echo "configs  = ${CLIST}"

# ---------------- graceful wall blocker (shell + in-binary) ----------------
export PROP_TPT_SECONDS=${PROP_TPT_SECONDS:-400}
BLOCKER_OVERHEAD=${BLOCKER_OVERHEAD:-300}
TL0=$(flux job timeleft 2>/dev/null)
case "${TL0}" in ''|*[!0-9.]*) TL0=0 ;; esac
TL0=${TL0%.*}
if [ "${TL0}" -gt 0 ]; then
    export PROP_DEADLINE_EPOCH=$(( $(date +%s) + TL0 - BLOCKER_OVERHEAD ))
    echo "blocker: timeleft=${TL0}s -> PROP_DEADLINE_EPOCH=${PROP_DEADLINE_EPOCH} (tpt=${PROP_TPT_SECONDS}s)"
fi

STOPPED=0
for src in ${SRCLIST}; do
    case "${src}" in
        smeared) W=3.0; N=40; TAG="" ;;
        point)   W=0.0; N=0;  TAG="_point" ;;
    esac
    # OUTDIR=${OUTDIR:-/p/lustre5/matsumoto5/two_baryon_pdfull_2448_b${betastr}_m${massstr}${TAG}}
    ODIR=${OUTDIR:-/p/lustre5/matsumoto5/two_baryon_pdfull_2448_b${betastr}_m${massstr}${TAG}${FSUF}}
    mkdir -p "${ODIR}"
    PARAMS_GRID="--grid ${LATT} --mpi ${MPIGRID} --split ${SPLIT} --width ${W} --niter ${N} --nsrc ${NSRC} --threads 8 --accelerator-threads 8 ${OPTIONS}"
    PARAMS_GRID="${PARAMS_GRID} ${OARGS}"
    echo "==== source ${src}: W=${W} N=${N} outdir=${ODIR} ===="

    for i in ${CLIST}; do
        cfg="${CFGPATH}/${cfgfilename}_lat.${i}"
        outfile="${ODIR}/${cfgfilename}.${i}.pdfull.lime"
        log="${ODIR}/${cfgfilename}.${i}.pdfull.log"

        if [ ! -f "${cfg}" ]; then
            echo "WARNING: config not found, skipping: ${cfg}"
            continue
        fi
        if [ -s "${outfile}" ]; then
            echo "SKIP (exists): ${outfile}"
            continue
        fi

        TIMELEFT=$(flux job timeleft 2>/dev/null)
        case "${TIMELEFT}" in ''|*[!0-9.]*) TIMELEFT=0 ;; esac
        TIMELEFT=${TIMELEFT%.*}
        if [ "${TIMELEFT}" -gt 0 ] && [ "${TIMELEFT}" -lt $(( PROP_TPT_SECONDS + BLOCKER_OVERHEAD )) ]; then
            echo "blocker: timeleft=${TIMELEFT}s -> stopping before ${src} config ${i} (resubmit to continue)"
            STOPPED=1
            break
        fi

        echo "==== config ${i} -> ${outfile} ====" | tee "${log}"
        cstart=$(date +%s)
        # positional: <config> <M5> <mass> <outfile>
        flux run -N ${NNODES} --tasks-per-node=4 --verbose --exclusive \
            --setopt=mpibind=verbose:1 \
            "${APP}" "${cfg}" "${M5}" "${mass}" "${outfile}" ${PARAMS_GRID} \
            2>&1 | tee -a "${log}"
        cend=$(date +%s)
        echo "==== config ${i} done in $(( cend - cstart ))s ====" | tee -a "${log}"
        # frame guard: the log must report the requested origin
        if [ -n "${ORIGIN}" ]; then
            want="source frame origin = (${OX},${OY},${OZ},${OT})"
            if ! grep -qF "${want}" "${log}"; then
                echo "ERROR: ${log} lacks '${want}' -- wrong frame, stopping (inspect ${outfile})" >&2
                exit 1
            fi
        fi
    done
    [ "${STOPPED}" = "1" ] && break
done

echo "--end " "$(date)" "$(date +%s)"
