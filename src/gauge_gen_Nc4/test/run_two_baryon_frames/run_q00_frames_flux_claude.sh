#!/bin/bash
# run_q00_frames_flux_claude.sh
# FLUX batch launcher (tuolumne / MI300A): dump the 8-corner q00 point-to-all propagators of an
# additional SOURCE FRAME (translated copy of the corner geometry, origin + {0, L/2}^3 on time slice t)
# with point2all_prop_dumper_claude --origin x y z t. Plan two_baryon_irrep_ops_impl_plan_claude.md,
# Chunk 6 (more source points per config). Layout = the Sept. production / M5 re-dump: 8 nodes, 32 GCDs,
# --mpi 2.2.2.4 --split 1 1 1 4, smeared w=3 N=40 or point (w=0), ~60-80 s per config.
#
# Valence M5 = sea M5 (grid_claude/sungwoo_xml_params_claude.txt): 1.8 at b10p865 / b11p045, else 1.5.
# Config list: the frame-0 dump set of the ensemble (CLIST overrides).
# Output: /p/lustre5/matsumoto5/two_baryon_2448_<ens>[_point]_o<x>_<y>_<z>_<t>/<cfg>.<idx>.prop.lime
# Skip-if-exists; the binary writes <out>.inprogress and renames on success and stops cleanly before
# the wall (PROP_DEADLINE_EPOCH / PROP_TPT_SECONDS). Resubmit to continue.
#
# ONE ENSEMBLE x ONE SOURCE TYPE x ONE FRAME PER JOB. Claude does NOT submit. Needs the dumper rebuilt
# with --origin (2026-12-16):
#   cd ${ROOT}/Grid_sdm_build && source ${ROOT}/env.sh
#   GRID=${ROOT}/build ./compile_two_baryon_claude.sh point2all_prop_dumper_claude.cc
# m0.3 pilot (user 2026-12-16): time frame (0,0,0,24) and spatial frame (6,6,6,0), both source types:
#   flux batch --env=ENS=m0p3000 --env=SRC=smeared --env=ORIGIN="0 0 0 24" run_q00_frames_flux_claude.sh
#   flux batch --env=ENS=m0p3000 --env=SRC=point   --env=ORIGIN="0 0 0 24" run_q00_frames_flux_claude.sh
#   flux batch --env=ENS=m0p3000 --env=SRC=smeared --env=ORIGIN="6 6 6 0"  run_q00_frames_flux_claude.sh
#   flux batch --env=ENS=m0p3000 --env=SRC=point   --env=ORIGIN="6 6 6 0"  run_q00_frames_flux_claude.sh
#FLUX: -t 240m
#FLUX: --output=q00_frames_{{id}}.out
#FLUX: -q pbatch
#FLUX: -N 8
#FLUX: -n 32
#FLUX: -g 1
#FLUX: --exclusive

set -u

date; hostname
export FASTLOAD_VERBOSE=1
export SPINDLE_FLUXOPT=off
export HDF5_USE_FILE_LOCKING=FALSE

ROOT=/usr/workspace/lsd/matsumoto5/su4_32c
source ${ROOT}/env.sh
APP=${ROOT}/Grid_sdm_build/src/gauge_gen_Nc4/bin/point2all_prop_dumper_claude

# ---------------- ensemble (ENS required) ----------------
ENS=${ENS:-none}
case "${ENS}" in
    *m0p1*|*10p865*)  betastr=10p865; massstr=0p1000; mass=0.1000; M5=1.8 ;;
    *m0p2*|*10p990*)  betastr=10p990; massstr=0p2000; mass=0.2000; M5=1.5 ;;
    *m0p3*|*11p035*)  betastr=11p035; massstr=0p3000; mass=0.3000; M5=1.5 ;;
    *m0p4*|*11p045*)  betastr=11p045; massstr=0p4000; mass=0.4000; M5=1.8 ;;
    *) echo "ERROR: ENS='${ENS}' not one of m0p1000/m0p2000/m0p3000/m0p4000 (pass --env=ENS=...)" >&2; exit 1 ;;
esac
cfgfilename=conf_nc4nf1_2448_b${betastr}_m${massstr}
LUSTRE=/p/lustre5/matsumoto5
CFGPATH=${LUSTRE}/conf_nc4nf1_2448/${cfgfilename}

SRC=${SRC:-none}
case "${SRC}" in
    smeared) TAG="";       W=3.0; NIT=40 ;;
    point)   TAG="_point"; W=0;   NIT=0  ;;
    *) echo "ERROR: SRC='${SRC}': smeared | point (pass --env=SRC=...)" >&2; exit 1 ;;
esac

ORIGIN=${ORIGIN:-none}
set -- ${ORIGIN}
[ $# -eq 4 ] || { echo "ERROR: ORIGIN='${ORIGIN}' must be 4 integers 'x y z t' (pass --env=ORIGIN=...)" >&2; exit 1; }
OX=$1
OY=$2
OZ=$3
OT=$4
if [ "${OX}" = "0" ] && [ "${OY}" = "0" ] && [ "${OZ}" = "0" ] && [ "${OT}" = "0" ]; then
    echo "ERROR: ORIGIN 0 0 0 0 is the existing frame-0 set (two_baryon_2448_<ens>[_point]/)" >&2
    exit 1
fi
FTAG="o${OX}_${OY}_${OZ}_${OT}"

BASEDIR=${LUSTRE}/two_baryon_2448_b${betastr}_m${massstr}${TAG}            # frame 0 (config list)
OUTDIR=${OUTDIR:-${LUSTRE}/two_baryon_2448_b${betastr}_m${massstr}${TAG}_${FTAG}}

# ---------------- lattice / decomposition (Sept. production) ----------------
LATT="24.24.24.48"
MPIGRID="2.2.2.4"
SPLIT="1 1 1 4"
OPTIONS="--decomposition --comms-concurrent --comms-overlap --shm 2048 --shm-mpi 1"
PARAMS_GRID="--grid ${LATT} --mpi ${MPIGRID} --threads 8 --accelerator-threads 8 ${OPTIONS}"

TLIMIT_MIN=${TLIMIT_MIN:-240}            # keep equal to the #FLUX -t (or the -t you pass)
export PROP_DEADLINE_EPOCH=$(( $(date +%s) + TLIMIT_MIN * 60 - 300 ))
export PROP_TPT_SECONDS=${PROP_TPT_SECONDS:-150}

[ -x "${APP}" ] || { echo "ERROR: binary not executable: ${APP}" >&2; exit 1; }
mkdir -p "${OUTDIR}"

if [ -z "${CLIST:-}" ]; then
    CLIST=$(ls "${BASEDIR}"/${cfgfilename}.*.prop.lime 2>/dev/null | sed -e 's/.*\.\([0-9]*\)\.prop\.lime$/\1/' | sort -n | tr '\n' ' ')
fi
[ -n "${CLIST// /}" ] || { echo "ERROR: empty config list (no CLIST and nothing in ${BASEDIR})" >&2; exit 1; }

echo "--start " "$(date)" "$(date +%s)"
echo "ensemble=${cfgfilename}  M5=${M5}  mass=${mass}  SRC=${SRC} (w=${W} N=${NIT})  origin=(${OX},${OY},${OZ},${OT})"
echo "outdir=${OUTDIR}"
echo "configs ($(echo ${CLIST} | wc -w)): ${CLIST}"

nwritten=0
for i in ${CLIST}; do
    cfg="${CFGPATH}/${cfgfilename}_lat.${i}"
    out="${OUTDIR}/${cfgfilename}.${i}.prop.lime"
    log="${OUTDIR}/${cfgfilename}.${i}.log"
    if [ ! -f "${cfg}" ]; then echo "  WARN no config, skip ${i}: ${cfg}"; continue; fi
    if [ -s "${out}" ];   then echo "  SKIP (exists): ${out}"; continue; fi
    if [ $(( $(date +%s) + PROP_TPT_SECONDS )) -gt ${PROP_DEADLINE_EPOCH} ]; then
        echo "  wall reached: stop before config ${i} (resubmit to continue)"
        break
    fi
    echo "==== config ${i} -> ${out} ===="
    # positional: <config> <M5> <mass> <outfile>
    flux run -N 8 -n 32 -g 1 \
        "${APP}" "${cfg}" "${M5}" "${mass}" "${out}" \
        --split ${SPLIT} --width ${W} --niter ${NIT} --origin ${OX} ${OY} ${OZ} ${OT} ${PARAMS_GRID} > "${log}" 2>&1
    if [ -s "${out}" ]; then
        m5w=$(grep -a -m1 -o '<M5>[^<]*' "${out}" | head -1 | cut -c5-)
        nrec=$(grep -a -c '<srcIndex>' "${out}")
        org=$(grep -a -m1 -o 'source frame origin = ([^)]*)' "${log}" | head -1)
        echo "  wrote ${out}  M5=${m5w}  records=${nrec}  ${org}"
        nwritten=$(( nwritten + 1 ))
        # guard (2026-12-16 incident: a stale binary ignored --origin and re-solved frame 0): the dumper must
        # report the requested origin, else stop the job before more configs are wasted
        if [ "${org}" != "source frame origin = (${OX},${OY},${OZ},${OT})" ]; then
            echo "ERROR: dumper reports '${org}', expected origin (${OX},${OY},${OZ},${OT}): stale binary? Rebuild; job stopped." >&2
            echo "ERROR: wrong-origin file ${out} must be moved aside (mv -n) before resubmitting." >&2
            exit 1
        fi
    else
        echo "  FAILED / not written: config ${i} (see ${log})"
    fi
done

echo "written this job: ${nwritten}"
echo "dir now: $(ls "${OUTDIR}"/${cfgfilename}.*.prop.lime 2>/dev/null | wc -l) prop.lime files"
echo "--end " "$(date)" "$(date +%s)"
