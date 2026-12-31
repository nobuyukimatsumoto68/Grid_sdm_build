#!/bin/bash
# run_two_baryon_mom_flux_claude.sh
# FLUX batch launcher (tuolumne / MI300A) for the two-baryon P=0 + fixed-point sink contraction
# two_baryon_mom_contract_claude over the stored 8-corner q00 dumps (Chunk 3 of
# two_baryon_irrep_ops_impl_plan_claude.md; handoff: two_baryon_mom_production_handoff_claude.md).
# Pattern copied from test/run_bvar_mom_contract/run_bvar_mom_contract_flux_claude.sh: one config
# per invocation, single rank (--mpi 1.1.1.1, one GCD), NSLOTS configs fanned out concurrently.
#
# Per config:
#   - source set 0 = SMEARED dump  ${LUSTRE}/two_baryon_2448_<ens>/<cfg>.<idx>.prop.lime
#     source set 1 = POINT   dump  ${LUSTRE}/two_baryon_2448_<ens>_point/<cfg>.<idx>.prop.lime
#     (same set order as the old _ss production)
#   - sink kinds: 0 = point, then one per (w N) in SINKS (default 2.0 20 / 3.0 40 / 4.5 70),
#     gauge field ${CONFROOT}/<cfg>/<cfg>_lat.<idx> for the sink smearing
#   - all 28 source pairs, --check 4 (per-site Laplace self-check, printed as SELF-CHECK)
#   - output ${LUSTRE}/obs_twobaryon_mom_2448_<ens>/mom.<idx>.h5 (+ mom.<idx>.log)
#     SKIP if it exists (never rm/overwrite); written as <out>.inprogress.h5, renamed on success
#
# ONE ENSEMBLE PER JOB. Claude does NOT submit.
#
# Build first (ON tuolumne, after pulling the new files):
#   cd ${ROOT}/Grid_sdm_build && source ${ROOT}/env.sh
#   GRID=${ROOT}/build ./compile_two_baryon_claude.sh two_baryon_mom_contract_claude.cc
# Submit yourself (ENS is required):
#   (one-config pdebug validation DONE 2026-12-15 on m0.4 lat.1000 at M5 1.5 -- not needed again; binary unchanged)
#   m0.1 / m0.4 (after the M5 1.8 re-dump; afterok on BOTH re-dump jobs of the ensemble):
#   flux batch --env=ENS=m0p4000 --dependency=afterok:<smeared id> --dependency=afterok:<point id> run_two_baryon_mom_flux_claude.sh
#   flux batch --env=ENS=m0p3000 ... ; --env=ENS=m0p2000 ...
#   frames (after run_q00_frames_flux_claude.sh): flux batch --env=ENS=m0p3000 --env=FRAME=o0_0_0_24 run_two_baryon_mom_flux_claude.sh
#   cross-frame (frame 0 x frame (6,0,0,0)): flux batch --env=ENS=m0p3000 --env=FRAMEB=o6_0_0_0 run_two_baryon_mom_flux_claude.sh
#   RELATIVE-SEPARATION sink (Chunk 8, 2026-12-31): add --env=RELSEP=1 -> --relsep, out obs_twobaryon_rs_2448_<...>/
#   (never the mom dirs), default point sink only (SINKS empty unless given), e.g. frame 0 and cross (6,0,0,0):
#     flux batch --env=ENS=m0p3000 --env=RELSEP=1 run_two_baryon_mom_flux_claude.sh
#     flux batch --env=ENS=m0p3000 --env=RELSEP=1 --env=FRAMEB=o6_0_0_0 run_two_baryon_mom_flux_claude.sh
#   m0p1000 / m0p4000 only after the M5=1.8 re-dump (test/run_two_baryon_redump/); pass --env explicitly,
#   ENS has NO default (job exits if unset). Dumps whose stored M5 != sea M5 are skipped.
#FLUX: -t 120m
#FLUX: --output=two_baryon_mom_{{id}}.out
#FLUX: -q pbatch
#FLUX: -N 2
#FLUX: -n 8
#FLUX: -g 1
#FLUX: --exclusive

set -u

date; hostname
export FASTLOAD_VERBOSE=1
export SPINDLE_FLUXOPT=off
export HDF5_USE_FILE_LOCKING=FALSE

ROOT=/usr/workspace/lsd/matsumoto5/su4_32c
source ${ROOT}/env.sh
SRCDIR=${ROOT}/Grid_sdm_build/src/gauge_gen_Nc4
APP=${SRCDIR}/bin/two_baryon_mom_contract_claude

# ---------------- ensemble (ONE per job): the 4 heavy ensembles with 8-corner q00 dumps ----------------
# ENS=${ENS:-m0p4000}
ENS=${ENS:-none}   # no default (2026-12-15): an unset ENS must not silently run m0p4000
case "${ENS}" in
    *m0p1*|*10p865*)  betastr=10p865; massstr=0p1000 ;;
    *m0p2*|*10p990*)  betastr=10p990; massstr=0p2000 ;;
    *m0p3*|*11p035*)  betastr=11p035; massstr=0p3000 ;;
    *m0p4*|*11p045*)  betastr=11p045; massstr=0p4000 ;;
    *) echo "ERROR: ENS='${ENS}' not one of m0p1000/m0p2000/m0p3000/m0p4000 (pass --env=ENS=...)" >&2; exit 1 ;;
esac
cfgfilename=conf_nc4nf1_2448_b${betastr}_m${massstr}
LUSTRE=/p/lustre5/matsumoto5
# Valence M5 must equal the sea M5 (user decision 2026-12-15; grid_claude/sungwoo_xml_params_claude.txt):
# 1.8 at b10p865 (m0.1) and b11p045 (m0.4), 1.5 elsewhere. Dumps with another M5 are SKIPPED below.
case "${betastr}" in
    10p865|11p045) M5_EXPECT=1.8 ;;
    *)             M5_EXPECT=1.5 ;;
esac
CONFROOT=${CONFROOT:-${LUSTRE}/conf_nc4nf1_2448}

# ---------------- knobs ----------------
# Chunk 8 (2026-12-31): RELSEP=1 -> relative-separation sink (--relsep), own out dirs, point sink only by default.
RELSEP=${RELSEP:-0}
PREFIX=obs_twobaryon_mom_2448
RSARGS=""
if [ "${RELSEP}" = "1" ]; then
    PREFIX=obs_twobaryon_rs_2448
    RSARGS="--relsep"
    SINKS=${SINKS-""}
fi
# SINKS=${SINKS:-"2.0 20 3.0 40 4.5 70"}   # (w N) pairs, one smeared sink kind each (user 2026-12-15)
SINKS=${SINKS-"2.0 20 3.0 40 4.5 70"}    # unset -> default; RELSEP=1 -> empty (point sink only) unless given
NCHECK=${NCHECK:-4}                       # per-site Laplace self-check sites per config
NSLOTS=${NSLOTS:-8}                       # concurrent single-GCD configs (= -n above)

# Source frame (Chunk 6, 2026-12-16): FRAME="" = frame 0 (original dirs); FRAME=o<x>_<y>_<z>_<t> = the dumps of
# run_q00_frames_flux_claude.sh. The binary reads the origin from the records and writes t - t_origin.
FRAME=${FRAME:-}
FSUF=""
[ -n "${FRAME}" ] && FSUF="_${FRAME}"
# DUMP_SM=${DUMP_SM:-${LUSTRE}/two_baryon_2448_b${betastr}_m${massstr}}
# DUMP_PT=${DUMP_PT:-${LUSTRE}/two_baryon_2448_b${betastr}_m${massstr}_point}
# OUTDIR=${OUTDIR:-${LUSTRE}/obs_twobaryon_mom_2448_b${betastr}_m${massstr}}
DUMP_SM=${DUMP_SM:-${LUSTRE}/two_baryon_2448_b${betastr}_m${massstr}${FSUF}}
DUMP_PT=${DUMP_PT:-${LUSTRE}/two_baryon_2448_b${betastr}_m${massstr}_point${FSUF}}
# CROSS-FRAME mode (2026-12-18): FRAMEB=o<x>_<y>_<z>_<t> (or "0" for frame 0) pairs corners of FRAME (A) with corners of
# FRAMEB (B); same source time slice required; output obs_twobaryon_mom_2448_<ens>_x<A>_<B>/ (A tag "o0_0_0_0" for frame 0).
FRAMEB=${FRAMEB:-}
XARGS_B=""
if [ -n "${FRAMEB}" ]; then
    FSUFB=""
    [ "${FRAMEB}" != "0" ] && FSUFB="_${FRAMEB}"
    DUMP_SM_B=${LUSTRE}/two_baryon_2448_b${betastr}_m${massstr}${FSUFB}
    DUMP_PT_B=${LUSTRE}/two_baryon_2448_b${betastr}_m${massstr}_point${FSUFB}
    ATAG=${FRAME:-o0_0_0_0}
    BTAG=${FRAMEB}
    [ "${BTAG}" = "0" ] && BTAG=o0_0_0_0
    # OUTDIR=${LUSTRE}/obs_twobaryon_mom_2448_b${betastr}_m${massstr}_x${ATAG}_${BTAG}
    OUTDIR=${LUSTRE}/${PREFIX}_b${betastr}_m${massstr}_x${ATAG}_${BTAG}
fi
# OUTDIR=${OUTDIR:-${LUSTRE}/obs_twobaryon_mom_2448_b${betastr}_m${massstr}${FSUF}}
OUTDIR=${OUTDIR:-${LUSTRE}/${PREFIX}_b${betastr}_m${massstr}${FSUF}}
mkdir -p "${OUTDIR}"

LATT="24.24.24.48"
MPIGRID="1.1.1.1"
PARAMS_GRID="--grid ${LATT} --mpi ${MPIGRID} --threads 8 --accelerator-threads 8 --shm 2048 --shm-mpi 1"

[ -x "${APP}" ] || { echo "ERROR: binary not executable: ${APP} -- build on tuolumne first" >&2; exit 1; }

# sink-smear arguments from SINKS
set -- ${SINKS}
[ $(( $# % 2 )) -eq 0 ] || { echo "ERROR: SINKS must be (w N) pairs: '${SINKS}'" >&2; exit 1; }
SINKARGS=""
while [ $# -gt 0 ]; do
    SINKARGS="${SINKARGS} --sink-smear $1 $2"
    shift 2
done

echo "--start " "$(date)" "$(date +%s)"
echo "ensemble=${cfgfilename}  frame=${FRAME:-0}  M5_EXPECT=${M5_EXPECT}  sinks=[point ${SINKS}]  ncheck=${NCHECK}  NSLOTS=${NSLOTS}  relsep=${RELSEP}"
echo "dumps  = ${DUMP_SM} (set0)  ${DUMP_PT} (set1)"
echo "outdir = ${OUTDIR}"

# config selection: CLIST override, else every smeared dump present.
if [ -n "${CLIST:-}" ]; then
    dumps=""
    for i in ${CLIST}; do
        dumps="${dumps} ${DUMP_SM}/${cfgfilename}.${i}.prop.lime"
    done
else
    dumps=$(ls "${DUMP_SM}"/${cfgfilename}.*.prop.lime 2>/dev/null)
fi
[ -n "${dumps}" ] || { echo "no dumps found in ${DUMP_SM}"; exit 0; }

running=0
for dump in ${dumps}; do
    base=$(basename "${dump}")
    stem=${base%.prop.lime}
    idx=${stem##*.}
    dumppt="${DUMP_PT}/${base}"
    gauge="${CONFROOT}/${cfgfilename}/${cfgfilename}_lat.${idx}"
    out="${OUTDIR}/mom.${idx}.h5"
    tmp="${OUTDIR}/mom.${idx}.h5.inprogress.h5"
    log="${OUTDIR}/mom.${idx}.log"

    if [ ! -f "${dump}" ];   then echo "  WARN no smeared dump, skip idx ${idx}: ${dump}"; continue; fi
    if [ ! -f "${dumppt}" ]; then echo "  WARN no point dump, skip idx ${idx}: ${dumppt}"; continue; fi
    if [ ! -f "${gauge}" ];  then echo "  WARN no gauge config, skip idx ${idx}: ${gauge}"; continue; fi
    if [ -s "${out}" ];      then echo "  SKIP (exists): ${out}"; continue; fi
    XARGS_B=""
    if [ -n "${FRAMEB}" ]; then
        if [ ! -f "${DUMP_SM_B}/${base}" ] || [ ! -f "${DUMP_PT_B}/${base}" ]; then
            echo "  WARN no frame-B dumps, skip idx ${idx}: ${DUMP_SM_B}/${base}"
            continue
        fi
        XARGS_B="--srcB ${DUMP_SM_B}/${base} --srcB ${DUMP_PT_B}/${base}"
    fi
    m5sm=$(grep -a -m1 -o '<M5>[^<]*' "${dump}" | head -1 | cut -c5-)
    m5pt=$(grep -a -m1 -o '<M5>[^<]*' "${dumppt}" | head -1 | cut -c5-)
    if [ "${m5sm}" != "${M5_EXPECT}" ] || [ "${m5pt}" != "${M5_EXPECT}" ]; then
        echo "  SKIP M5 mismatch idx ${idx}: smeared M5=${m5sm} point M5=${m5pt}, expected ${M5_EXPECT}"
        continue
    fi

    echo "  -> config ${idx}"
    # one task, one GCD; rename the finished file only if the binary exited cleanly
    ( flux run -n1 -g1 \
        "${APP}" --src "${dump}" --src "${dumppt}" --out "${tmp}" \
        --config "${gauge}" ${SINKARGS} --pairs all --check "${NCHECK}" ${XARGS_B} ${RSARGS} \
        ${PARAMS_GRID} > "${log}" 2>&1 \
      && mv "${tmp}" "${out}" \
      || echo "  FAILED config ${idx} (see ${log})" ) &

    running=$(( running + 1 ))
    if [ "${running}" -ge "${NSLOTS}" ]; then
        wait -n
        running=$(( running - 1 ))
    fi
done
wait

echo "==== self-check summary (should all be PASSED) ===="
grep -h "SELF-CHECK" "${OUTDIR}"/mom.*.log 2>/dev/null | awk '{print $NF}' | sort | uniq -c
echo "--end " "$(date)" "$(date +%s)"
