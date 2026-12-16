#!/bin/bash
# run_q00_redump_flux_claude.sh
# FLUX batch launcher (tuolumne / MI300A): RE-DUMP the 8-corner q00 point-to-all propagators
# (point2all_prop_dumper_claude) for the 24c ensembles whose SEA M5 = 1.8, now with VALENCE
# M5 = 1.8 (user decision 2026-12-15; plan two_baryon_irrep_ops_impl_plan_claude.md CAVEAT).
# Layout = the documented Sept. production (two_baryon_gevp_production_handoff_claude.md Stage 1,
# point2all_prop_dumper_remote_handoff_claude.md): 8 nodes, 32 GCDs, --mpi 2.2.2.4,
# --split 1 1 1 4 (nrhs = 8, all corners in one batch), smeared w=3 N=40 or point (w=0),
# ~60-80 s per config.
#
# ORDER: run archive_M5wrong_remote_claude.sh (DRYRUN=0) FIRST. This script refuses to write into a
# dump dir that still holds M5 != expected files, and by default takes the config list from the
# archived dir (same configs as before).
#
# Output: /p/lustre5/matsumoto5/two_baryon_2448_<ens>[_point]/<cfg>.<idx>.prop.lime (original names,
# freed by the archive). Skip-if-exists; the binary writes <out>.inprogress and renames on success,
# and stops cleanly before the wall (PROP_DEADLINE_EPOCH / PROP_TPT_SECONDS). Resubmit to continue.
#
# ONE ENSEMBLE x ONE SOURCE TYPE PER JOB. Claude does NOT submit. The binary is the existing
# tuolumne build of point2all_prop_dumper_claude (M5 is a positional argument: no rebuild needed).
#
# Submit yourself (after the archive), e.g.
#   flux batch --env=ENS=m0p4000 --env=SRC=smeared run_q00_redump_flux_claude.sh
#   flux batch --env=ENS=m0p4000 --env=SRC=point   run_q00_redump_flux_claude.sh
#   flux batch --env=ENS=m0p1000 --env=SRC=smeared run_q00_redump_flux_claude.sh
#   flux batch --env=ENS=m0p1000 --env=SRC=point   run_q00_redump_flux_claude.sh
# Quick check first (one config, pdebug):
#   flux batch --env=ENS=m0p4000 --env=SRC=smeared --env=CLIST=1000 -q pdebug -N 8 -n 32 -t 30m run_q00_redump_flux_claude.sh
#FLUX: -t 240m
#FLUX: --output=q00_redump_{{id}}.out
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

# ---------------- ensemble: ONLY the sea-M5 = 1.8 ensembles ----------------
ENS=${ENS:-none}
case "${ENS}" in
    *m0p1*|*10p865*)  betastr=10p865; massstr=0p1000; mass=0.1000 ;;
    *m0p4*|*11p045*)  betastr=11p045; massstr=0p4000; mass=0.4000 ;;
    *) echo "ERROR: ENS='${ENS}': this re-dump is only for m0p1000 / m0p4000 (sea M5 1.8); pass --env=ENS=..." >&2; exit 1 ;;
esac
# Sea M5 per 24c ensemble (grid_claude/sungwoo_xml_params_claude.txt): 1.8 at b10p865, b11p045.
M5=1.8
cfgfilename=conf_nc4nf1_2448_b${betastr}_m${massstr}
LUSTRE=/p/lustre5/matsumoto5
CFGPATH=${LUSTRE}/conf_nc4nf1_2448/${cfgfilename}

SRC=${SRC:-none}
case "${SRC}" in
    smeared) TAG="";       W=3.0; NIT=40 ;;
    point)   TAG="_point"; W=0;   NIT=0  ;;
    *) echo "ERROR: SRC='${SRC}': smeared | point (pass --env=SRC=...)" >&2; exit 1 ;;
esac

OUTDIR=${OUTDIR:-${LUSTRE}/two_baryon_2448_b${betastr}_m${massstr}${TAG}}
ARCHDIR=${ARCHDIR:-${LUSTRE}/archive_M5wrong/two_baryon_2448_b${betastr}_m${massstr}${TAG}}

# ---------------- lattice / decomposition (Sept. production) ----------------
LATT="24.24.24.48"
MPIGRID="2.2.2.4"
SPLIT="1 1 1 4"
OPTIONS="--decomposition --comms-concurrent --comms-overlap --shm 2048 --shm-mpi 1"
PARAMS_GRID="--grid ${LATT} --mpi ${MPIGRID} --threads 8 --accelerator-threads 8 ${OPTIONS}"

# graceful wall blocker read by the binary
TLIMIT_MIN=${TLIMIT_MIN:-240}            # keep equal to the #FLUX -t (or the -t you pass)
export PROP_DEADLINE_EPOCH=$(( $(date +%s) + TLIMIT_MIN * 60 - 300 ))
export PROP_TPT_SECONDS=${PROP_TPT_SECONDS:-150}

[ -x "${APP}" ] || { echo "ERROR: binary not executable: ${APP}" >&2; exit 1; }

# ---------------- safety: the output dir must not hold old-M5 dumps ----------------
mkdir -p "${OUTDIR}"
for f in "${OUTDIR}"/${cfgfilename}.*.prop.lime; do
    [ -e "${f}" ] || continue
    m5f=$(grep -a -m1 -o '<M5>[^<]*' "${f}" | head -1 | cut -c5-)
    if [ "${m5f}" != "${M5}" ]; then
        echo "ERROR: ${f} has M5='${m5f}' != ${M5}: archive the old dumps first (archive_M5wrong_remote_claude.sh)" >&2
        exit 1
    fi
done

# ---------------- config list: CLIST override, else the archived (old) set ----------------
if [ -z "${CLIST:-}" ]; then
    CLIST=$(ls "${ARCHDIR}"/${cfgfilename}.*.prop.lime 2>/dev/null | sed -e 's/.*\.\([0-9]*\)\.prop\.lime$/\1/' | sort -n | tr '\n' ' ')
fi
[ -n "${CLIST// /}" ] || { echo "ERROR: empty config list (no CLIST and nothing in ${ARCHDIR})" >&2; exit 1; }

echo "--start " "$(date)" "$(date +%s)"
echo "ensemble=${cfgfilename}  M5=${M5}  mass=${mass}  SRC=${SRC} (w=${W} N=${NIT})"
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
        --split ${SPLIT} --width ${W} --niter ${NIT} ${PARAMS_GRID} > "${log}" 2>&1
    if [ -s "${out}" ]; then
        m5w=$(grep -a -m1 -o '<M5>[^<]*' "${out}" | head -1 | cut -c5-)
        nrec=$(grep -a -c '<srcIndex>' "${out}")
        echo "  wrote ${out}  M5=${m5w}  records=${nrec}"
        nwritten=$(( nwritten + 1 ))
    else
        echo "  FAILED / not written: config ${i} (see ${log})"
    fi
done

echo "written this job: ${nwritten}"
echo "dir now: $(ls "${OUTDIR}"/${cfgfilename}.*.prop.lime 2>/dev/null | wc -l) prop.lime files"
echo "--end " "$(date)" "$(date +%s)"
