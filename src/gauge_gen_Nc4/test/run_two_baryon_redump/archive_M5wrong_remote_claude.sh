#!/bin/bash
# archive_M5wrong_remote_claude.sh
#
# Archive the 24c m0.1 (b10p865) and m0.4 (b11p045) two-baryon data that were made with VALENCE
# M5 = 1.5 on SEA M5 = 1.8 (user decision 2026-12-15: redo at 1.8; plan
# two_baryon_irrep_ops_impl_plan_claude.md, CAVEAT section). Run this BEFORE the re-dump
# (run_q00_redump_flux_claude.sh), which writes into the original (then free) dir names.
#
# Only `mkdir -p` and `mv -n` (never overwrites, never deletes). Everything goes to
#   <base>/archive_M5wrong/<original name>
# a dedicated dir (NOT a "<name>_archive_M5wrong" sibling) so the existing globs
# (rsync_pull_gevp_claude.sh 'obs_gevp_2448_*/', gevp_h5_claude.py regexes, dumper/contraction
# scripts) can never pick the archived data up again.
#
# Where to run: OSLIC (mounts lustre5 AND lustre2). On tuolumne only the lustre5 part runs; the
# lustre2 part is skipped with a note (lustre2 holds the dane copy of the q00 + the v1 point-sink
# obs_gevp outputs).
#
# Usage:
#   ./archive_M5wrong_remote_claude.sh            # DRY RUN (default): print what would move
#   DRYRUN=0 ./archive_M5wrong_remote_claude.sh   # do it
set -u

DRYRUN=${DRYRUN:-1}
ENSES="b10p865_m0p1000 b11p045_m0p4000"
L5=/p/lustre5/matsumoto5
L2=/p/lustre2/matsumoto5
NMOVED=0
NKEPT=0

archive_path() {
    # $1 = source path, $2 = archive dir (created). Moves $1 into $2 with mv -n.
    local src="$1"
    local adir="$2"
    if [ ! -e "${src}" ]; then
        echo "  (absent)  ${src}"
        return
    fi
    local dst="${adir}/$(basename "${src}")"
    if [ -e "${dst}" ]; then
        echo "  KEEP: archive target exists, NOT moved: ${src} -> ${dst}"
        NKEPT=$(( NKEPT + 1 ))
        return
    fi
    if [ "${DRYRUN}" = "1" ]; then
        echo "  would mv -n ${src} -> ${adir}/"
        return
    fi
    mkdir -p "${adir}"
    mv -n "${src}" "${adir}/"
    if [ -e "${src}" ]; then
        echo "  WARN: still present after mv -n: ${src}"
        NKEPT=$(( NKEPT + 1 ))
    else
        echo "  moved ${src} -> ${adir}/"
        NMOVED=$(( NMOVED + 1 ))
    fi
}

archive_base() {
    # $1 = lustre base. Whole per-ensemble dirs of the two-baryon chain.
    local base="$1"
    local adir="${base}/archive_M5wrong"
    for e in ${ENSES}; do
        for d in two_baryon_2448_${e} two_baryon_2448_${e}_point \
                 obs_gevp_2448_${e} obs_gevp_2448_${e}_point obs_gevp_2448_${e}_ss \
                 obs_twobaryon_mom_2448_${e}; do
            archive_path "${base}/${d}" "${adir}"
        done
    done
}

echo "=== archive_M5wrong (DRYRUN=${DRYRUN}) on $(hostname) $(date) ==="

echo "--- lustre5: ${L5}"
if [ -d "${L5}" ]; then
    archive_base "${L5}"
    # July v0 run (two_baryon_corr_claude, m0.4, 5 cfgs): FILES inside the shared meson/disc obs
    # dir -> move only the two_baryon.* files into a per-ensemble archive subdir.
    OBS="${L5}/obs_nc4nf1_2448/obs_nc4nf1_2448_b11p045_m0p4000"
    for f in "${OBS}"/two_baryon.*.h5 "${OBS}"/two_baryon.*.log; do
        [ -e "${f}" ] || continue
        archive_path "${f}" "${L5}/archive_M5wrong/obs_nc4nf1_2448_b11p045_m0p4000_two_baryon_v0"
    done
else
    echo "  lustre5 not mounted here -- SKIPPED"
fi

echo "--- lustre2: ${L2}"
if [ -d "${L2}" ]; then
    archive_base "${L2}"
else
    echo "  lustre2 not mounted here (tuolumne?) -- SKIPPED; rerun on oslic for the lustre2 copy"
fi

echo "=== done: moved ${NMOVED}, kept ${NKEPT} (DRYRUN=${DRYRUN}) ==="
