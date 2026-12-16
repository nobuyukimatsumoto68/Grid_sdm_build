#!/bin/bash
# archive_bvar_m5wrong_tuo_claude.sh  (run on tuolumne / oslic)
# Move the 24c m0.1 (b10p865) / m0.4 (b11p045) baryon-variant data computed at valence M5 1.5 (sea is M5 1.8; user
# decision 2026-12-15, plan Grid_sdm_build/src/gauge_gen_Nc4/bvar_m5_per_ensemble_impl_plan_claude.md) out of the way
# BEFORE the M5 1.8 redo, which then reuses the same directory names:
#   /p/lustre5/matsumoto5/obs_bvar_2448_<ens>*   (p=0 obs, momentum obs, point + smeared)
#   /p/lustre5/matsumoto5/bvar_2448_<ens>*       (propagator dumps, smeared + _point, if they still exist)
# -> /p/lustre5/matsumoto5/archive_M5wrong_bvar/<same name>
# The archive dir name does NOT start with obs_bvar_2448_, so rsync_pull_bvar_claude.sh / rsync_pull_tuo_all_claude.sh
# (include 'obs_bvar_2448_*/', exclude '*') never descend into it. MOVE only (mv -n, same filesystem: a rename);
# nothing is deleted. Dry run by default.
# Usage: bash archive_bvar_m5wrong_tuo_claude.sh            (list)
#        DO_MOVE=1 bash archive_bvar_m5wrong_tuo_claude.sh  (move)
set -u
TOP=/p/lustre5/matsumoto5
DST=${TOP}/archive_M5wrong_bvar
DO_MOVE=${DO_MOVE:-0}

items=""
for ens in b10p865_m0p1000 b11p045_m0p4000; do
    for d in ${TOP}/obs_bvar_2448_${ens}* ${TOP}/bvar_2448_${ens}*; do
        if [ -d "${d}" ]; then
            items="${items} ${d}"
        fi
    done
done
if [ -z "${items}" ]; then
    echo "nothing to archive (no obs_bvar_2448_/bvar_2448_ dirs for m0.1 / m0.4 under ${TOP})"
    exit 0
fi
echo "to archive -> ${DST}:"
for d in ${items}; do
    echo "  $(basename ${d})  ($(ls ${d} | wc -l) entries, $(du -sh ${d} 2>/dev/null | cut -f1))"
done
for d in ${items}; do
    if [ -e "${DST}/$(basename ${d})" ]; then
        echo "WARNING: ${DST}/$(basename ${d}) already exists; that item will NOT be moved"
    fi
done
if [ "${DO_MOVE}" != "1" ]; then
    echo "dry run; DO_MOVE=1 to move"
    exit 0
fi
mkdir -p ${DST}
for d in ${items}; do
    mv -n ${d} ${DST}/
    if [ -e "${d}" ]; then
        echo "NOT MOVED: ${d}"
    else
        echo "moved: $(basename ${d})"
    fi
done
