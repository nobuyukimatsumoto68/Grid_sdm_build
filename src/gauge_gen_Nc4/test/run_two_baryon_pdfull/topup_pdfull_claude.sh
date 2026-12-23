#!/bin/bash
# topup_pdfull_claude.sh
#
# Status + top-up for the full-spin corner dumps (run_pdfull_flux_claude.sh, SRC=both chains; plan
# src/gauge_gen_Nc4/two_baryon_spin_channels_impl_plan_claude.md). Run on tuolumne from this directory.
#
# Per ensemble it reports:
#   - final .pdfull.lime counts in the point and smeared out dirs vs the expected config count
#   - stale .inprogress files (a wall/node kill mid-config; the rerun rewrites them)
#   - frame-guard: finished logs that lack "source frame origin = (<ORIGIN>)" (must be 0)
#   - mean per-config time from the "done in" lines
#   - ACTIVE jobs of that ensemble + frame (pending/depend/running), by JOB NAME pdfull_<ens>_<frame>
#     (links this script submits carry --job-name=pdfull_<ens>_<frame>). Any active job with the generic name
#     run_pdfull_flux_claude.sh (hand-submitted chains, e.g. wave 1) BLOCKS top-ups for ALL ensembles, since its
#     ensemble cannot be identified. (The 2026-12-23 version read ENS from the jobspec; that missed queued jobs.)
# and proposes K = ceil(remaining x t_cfg / 3.5 h) + 1 chained links (afterany) for an ensemble that is
# INCOMPLETE and has NO active job. It never submits for an ensemble with an active chain (two jobs on the
# same configs would write the same .inprogress file).
#
# Usage:
#   ./topup_pdfull_claude.sh                       # dry run, frame (6,0,0,0), all 4 masses
#   ./topup_pdfull_claude.sh --submit              # submit the proposed links
#   ORIGIN="" ./topup_pdfull_claude.sh             # frame 0 (wave 2)
#   ENSLIST="m0p1000 m0p4000" ./topup_pdfull_claude.sh
# Never deletes or overwrites anything.
set -u

MODE=dry
if [ "${1:-}" = "--submit" ]; then
    MODE=submit
fi
L=/p/lustre5/matsumoto5
ORIGIN=${ORIGIN-6 0 0 0}
ENSLIST=${ENSLIST:-m0p1000 m0p2000 m0p3000 m0p4000}
WALL_USABLE=${WALL_USABLE:-12600}
TPT_DEFAULT=${TPT_DEFAULT:-400}

FSUF=""
WANT=""
FTAG="o0_0_0_0"
if [ -n "${ORIGIN}" ]; then
    set -- ${ORIGIN}
    FSUF="_o${1}_${2}_${3}_${4}"
    FTAG="o${1}_${2}_${3}_${4}"
    WANT="source frame origin = (${1},${2},${3},${4})"
fi

# active jobs by name (pending incl. depend, and running)
NAMES=$(flux jobs -n --filter=pending,running -o "{name}")
NGENERIC=$(printf "%s\n" "${NAMES}" | grep -c "run_pdfull")
# ACTIVE=""
# for id in $(flux jobs -n --filter=pending,running -o "{id} {name}" | awk '$2 ~ /run_pdfull/ {print $1}'); do
#     spec=$(flux job info "${id}" jobspec 2>/dev/null)
#     e=$(echo "${spec}" | grep -o '"ENS": *"[^"]*"' | head -n 1 | sed 's/.*"\([^"]*\)"$/\1/')
#     o=$(echo "${spec}" | grep -o '"ORIGIN": *"[^"]*"' | head -n 1 | sed 's/.*"\([^"]*\)"$/\1/')
#     ACTIVE="${ACTIVE}${e}|${o}"$'\n'
# done

echo "mode=${MODE}  origin='${ORIGIN}'  ensembles=${ENSLIST}"
echo "active generic-name run_pdfull jobs: ${NGENERIC}"
if [ "${NGENERIC}" -gt 0 ]; then
    echo "  -> hand-submitted chain(s) still active (ensemble unknown): report only, NO top-up for any ensemble"
fi
for ens in ${ENSLIST}; do
    case "${ens}" in
        m0p1000) tag=b10p865_m0p1000; nexp=92 ;;
        m0p2000) tag=b10p990_m0p2000; nexp=93 ;;
        m0p3000) tag=b11p035_m0p3000; nexp=88 ;;
        m0p4000) tag=b11p045_m0p4000; nexp=113 ;;
        *) echo "unknown ensemble ${ens}"; continue ;;
    esac
    dp="${L}/two_baryon_pdfull_2448_${tag}_point${FSUF}"
    ds="${L}/two_baryon_pdfull_2448_${tag}${FSUF}"
    np=$(ls "${dp}" 2>/dev/null | grep -c '\.pdfull\.lime$')
    ns=$(ls "${ds}" 2>/dev/null | grep -c '\.pdfull\.lime$')
    nip=$(ls "${dp}" "${ds}" 2>/dev/null | grep -c 'inprogress')
    nbad=0
    if [ -n "${WANT}" ]; then
        for lg in $(grep -l "done in" "${dp}"/*.pdfull.log "${ds}"/*.pdfull.log 2>/dev/null); do
            if ! grep -qF "${WANT}" "${lg}"; then
                nbad=$(( nbad + 1 ))
            fi
        done
    fi
    tcfg=$(cat "${dp}"/*.pdfull.log "${ds}"/*.pdfull.log 2>/dev/null | grep -o "done in [0-9]*s" | grep -o "[0-9]*" | awk '{s+=$1; n++} END {if (n > 0) printf "%d", s/n; else print 0}')
    [ "${tcfg}" -gt 0 ] || tcfg=${TPT_DEFAULT}
    # nact=$(printf "%s" "${ACTIVE}" | grep -c "^${ens}|${ORIGIN}$")
    jname="pdfull_${ens}_${FTAG}"
    nact=$(printf "%s\n" "${NAMES}" | grep -cx "${jname}")
    rem=$(( 2 * nexp - np - ns ))
    echo "${ens}: point ${np}/${nexp}  smeared ${ns}/${nexp}  inprogress ${nip}  guard-bad ${nbad}  t_cfg ${tcfg}s  active-jobs ${nact}  remaining ${rem}"
    if [ "${nbad}" -gt 0 ]; then
        echo "  STOP: ${nbad} log(s) without '${WANT}' -- wrong frame, inspect before any top-up"
        continue
    fi
    if [ "${rem}" -le 0 ]; then
        echo "  complete"
        continue
    fi
    if [ "${nact}" -gt 0 ]; then
        echo "  chain active (${nact} job(s) named ${jname}): no top-up"
        continue
    fi
    if [ "${NGENERIC}" -gt 0 ]; then
        echo "  incomplete, but generic-name chain(s) active: no top-up"
        continue
    fi
    k=$(( (rem * tcfg + WALL_USABLE - 1) / WALL_USABLE + 1 ))
    echo "  TOP-UP: ${k} chained link(s)"
    if [ "${MODE}" = "submit" ]; then
        J=""
        for n in $(seq 1 ${k}); do
            if [ -z "${J}" ]; then
                J=$(flux batch --job-name=${jname} --env=ENS=${ens} --env=SRC=both --env=ORIGIN="${ORIGIN}" run_pdfull_flux_claude.sh)
            else
                J=$(flux batch --job-name=${jname} --dependency=afterany:${J} --env=ENS=${ens} --env=SRC=both --env=ORIGIN="${ORIGIN}" run_pdfull_flux_claude.sh)
            fi
            echo "  submitted ${ens} link ${n}: ${J}"
        done
    else
        echo "  (dry run: rerun with --submit)"
    fi
done
