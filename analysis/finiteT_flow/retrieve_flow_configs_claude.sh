#!/bin/bash
# retrieve_flow_configs_claude.sh
# Step 2 of 3: extract the selected configurations from HPSS, by member name, one htar call per tar file at a time.
# Run on oslic, after select_flow_configs_claude.py. The user starts it (about 315 GB in total for the default selection).
# Resumable: configs already on disk with full size are skipped. A file that is too short (interrupted transfer) is only REPORTED;
# delete it yourself and rerun. This script deletes and overwrites nothing.
#   DRYRUN=1 bash retrieve_flow_configs_claude.sh          # show what would be extracted
#   ONLY=conf_nc4nf1_2448 bash retrieve_flow_configs_claude.sh   # only tars whose name contains this string
#   bash retrieve_flow_configs_claude.sh 2>&1 | tee -a retrieve_flow_configs_claude.log

set -u

BASE=/p/lustre5/matsumoto5
CONF=${FLOW_CONF:-${BASE}/conf_finiteT_claude}
OUT=${FLOW_OUT:-${BASE}/flow_finiteT_claude}
LISTS=${FLOW_LISTS:-${OUT}/lists}
HPSS=${HPSS:-/proj/lsd/SU4_sdm}
HTAR=${HTAR:-htar}
ONLY=${ONLY:-}
DRYRUN=${DRYRUN:-0}

if [ ! -d "${LISTS}/members" ]; then
    echo "no lists in ${LISTS}: run select_flow_configs_claude.py first" >&2
    exit 1
fi

nget=0
nhave=0
nshort=0
nfail=0
for f in "${LISTS}"/members/*.tar.txt; do
    tar=$(basename "${f}" .txt)
    stream=${tar%.*xxx.tar}
    cset=${stream%%_b1*}
    if [ -n "${ONLY}" ] && [[ "${tar}" != *"${ONLY}"* ]]; then
        continue
    fi
    # bytes of gauge data alone (the header adds about 650)
    case "${cset}" in
        conf_nc4nf1_248)  minsize=113246208 ;;
        conf_nc4nf1_2448) minsize=679477248 ;;
        *) echo "unknown set ${cset}" >&2; exit 1 ;;
    esac
    dir=${CONF}/${cset}/${stream}
    todo=()
    while read -r m; do
        if [ -f "${dir}/${m}" ]; then
            if [ "$(stat -c %s "${dir}/${m}")" -ge "${minsize}" ]; then
                nhave=$((nhave + 1))
            else
                echo "TOO SHORT (delete it yourself, then rerun): ${dir}/${m}"
                nshort=$((nshort + 1))
            fi
        else
            todo+=("${m}")
        fi
    done < "${f}"
    if [ ${#todo[@]} -eq 0 ]; then
        continue
    fi
    echo "$(date +%H:%M:%S)  ${tar}: ${#todo[@]} to extract -> ${dir}"
    nget=$((nget + ${#todo[@]}))
    if [ "${DRYRUN}" = "1" ]; then
        continue
    fi
    mkdir -p "${dir}"
    if ! ( cd "${dir}" && printf "%s\n" "${todo[@]}" | xargs -n 200 "${HTAR}" -xf "${HPSS}/${cset}/${stream}/${tar}" ); then
        echo "FAILED: ${tar} (rerun to retry)"
        nfail=$((nfail + 1))
    fi
done
echo "requested ${nget}, already complete ${nhave}, too short ${nshort}, failed tars ${nfail}"
