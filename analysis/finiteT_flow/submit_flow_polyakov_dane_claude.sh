#!/bin/bash
# submit_flow_polyakov_dane_claude.sh
# SLURM batch script for dane, submitted by run_flow_polyakov_dane_claude.sh, which sets JOBDIR LATT NPROC RANKS MPI THREADS WALLMIN FLOW_*.
# NPROC independent flow_polyakov_claude processes on one node, each with RANKS MPI ranks x THREADS threads and its own JOBDIR/list_p<p>.txt.
# One h5 per config, finished ones are skipped, clean stop before the wall.

set -u

BIN=${BIN:-/usr/workspace/lsd/matsumoto5/su4_32c/Grid_sdm_build/src/gauge_gen_Nc4/bin/flow_polyakov_claude}

date
hostname
if [ -z "${NOMODULES:-}" ]; then
    module load clang/14.0.6-magic mvapich2/2.3.7
fi
if [ ! -x "${BIN}" ]; then
    echo "ERROR: binary not found: ${BIN} (build line in run_flow_polyakov_dane_claude.sh)" >&2
    exit 1
fi
export OMP_NUM_THREADS=${THREADS}
export HDF5_USE_FILE_LOCKING=FALSE
export FLOW_DEADLINE_EPOCH=$(( $(date +%s) + 60 * WALLMIN - 120 ))

echo "layout: ${NPROC} process(es) x ${RANKS} rank(s) x ${THREADS} threads, --mpi ${MPI}, deadline ${FLOW_DEADLINE_EPOCH}"
echo "--start $(date) $(date +%s)"
for ((p = 0; p < NPROC; p++)); do
    if [ ! -s "${JOBDIR}/list_p${p}.txt" ]; then
        continue
    fi
    srun --mpi=pmi2 --exact -N 1 -n "${RANKS}" -c "${THREADS}" --cpu-bind=cores "${BIN}" --list "${JOBDIR}/list_p${p}.txt" \
        --grid "${LATT}" --mpi "${MPI}" --threads "${THREADS}" > "${JOBDIR}/log_p${p}_${SLURM_JOB_ID}_claude.log" 2>&1 &
done
wait
echo "--end $(date) $(date +%s)"
grep -h "# done" "${JOBDIR}"/log_p*_"${SLURM_JOB_ID}"_claude.log | awk '{ x = 0; for (i = 1; i < NF; i++) if ($(i + 1) == "s") x = $i; s += x; n++ } END { if (n > 0) printf "configs done: %d, mean %.1f s per config per process\n", n, s / n; else print "configs done: 0" }'
