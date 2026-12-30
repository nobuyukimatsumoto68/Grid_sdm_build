# Finite-T flow tables (scripts only)

Read existing Wilson-flow measurements and write one small text table per stream. No measurement results are stored here.

- `tab.py`: per-config tables (`traj`, then Re L, Im L, Q, T0 at t = 1.0, 1.4, 2.0) from the `getflowobs_v3` h5 files and from the logs of the older `getflowobs`. Creates its output directory and refuses to overwrite.
- `full.py`: same tables from the older m=0.05 logs, plus integrated autocorrelation times, blocked jackknife errors and first-half/second-half comparison. Run after `tab.py`, whose tables it reads.
- `d.py`: config-by-config comparison of `getflowobs_v3` output with `wflow_q_h5_claude` output at T=0.
- `inventory/`: `idx.py` (trajectories from saved `htar -tf` listings), `tx.py` (beta, m, M5, Ls from HMC XMLs inside a tar.gz), `xml_params.py` (same from a directory), `chk.py` (names vs XML values; reads `counts.txt` and `tx_*.txt`).

Input and output paths are hardcoded for LC. Needs python3, numpy, h5py.

## Flow-time label
A Grid build with `WilsonGaugeAction(3.0)` hardcoded in `WilsonFlow.h`, used at Nc=4, gives

    t_std = 0.75 t,    T0(t) = (4/3) [t^2 E]_std(t_std)    (plaquette form)

`wflow_q_h5_claude.cc` uses `WilsonGaugeAction(Nc)`, i.e. the standard normalization.
