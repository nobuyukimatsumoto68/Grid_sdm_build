# two-baryon momentum-projected sinks -- implementation plan (P=0 first, then at-rest shells)

Status (saved 2026-12-21, session "scattering"): RATIO route = method (GEVP dropped). Plain ratio
R = C2B(P=0)/(576 C_B^a C_B^b), user-window constant fits (point sink, smeared src): EDGE m0.2 [13,19] 0.0201(28), m0.3
[14,20] 0.0105(11); all 28 pairs 0.0106(14) / 0.0055(7) -> scattering state, likely repulsive. OPEN: edge vs face/body
(4.8-6.5 sigma). m0.1/m0.4 at M5=1.8 contracted + aggregated (m0.4 windows PENDING user; m0.1 no plateau).
DATA ON TUO NOT PULLED: m0.3 8 source frames 6(n1,n2,n3,0) + (0,0,0,24) with same-frame contractions, and 7 cross-frame
contractions (frame 0 x spatial frames, Chunk 6); aggregator `gevp_h5_claude.py --mom` ready for _o and _x dirs (tested).
Pull needs the user's SSH master (cm-gevp-%C). Then: frame average, error gain per frame, quarter-distance dE vs
separation, statistics estimate. SPIN CHANNELS: m0.3 frame-0 FULL-SPIN dumps validated (159 s/cfg) and in production
(`two_baryon_spin_channels_impl_plan_claude.md`); S=0 BB contraction not coded (awaiting go-ahead). Open user items:
m0.4 windows, ratio band-test adaptation, S=0 plan. DEFERRED: light ensembles m0.01/m0.05 (section below). Job ids +
resume point: memory `project_two_baryon_irrep_ops_state.md`.

## References (cite in code comments too)

- Multi-baryon block contraction / determinant factorisation: W. Detmold, K. Orginos, PRD 87
  (2013) 114512, arXiv:1207.1452; T. Doi, M. G. Endres, CPC 184 (2013) 117, arXiv:1205.0585.
- GEVP: B. Blossier et al., JHEP 0904:094, arXiv:0902.1265. Unmatched (rectangular) GEVP: the
  user's note `/mnt/hdd_barracuda/Dropbox/0_BU/livermore/scattering/asymm_gevp.pdf`, LEFT
  column only ($C(t_0)^+C(t)v=\lambda v$, source side square; no time-shift proliferation).
- Rest-frame shell sinks ($A_{1g}$ = plain shell average): T. Luu, M. J. Savage, PRD 83 (2011)
  114508, arXiv:1101.3347, Tables III-V.
- Threshold expansion / quantisation (downstream): M. Luescher, CMP 105 (1986) 153; NPB 354
  (1991) 531 (copies in `grid_claude/scattering/`).
- Grid FFT: P. Boyle et al., arXiv:1512.03487 (`Grid/algorithms/FFT.h`, `FFT_dim_mask`).

## Why (the situation)

Stored data: PD spin-(0,0) point-to-all propagators $q_{00}$ from the 8 corners
$\{0,L/2\}^3$ at $t=0$, two source sets (set0 = smeared $w=3,N=40$; set1 = point), 4 heavy
ensembles m0.1-0.4, 386 configs, $24^3\times48$ (on tuo lustre5
`/p/lustre5/matsumoto5/two_baryon_2448_b<beta>_m<mass>[_point]/*.prop.lime`; existence to be
re-confirmed by the user). Every baryon is $s_z=+2$, so the two-baryon spin is
$|S{=}4,S_z{=}4\rangle$ and the target channel is the S-wave ${}^9S_4$ (note Sec. 5.4).

Existing correlators (`two_baryon_gevp_contract_claude.cc`, production done) have FIXED-POINT
sinks (corner pairs, point or smeared). Such a sink overlaps all total momenta $\mathbf P$ and all
relative-momentum shells; on $24^3$ with $aM_B\approx3$ these lie 0.006-0.023 above threshold
(note 5.4 table), unresolvable at $t\lesssim12$. The September smearing-GEVP
$\Delta E=+0.23\ldots0.33$ is ~10x the rest-frame spacing 0.023, larger than the lowest level
can be, so it is a mixture, not the threshold level.

Fix: project the sink. Translation invariance then restricts the correlator to the sink's
$\mathbf P$, and $B(\mathbf p)B(-\mathbf p)$ couples dominantly to one shell. The sources stay as
stored (corner pairs), i.e. an unmatched GEVP; energies are source-independent.

## Physics / formulas

Block matrix at sink points $(x_1,x_2)$ for source pair $(a,b)$ (existing convention,
`two_baryon_gevp_contract_claude.cc:67-90`): rows 0-3 = sink colour at $x_1$, rows 4-7 at
$x_2$; columns 0-3 = source colour of corner $a$, 4-7 of corner $b$;
$C=24^4\det Q(x_1,x_2)$. Laplace expansion along rows 0-3 (verified 3e-15 in Sept.):
$$
\det Q(x_1,x_2)=\sum_{S\subset\{0..7\},\,|S|=4}\epsilon_S\,D_S(x_1)\,D_{\bar S}(x_2),\qquad
\epsilon_S=(-1)^{\sum_{i\in S}i+6},
$$
$$
D_S(x)=\det\big([\,q^a_{00}(x)\,|\,q^b_{00}(x)\,]_{\,\cdot,S}\big)\quad(4\times4\ \text{minor}),
$$
70 subsets. Since $\sum_{i\in S}i+\sum_{i\in\bar S}i=28$, $\epsilon_{\bar S}=\epsilon_S$.

**Step 1 ($P=0$, both baryons at rest):**
$$
C^{(0)}_{(a,b)}(t)=24^4\sum_S\epsilon_S\,\tilde D_S(\mathbf 0,t)\,\tilde D_{\bar S}(\mathbf 0,t),\qquad
\tilde D_S(\mathbf 0,t)=\sum_{\mathbf x}D_S(\mathbf x,t).
$$
70 spatial sums per pair, no FFT. The $x_1=x_2$ term vanishes automatically (equal rows).
$S=\{0,1,2,3\}$ gives $\det q^a$, i.e. the single baryon $C_B$ (existing `CB_*` / 24).

**Step 2 (at rest, shell $n=p^2$ in units $(2\pi/L)^2$):**
$$
C^{(n)}_{(a,b)}(t)=\frac{1}{N_n}\sum_{|\mathbf p|^2=n}24^4\sum_S\epsilon_S\,\tilde D_S(\mathbf p,t)\,\tilde D_{\bar S}(-\mathbf p,t),
$$
$\tilde D_S(\mathbf p,t)$ = spatial FFT (forward, $e^{-i\mathbf p\cdot\mathbf x}$). The $\mathbf p$ and
$-\mathbf p$ terms are equal ($S\leftrightarrow\bar S$, $\epsilon_{\bar S}=\epsilon_S$), so only
half the shell is needed. Shell average = $A_{1g}$ projection (Luu-Savage). Same FFT gives the
single-baryon $C_B(\mathbf p,t)$, i.e. $E_B(p^2)$, needed for $q^{*2}$.

**Sink smearing.** As in Chunk 8 of the contraction driver: smear $q_{00}$ at the sink
(`GaussianSmear`, `two_baryon_gevp_contract_claude.cc:418`) before forming $D_S$. Gives a second
sink operator per momentum (point / smeared).

**Source operators.** Per set: corner pairs $(a,b)$, $a<b$, 28 in total. Classes by displacement:
12 edge, 12 face-diagonal, 4 body-diagonal. With the spin fixed along $z$, pairs are strictly
equivalent (same correlator in expectation, including overlaps) only under translations by
$\{0,L/2\}^3$ and $C_{4h}$ about $z$ (which leaves $|4,4\rangle$ invariant): 5 classes, edge
$\perp z$ / edge $\parallel z$ / face in $xy$ / face containing $z$ / body. Averaging over a
class = more statistics, same operator. Any linear combination is a valid source op; this only
matters for averaging, not correctness.

**GEVP (Step 1).** Sinks {point $P{=}0$, smeared $P{=}0$} x sources {2 sets x source classes}:
rectangular, solved with the user's left-column method; resolves at most min(#snk,#src) levels.
Lowest level $\to\Delta E_0=E_0-2M_B$ with $M_B$ from the same-sink $C_B(\mathbf 0,t)$ (ratio
$C^{(0)}/C_B^2$ cancels correlated fluctuations). Plateau windows chosen by eye per figure.

## Files

- **Create** `two_baryon_momblock_claude.h` (this dir): `SubsetTable` (70 subsets, complement,
  $\epsilon_S$), device kernel `BaryonBlock(qa, qb, S) -> LatticeComplex` (reuses `Det4` from
  `baryon_pd_common_claude.h:322` or a local copy; obey the `accelerator_for` name gotchas: no
  `nt`/`lambda`/`iter1`/`iter2`/`lane`, kernel calls from public functions), `P0Blocks`
  (sliceSum of each $D_S$), `MomBlocks` (FFT + peek at a momentum list), assembly of
  $C^{(0)}$ / $C(\mathbf p,-\mathbf p)$.
- **Create** contraction driver (Open Q1): `two_baryon_mom_contract_claude.cc` = copy of
  `two_baryon_gevp_contract_claude.cc` reading / sink-smearing path + the header; the validated
  production driver stays untouched.
- **Create** `two_baryon_mom_test_claude.cc` (or a `--selftest` mode of the driver): brute-force
  double sink sum vs blocks on a small cold dump.
- **Create** `tmp_claude.sh` (repo root, user runs; GPU): compile + cold dump + test, tee log.
- **Create** remote run script `test/run_two_baryon_mom/run_two_baryon_mom_flux_claude.sh` +
  handoff note (user submits).
- **Edit** `grid_claude/gevp_h5_claude.py` (aggregator) to collect the new datasets (Open Q4).
- **Create** analysis notebook `grid_claude/analyze_two_baryon_p0_claude.ipynb` (first creation
  only; one plot per cell).

## Implementation chunks

### Chunk 1 -- block header + Step-1 driver ($P=0$ sink)
Files: `two_baryon_momblock_claude.h`, `two_baryon_mom_contract_claude.cc`
- Read both source sets (`readQ00Set`, `two_baryon_gevp_contract_claude.cc:178`), optional sink
  smearing, loop over sets x 28 pairs x 70 subsets: one temporary `LatticeComplex` per subset
  (compute $D_S$, `sliceSum` over spatial dims, discard) -> memory stays ~q00 + 1 field.
- Output h5 per config: `C2Bp0_set<s>_pair<a><b>` (point sink), `C2Bp0ss_...` (smeared sink),
  each length $T$ (re,im compound, existing `CorrFile` convention); `CB_*` / `CBss_*` per corner
  as before (consistency with old files); tables `subsets`, `subsetSign`, `pairs` in meta.
- CLI as the old driver (`--src` repeatable, `--out`, `--sink-smear w N`), plus `--pairs all|anchored`.

### Chunk 2 -- validation (cold + one real config)
Files: `two_baryon_mom_test_claude.cc` (or driver `--selftest`), `tmp_claude.sh`
- Cold $4^4$ (or $8^4$) q00 dump via the dumper (`--width 0`; cold output name is hardcoded
  `ColdConfig.prop.lime`, it overwrites). Check:
  (a) $C^{(0)}$ vs brute-force $\sum_{x_1,x_2}24^4\det Q$ (`TwoBaryonCorr` per site pair), rel ~1e-10;
  (b) Laplace identity per site for random $(x_1,x_2)$;
  (c) pair $(a,a)$ gives 0; (d) $D_{0123}$ sum = old $C_B$/24.
- Real config local: m0.4 lat.1000 (`props_2448_b11p045_m0p4000/`): $m_\text{eff}$ of $C^{(0)}$ vs
  $2M_B$ and vs the old fixed-point sink. User runs `tmp_claude.sh` (device-0 rule).

### Chunk 3 -- production on tuo (Step 1)
Files: `test/run_two_baryon_mom/run_two_baryon_mom_flux_claude.sh`, handoff `.md`
- Mirror the Chunk-8 smeared-sink production setup (tuolumne reads lustre5 where q00 + configs
  are). Per config one h5; 4 ensembles. User builds, submits, rsyncs (`rsync_pull_gevp_claude.sh`
  with `REMOTE_BASE` override). Claude does not submit.

### Chunk 4 -- Step-1 analysis: lowest level
Files: `gevp_h5_claude.py` (edit), `analyze_two_baryon_p0_claude.ipynb` (new)
- Aggregate to `gevp_h5_out_claude/` (new groups `C2Bp0`, `C2Bp0ss`). Jackknife with the
  project bin sizes (`project_jackknife_binsizes`; check against the gevp config stride).
- $m_\text{eff}$ and ratio $C^{(0)}/C_B^2$ per source op; rectangular GEVP (left column);
  $\Delta E_0$ per mass; compare with the September numbers. $M_B$ cross-check with the
  "baryons" session.

### Chunk 4b design (proposed 2026-12-15, awaiting user)

**Source classes** (strict equivalence: translations by $\{0,L/2\}^3$ keep $a\oplus b$; $C_{4h}$ about $z$
maps $x\leftrightarrow y$), per source set $s$, by $d=a\oplus b$ (corner bits $x,y,z$):

| class | $d$ | #pairs | meaning |
|---|---|---|---|
| E$\perp$ | 1, 2 | 8 | edge $L/2$ along $x$ or $y$ |
| E$\parallel$ | 4 | 4 | edge $L/2$ along $z$ (spin axis) |
| Fxy | 3 | 4 | face diagonal in the $xy$ plane |
| Fz | 5, 6 | 8 | face diagonal containing $z$ |
| B | 7 | 4 | body diagonal |

$\bar C_{r,(s,\kappa)}(t)=\frac{1}{N_\kappa}\sum_{(a,b)\in\kappa}C_{r,(s,a,b)}(t)$ -> 2 sets x 5 classes = 10 source ops.

**Sink rows** $r$: $P=0$ sink x 4 kinds (point, $w=2,3,4.5$) = 4 rows; fixed-point corner pairs
$\{0,1\},\{0,3\},\{0,7\}$ x 4 kinds = 12 rows. Two analyses: (A) $P=0$ rows only (4 x 10), (B) all 16 rows (16 x 10).

**Rectangular GEVP (user's note, left column).** $C(t)=g\,\Lambda(t)\,\tilde g^\dagger$ with $C$ of size
$n_\text{snk}\times n_\text{src}$; solve in source space
$$C(t_0)^+\,C(t)\,v_n=\lambda_n(t,t_0)\,v_n,\qquad E^\text{eff}_n(t)=\log\frac{\lambda_n(t,t_0)}{\lambda_n(t+1,t_0)},$$
$C(t_0)^+$ = Moore-Penrose pseudo-inverse (SVD, cut of small singular values = knob). Number of levels
$\le\min(n_\text{snk},n_\text{src})$; keep the lowest $N$ (knob, start $N=2$-3). Level ordering by
eigenvalue at each $t$ (eigenvector matching if crossings appear).

**Threshold shift.** $\Delta E_0^\text{eff}(t)=E^\text{eff}_0(t)-2\,m^\text{eff}_B(t)$, $m_B$ from the
single-baryon $C_B$ (choice: same sink kind as the dominant row, or a single-baryon GEVP over
sink kinds x sets), jackknife with the project bins (heavy m0.2-0.4: 4 configs; m0.1: check stride).
Plateau windows chosen by the user per figure.

### Chunk 5 -- Step 2: at-rest shells $p^2=1,2,3$
Files: `two_baryon_momblock_claude.h`, `two_baryon_mom_contract_claude.cc`, test, run script, notebook
- Add FFT path (`FFT_dim_mask` over x,y,z, as `baryon_variants_mom_corr_claude.cc:345`), store per
  config `C2Bmom_set<s>_pair<ab>` flattened [Np][T] for half-shell representatives with
  $p^2\le p^2_{\max}$, and `CBmom_set<s>_corner<Y>` [Np][T] for all $p^2\le p^2_{\max}$ (default 4,
  33 momenta) + `momenta` table. Shell average in python.
- Validation: $\mathbf p=0$ entry == Step-1 $C^{(0)}$; brute force for $\mathbf p=\pm e_z$ on cold.
- Analysis: sinks {P0, shell1, shell2, shell3} x {point, smeared} vs sources -> GEVP, 2-4 levels;
  $E_B(p^2)$ dispersion from `CBmom`.

### Precision target and what reaches it (estimate 2026-12-16, user request)

Threshold level (note Sec. 3.2, Luescher), lattice units, $L=24$:
$$
\Delta E_0=\frac{4\pi a}{M_B L^3}\Big[1-c_1\frac aL+c_2\frac{a^2}{L^2}\Big],\qquad c_1=-2.837297,\ c_2=6.375183 .
$$
Natural size of $a$: the interaction range $\sim 1/m$ of the lightest exchanged state, the $0^{++}$ glueball
(`grid_claude/p0_mass_summary_claude.md`), i.e. $|a|\sim 1.5$-$2$; $|a|\sim L/3$ would be strong interaction.

| ens | $M_B$ | $m_{0^{++}}$ | $1/m_{0^{++}}$ | $E_1^\text{free}-2M_B$ | $\Delta E_0(a{=}-2)$ | $\Delta E_0(a{=}2)$ | $\Delta E_0(a{=}5)$ | $\Delta E_0(a{=}8=L/3)$ |
|---|---|---|---|---|---|---|---|---|
| m0.2 | 1.958 | 0.704 | 1.4 | 0.0348 | -0.0008 | +0.0012 | +0.0043 | +0.0099 |
| m0.3 | 2.451 | 0.479 | 2.1 | 0.0279 | -0.0006 | +0.0009 | +0.0035 | +0.0079 |

**Targets.** Sign of a natural-size $a$ ($|a|\approx2$) at $2\sigma$: $\delta(\Delta E_0)\approx5\times10^{-4}$.
Strong interaction ($|a|\gtrsim L/3$): $\delta(\Delta E_0)\approx3\times10^{-3}$. Repulsive levels lie in
$0<\Delta E_0<E_1^\text{free}-2M_B$ (0.034 / 0.028).

**Current precision per time slice ($t\approx12$-16).**
- GEVP route ($E_0^\text{GEVP}-2M_B$): $\approx0.03$ (dominated by $E_0$; own $M_B$ from the 8-corner $C_B$ is $\pm0.004$).
  Frames, if independent: $0.03/\sqrt{N_f}$: $N_f=2$: 0.021, 8: 0.011, 32: 0.005. Cannot reach $5\times10^{-4}$.
- RATIO route (new, measured): $R(t)=\sum_{(a,b)}C^{P=0}_{2B,(a,b)}(t)\big/\sum_{(a,b)}576\,C_B^a(t)C_B^b(t)$ (same sink kind and
  source set; $576\,C_B^aC_B^b$ is exactly the direct term of $C_{2B}$), $\Delta E^\text{eff}(t)=\log R(t)/R(t+1)$.
  Errors $5\times10^{-4}$-$2\times10^{-3}$ at $t=10$-16 (point sink), 10-30x smaller than the GEVP route: correlated
  fluctuations cancel. Values small positive and STILL RISING with $t$ (m0.2 +0.005 -> +0.014, m0.3 +0.002 -> +0.006,
  $t=10\to22$): no plateau yet; the excited-state systematics of the ratio (single-baryon excited states in the
  denominator, two-baryon excited states in the numerator) now dominate. With frames the ratio error would drop
  by a further $\sim1/\sqrt{N_f}$.
=> The lever is the ratio (correlated cancellation), not more frames. Frames become useful once the ratio
systematics are under control (they shrink the late-$t$ errors where the plateau must be read).

### Chunk 6 -- more source points per config ("frames"), m0.3 first (user 2026-12-16)
Files: `point2all_prop_dumper_claude.cc`, `two_baryon_mom_contract_claude.cc`,
`test/run_two_baryon_frames/run_q00_frames_flux_claude.sh` (new), `test/run_two_baryon_mom/run_two_baryon_mom_flux_claude.sh`,
`grid_claude/gevp_h5_claude.py`, `grid_claude/rsync_pull_gevp_claude.sh`, notebook (frame average).

**Why.** Measured (plan log 2026-12-16): single-baryon errors drop like $1/\sqrt{8}$ over the 8 corners and
two-baryon errors like $1/\sqrt{\#\text{disjoint pairs}}$ -> the noise is source-sampling limited; more source
points per config reduce it ~$1/\sqrt{N_\text{frames}}$.

**Frame = translated copy of the whole 8-corner source geometry.** Origin $r=(x_0,y_0,z_0,t_0)$, corners
$r+\{0,L/2\}^3$ at time $t_0$. A lattice translation maps every operator (source pair, $P=0$ sink, fixed-point sink,
smearing) onto itself, so each frame measures the SAME correlator matrix; frames are averaged per config (no new
operator classes). Both user options are frames:
- time frames: $r=(0,0,0,t_0)$, $t_0\in\{12,24,36\}$ (independent gauge regions; antiperiodic BC: a baryon of 4
  quarks / two baryons of 8 quarks wrapping the time boundary get $(-1)^4=+1$, so no sign; verified on data);
- spatial frames: $r=(L/4,L/4,L/4,0)=(6,6,6,0)$, the body-centre shift: nearest old corner at distance
  $6\sqrt3\approx10.4$ (same time slice, possibly more correlated -> measured in the pilot).

**Code.**
1. Dumper: `--origin x y z t` (default 0 0 0 0) -> source points $r+$corner offsets (mod $L$); stored in
   `PropRecord.srcCoord` as now. Cold self-test unchanged.
2. Contraction: read the origin from the records (corner 0 coordinates; assert the other 7 are origin+offset).
   Time: correlators rolled to $t-t_0$ (mod $T$). $P=0$ sink and $C_B(\mathbf p=0)$: spatial sums, no spatial shift
   needed. Fixed-point sinks: sink corners translated by the spatial origin. `meta.origin` written.
3. Flux: new `run_q00_frames_flux_claude.sh` (any ENS, M5 = sea table, `--env=ORIGIN="x y z t"`, `SRC`,
   output `two_baryon_2448_<ens>[_point]_o<x>_<y>_<z>_<t>/`); mom script gets `FRAME` -> dump dirs + OUTDIR
   `obs_twobaryon_mom_2448_<ens>_o<x>_<y>_<z>_<t>/`.
4. Aggregator: `--mom` stacks frames into an extra axis (`twobaryon_mom_<ens>.h5` gets `frames` + arrays
   [conf, frame, ...]); notebook averages frames per config BEFORE binning (knob FRAMES).

**Validation.** Cold $8^4$: frame (2,2,2,3) vs frame 0: all correlators identical after the shift (cold gauge is
translation invariant) to ~1e-12. Real data: frame-averaged vs single-frame errors.

**Pilot (m0.3, 88 cfgs).** Frames (0,0,0,24) [time] and (6,6,6,0) [space], both source sets: 2 x 2 x 88 dumps
(~70 s each on 8 nodes, ~7 h; ~240 GB) + contractions. Measure the error gain of each frame type separately, then
decide the full frame set (e.g. 4 time x 2 space = 8 frames) and roll out to m0.2 (and m0.1/m0.4 after the
$M_5=1.8$ re-dump).

- 2026-12-16 Chunk 6 step 1 (user: "submit what we can now", m0.3 pilot first): dumper `--origin x y z t`
  (`point2all_prop_dumper_claude.cc:250-282`, corners = origin + {0,L/2}^3 mod L; default 0 0 0 0 identical; cold +
  non-zero origin writes ColdConfig.o<x>_<y>_<z>_<t>.prop.lime); launcher
  `test/run_two_baryon_frames/run_q00_frames_flux_claude.sh` (ENS/SRC/ORIGIN required, M5 sea table, out
  two_baryon_2448_<ens>[_point]_o<x>_<y>_<z>_<t>/). Local cold check `Grid_sdm_build/tmp_claude.sh` ->
  `frames_origin_check_claude.log` (frame (2,2,2,3) P=0 + CB == frame 0 rolled by 3). Contraction frame support
  (time roll, fixed-point sink translation, meta origin) = step 2, to do while the dumps queue.

- 2026-12-16 Chunk 6 step 1 DONE: cold check frames_origin_check_claude.log PASSED (frame (2,2,2,3) P=0 + CB == frame 0
  rolled by 3, 4e-10). m0.3 pilot SUBMITTED by user (4 jobs, -t 150m, dumper rebuilt on tuo).
- 2026-12-16 Chunk 6 step 2 CODED: contraction reads the origin from the records (asserts one translated frame),
  translates fixed-point sink corners (`cornerCoordO`), writes every series in t - t_origin (`rollT`), meta `origin`;
  self-checks use the natural scale sum_S|D_S D_Sbar| (header `HostDet8AbsSum`) -- the step-1 "FAILED rel=1" was
  0-vs-1e-53 noise on untranslated free-field fixed-point sinks. Mom launcher `FRAME=o<x>_<y>_<z>_<t>` knob.
  Local test `Grid_sdm_build/tmp_claude.sh` -> `frames_contract_check_claude.log` (cold frame 0 == old binary,
  cold frame (2,2,2,3) == frame 0 for ALL datasets incl. fixed-point, lat.1000 frame 0 == old). Pending user run.
  NEXT (user): ratio method.
- 2026-12-16 Chunk 6 step 2 VALIDATED (`frames_contract_check_claude.log`): cold frame 0 new == old binary (0), lat.1000
  frame 0 new == old (0), all SELF-CHECKs PASSED (<=1e-14); cold frame (2,2,2,3) == frame 0 for all 240 datasets at
  <=4e-10 relative to the family max (the script's per-dataset "FAILED" = 14 free-field fixed-point datasets that are
  identically 0, |C|~1e-50, noise/noise). Ready: commit .cc/.h/launcher, rebuild contraction on tuo, FRAME jobs after
  the pilot dumps.

### Chunk 7 -- ratio method (user 2026-12-16)
Files: `grid_claude/analyze_two_baryon_p0_claude.ipynb` (new cells inserted after the window table; existing cells
untouched).

At $P=0$ the direct (no quark exchange) term of the pair correlator is exactly the product of the two single-baryon
correlators from the same corners, same sink kind $k$ and source set $s$:
$$
C^{P=0}_{2B,(a,b)}(t)=576\,C_B^a(t)\,C_B^b(t)+\text{exchange}(t),\qquad
R_{k,s,\kappa}(t)=\frac{\sum_{(a,b)\in\kappa}C^{P=0}_{2B,(a,b)}(t)}{\sum_{(a,b)\in\kappa}576\,C_B^a(t)C_B^b(t)},\qquad
\Delta E^\text{eff}(t)=\log\frac{R(t)}{R(t+1)} .
$$
Numerator and denominator are averaged per jackknife sample (ratio of averages), so correlated gauge noise cancels
(measured errors $5\times10^{-4}$-$2\times10^{-3}$ at $t=10$-16, 10-30x below the GEVP route).

Steps (one plot per cell):
- R1. Plain ratio per (sink kind $k$, source set $s$, class $\kappa$) and the all-pair average: $\Delta E^\text{eff}(t)$ for
  the 4 sink kinds (source set and class fixed) and for the 2 source sets; different operators must reach the SAME
  plateau, so their spread at a given $t$ is the excited-state systematic.
- R2. GEVP-weighted ratio, $P=0$ rows only (the direct term is only available for $P=0$ sinks): weights $w_k$ (sink
  kinds) and $v_{s\kappa}$ (sources) from the GEVP at a reference time $t_\text{ref}$, then
  $R_w(t)=\sum w_kv_{s\kappa}C^{P=0}_{2B}/\sum w_kv_{s\kappa}\sum_{(a,b)\in\kappa}576\,C_B^aC_B^b$ (exact direct-term
  denominator for the projected operator).
- R3. Constant (plateau) fits of $\Delta E^\text{eff}$ over user-picked windows (no multi-exponential fits); correlated
  jackknife; one table per ensemble. Luescher conversion to $a$ (note Sec. 3.2) once the plateau is established.

Open questions: (Q1) R2 weights: GEVP of the $P=0$ rows only is rank ~1 (singular values 1, 3e-3, ...), so $w$ is
essentially the dominant sink direction; take $w,v$ from the rank-1 SVD of $C(t_0)$ of the P=0 block, or from GEVP B
restricted to its P=0 rows? (Q2) Which $t_\text{ref}$ (default $t_0=2$)?

- 2026-12-16 Chunk 7 R1 DONE: 6 cells inserted after the window table in `analyze_two_baryon_p0_claude.ipynb` (markdown,
  compute RATIO[(k,s,group)], 3 plots ratio_{sinks,sources,classes}_<ens>_claude.png, table). Ratio Delta E_eff (point
  sink, smeared src, all pairs): m0.2 rises 0.0003 (t2) -> ~0.011-0.014 for t>=15 (t15..21: .0109(21) .0117(19) .0108(20)
  .0102(22) .0143(28) .0139(35) .0142(42)); m0.3 rises -> ~0.005-0.006 for t>=14 (t14..22: .0049(7) .0052(9) .0054(12)
  .0063(10) .0065(14) .0061(14) .0059(20) .0054(24) .0061(26)). All sink widths / both source sets agree at late t
  within errors; approached from BELOW. Rough Luescher (first terms): m0.3 dE=0.006 -> a~7; m0.2 dE=0.013 -> a~9
  (a/L~0.3-0.4, expansion marginal; repulsive). PRELIMINARY: windows + fits by the user (R3).

- 2026-12-16 Chunk 7 R2 DONE (4 cells after the R1 table): weights fixed from the mean, both options shown
  (`svd` = rank-1 SVD of the normalised 4x10 P=0 block at t_ref=t0=2; `gevp` = GEVP B ground-state source vector at
  t_ref=t0+2, sink weights = overlaps C(t0)v on the 4 P=0 rows). FINDING: in raw units both sink-weight vectors are
  ~100% the w=4.5 smeared sink (other kinds 1e-9..1e-20: different smearings differ by many orders in normalisation),
  so R2 = widest-smearing sink x optimised source combination. It reaches its plateau EARLIER (m0.2 ~0.007-0.016 from
  t~7-9; m0.3 ~0.004-0.01 from t~7) than R1 (t~14-15) but is 3-4x noisier; late values agree with R1 (m0.2 ~0.012,
  m0.3 ~0.006) -> supports R1's late plateau as the ground state (no operator dependence). Plots ratio_R2_<ens>_claude.png.
  Possible next: source-only GEVP weights with the point sink (less noise).
- 2026-12-16 R2 variant "gevp-src point-snk" (user): GEVP source vector + point sink only -> IDENTICAL behaviour to R1
  plain point sink (same slow rise to t~14-15, same 1e-3 errors; m0.2 ~0.010-0.011, m0.3 ~0.006-0.007 late). So the source
  combination barely matters; the earlier plateau of R2 comes from the w=4.5 SINK smearing (R1 table, s0 w4.5 also
  rises early). Trade-off: smeared sink = early plateau + noise, point sink = late plateau + small errors; same values.
- 2026-12-16 R3 fit cell appended (user: "what matters is the number after the plateau fit"): FIT_WIN[(ENS, operator)] =
  (t1, t2) set by the USER; constant fit = fixed-weight (1/sigma_t^2) mean applied per jackknife sample, jackknife error,
  chi2/dof(diag) indicative; leading-order Luescher a per sample. Operators: "R1 point", "R1 w4.5", "R2 gevp",
  "R2 gevp-src point-snk". Waiting for windows.
- 2026-12-16 USER: 4 parallel agents to study variations (gevp, ratio, operators, plateau) in
  `grid_claude/two_baryon_variations_claude/<agent>/` (shared brief BRIEF_claude.md); goal = minimal most effective
  independent operator set. Plateau criterion from the qed3 organizer = auto-fit-range rule (t_max only; t_min by hand;
  band test adapted to dE+2M_B for ratios, flagged). USER: for the ratio use a CONST + EXP fit, dE_eff(t) = dE + A e^{-delta t},
  t_min where the slope is clearly visible (study later); our reading "on the effective energy" flagged.

- 2026-12-16 CRITICAL FINDING (operators agent, verified here): the ratio dE_eff is SOURCE-CLASS DEPENDENT. Point sink,
  const fit [14,22]: m0.2 E-group (edges, 12 pairs) 0.0209(33) vs FB-group (faces+body, 16 pairs) 0.0044(15), 4.8 sigma
  (smeared src); m0.3 0.0106(12) vs 0.0018(8), 6.5 sigma. Edge pairs keep RISING to t=22 (no plateau); F and B stay
  ~0.000-0.002. => the all-pair R1 numbers (0.011 / 0.006) and the Luescher a ~9 / ~7 are NOT quotable (average of
  disagreeing curves; mirage situation, Iritani et al.). Shell-1 hypothesis (corner-geometry overlap sum_n (-1)^{n.d}:
  E +2, F -2, B -6 per pair; E+F cancels shell 1) TESTED: E+F is just intermediate and still rising -> not (only) shell-1
  contamination; cause unknown. Plateau agent: const+exp on point sinks unconstrained (delta -> 0), constant fits
  [14,22] (all pairs) m0.2 0.0112(15), m0.3 0.0055(7); band test never cuts (t_max=22). Options: wait for ratio /
  ratio_gevp agents; frame pilot statistics; Chunk 5 shell sinks. USER: log + wait, then one summary PDF.

- 2026-12-16 ALL AGENTS DONE; summary PDF `grid_claude/two_baryon_variations_claude/two_baryon_variations_summary_claude.pdf`
  (17 p., script make_summary_pdf_claude.py). ratio: geometry split edge vs face 4-8 sigma [12,22], 2-5 sigma [16,22] for every
  sink/source; normalised-unit weights = raw (w4.5 still dominates); noise factor 5-67x vs non-ratio, 1.5-3.4x vs correlated
  E_2B-2E_B. ratio_gevp: only 2 directions (smeared vs point source), GEVP(C)=GEVP(D), level 1 = single-baryon excitation
  (+0.3-0.45), nothing gained by GEVP/rebasing at point sink. operators: E vs FB groups, ~6/40 independent ops, greedy picks
  point sink; minimal set proposal = point sink x one source set x {E, FB} separately (+ w4.5 cross-check). plateau:
  autowin module plateau/autowin_claude.py; const+exp undetermined at point sink. Open: cause of the geometry split.

- 2026-12-16 R5 (user: EDGE source pairs only, rebased ratio C2B_reb/(C_B_reb)^2): 4 notebook cells appended. Numerator =
  rebased ground state of the edge-pair P=0 matrix 4 sinks x {smeared, point} (rank 2, sing. values 1, 0.33-0.45),
  denominator = rebased single-baryon 4x2 (8 corners). Result: errors 0.006-0.06, 5-10x LARGER than the plain edge ratio
  (0.001-0.007); values scatter (negative at t<=6, ~0.01-0.03 at t=7-18), insensitive to (t0,treb) in {(2,4),(3,6),(4,8)}.
  Reason: independent projections of numerator and denominator lose the exact direct-term cancellation. Matched variant
  (same fixed vectors on C and on its direct term D, edge only) offered, not done.

- 2026-12-16 USER: "plain ratio looks the best"; constant fits, windows m0.2 [13,19], m0.3 [14,20] (last notebook cell,
  FIT_WIN_USER). Plain ratio EDGE pairs (point sink, smeared src): m0.2 dE = 0.0201(28) chi2/dof 0.23, m0.3 0.0105(11)
  chi2/dof 0.03; all-28-pair reference: m0.2 0.0106(14), m0.3 0.0055(7). Leading-order Luescher a: edge 11.4(7) / 9.3(5),
  all 8.3(6) / 6.6(5) -- a/L 0.3-0.5, expansion not converged. Caveat stands: edge vs face/body disagree.

- 2026-12-16 tuo: M5=1.8 re-dumps VERIFIED (m0.4 113+113, m0.1 92+92, all M5=1.8, records=8, FAILED 0); m0.1/m0.4
  contractions released. Frame pilot: 3 jobs 88/88; smeared (6,6,6,0) 78/88 (3 'FAILED' = binary wall blocker 1.2xTPT
  refused, + 7 not started) -> resubmit + rerun frame contraction (skip-if-exists). Aggregator frame support DONE:
  gevp_h5_claude.py --mom regex accepts _o<x>_<y>_<z>_<t> -> separate twobaryon_mom_<ens>_o..._.h5 (attr frame);
  frame-0 output unchanged (verified bitwise).

- 2026-12-18 FRAME PILOT INVALID: the m0.3 "frame" dumps are copies of frame 0 (aggregated arrays identical, records at
  coord (0,0,0,0), dump logs lack 'source frame origin'): the tuo dumper binary (08:15:38 PST 12-16) was compiled from the
  pre-commit source (commit 9d4bda3 08:14:50 PST) -> --origin ignored. m0.1/m0.4 M5=1.8 redumps unaffected (M5 positional).
  Local duplicates moved to grid_claude/archive_frames_dup_claude/; tuo: user mv -n to /p/lustre5/matsumoto5/archive_frames_dup/,
  rebuild, pdebug guard config (CLIST=1000, check log origin), then resubmit 4 dumps + 2 contractions. Launcher now aborts if the
  dumper's reported origin != requested (needs git pull on tuo). Also aggregated 12-18: m0.1 92 / m0.4 113 at M5 1.8, PASSED.
- 2026-12-18 GS-FRACTION (5 notebook cells): ground-state fraction f(t=3) of the rank-2 GEVP ground level per sink width
  (smeared src): single baryon w0/2/3/4.5 = 0.16/0.92/0.97/1.00 (m0.2), two-baryon P=0 -8.7/0.80/0.95/1.00; same on m0.3;
  quadratic interpolation peaks ~4.1 but f saturates at 4.5 -> optimal smearing width ~4-4.5 (source w=3 suboptimal) for
  the full-spin dumps; finer sink scan (5, 5.5, 6) optional.

- 2026-12-18 m0.1/m0.4 (M5=1.8) ratio by separation (script grid_claude/two_baryon_ratio_geometry_claude.py <ens> <bin>;
  plots ratio_geometry_<ens>_claude.png): m0.1 (4 bins of 20): ALL groups rise without plateau to t~14-18 (edge 0.05 at
  t=14, all 0.02-0.03, face 0.01-0.04 late), errors blow up beyond t~15 -> no plateau. m0.4 (28 bins of 4): edge rises
  slowly to ~0.005 by t=19-22, face/body ~0 (|dE|<1e-3), all ~0.0015-0.002. Same edge-vs-rest pattern, smaller at heavier
  mass; m0.1 much larger shifts. Frame pilot redo submitted (guard PASSED: log origin (0,0,0,24)).

- 2026-12-18 USER: all frames 6(n1,n2,n3,0), n_i in {0,1}, for m0.3 NOW ("quarter-distance" data). With frame 0 and (6,6,6)
  these 8 frames cover the spacing-6 sublattice {0,6,12,18}^3 (64 source points/config). Submission snippet given (12 dumps +
  6 same-frame contractions, afterok per frame). Cost ~160 node-h, ~720 GB. Short separations (6 along x/y, 6 along z,
  8.5, 10.4) need a CROSS-FRAME contraction option (pairs a in frame A, b in frame B; direct term 576 C_B^{A,a} C_B^{B,b}):
  to be written + cold-checked (proposed, awaiting go).

- 2026-12-18 CROSS-FRAME mode CODED: contraction `--srcB <frame-B q00>` per set -> C2Bx_sk<k>_set<s>_A<a>_B<b> (64 pairs,
  P=0 sink), CBA_/CBB_ single baryons, meta originB, same t0 asserted; same-frame sections skipped in cross mode. Launcher
  knob FRAMEB (out obs_twobaryon_mom_2448_<ens>_x<A>_<B>/). Local cold test Grid_sdm_build/tmp_claude.sh ->
  cross_frame_check_claude.log (B=A regression vs same-frame pairs, a==b zero, B=(2,0,0,0) brute force). Aggregator support
  for x-dirs still TODO. Git: user allows Claude to commit/push during the holidays (memory feedback_git_holidays).

### Chunk 8 (APPROVED 2026-12-31: "Go ahead") -- separation GEVP: relative-separation $P=0$ sink

Motivation: the quarter-distance check (`grid_claude/scattering/quarter_distance_claude/quarter_distance_m03_claude.md`)
shows that source pairs at separation $r=6$ approach $\Delta E$ from above and $r\ge12$ from below; the user asks whether
all separations can enter ONE GEVP.

Obstacle: today every source pair is contracted with ONE sink, $B(\mathbf p=0)B(\mathbf p=0)$. A GEVP needs a matrix
$C_{ij}(t)=\langle O_i(t)\,\bar O_j(0)\rangle$; with a single sink row the matrix has rank 1 (no GEVP).

Fix: a sink family labelled by the relative separation $\mathbf r$, projected to total momentum zero,
$$
O_{\mathbf r}(t)=\sum_{\mathbf x}B(\mathbf x,t)\,B(\mathbf x+\mathbf r,t),
\qquad
C_{\mathbf r,(a,b)}(t)=\sum_{\mathbf x}\sum_S\epsilon_S\,D_S^{(a,b)}(\mathbf x,t)\,D_{\bar S}^{(a,b)}(\mathbf x+\mathbf r,t),
$$
i.e. the same 70 Laplace blocks $D_S$ as the $P=0$ sink, but CORRELATED in $\mathbf x$ instead of summed separately. For all
$\mathbf r$ at once by FFT: $\sum_{\mathbf x}f(\mathbf x)g(\mathbf x+\mathbf r)=\mathcal F^{-1}[\,\tilde f(-\mathbf p)\,\tilde g(\mathbf p)\,](\mathbf r)$.
This is the two-baryon Nambu-Bethe-Salpeter wave function of HAL QCD (N. Ishii, S. Aoki, T. Hatsuda, PRL 99 (2007)
022001, nucl-th/0611096); $\mathbf r$ summed over the full volume reproduces the existing $P=0$ sink (check).
Store orbit averages over the cubic group (shells $|\mathbf r|$ = 0, 6, 8.5, 10.4, 12, ... or all $O_h$ orbits within
the box) per source pair, kind, set.

Matrix: sinks = shells $r'$ (e.g. 6, 8.5, 10.4, 12, 13.4, 17), sources = source-pair classes $r$ (same-frame + cross-frame
pairs) -> $C_{r'r}(t)$, square, not hermitian (point/smeared asymmetry) -> the user's left-column GEVP
($C(t_0)^+C(t)v=\lambda v$, asymm_gevp.pdf) or a smeared sink with the same w as the source for near-hermiticity.
Ground level -> $E_0$; RATIO version: rotate numerator and use $576\,C_BC_B$ of the same pairs, or GEVP energy minus
$2M_B$ with jackknife.

Cost: per (source pair, kind, set, t): 70 3D FFTs of $24^3$ + 35 products + inverse FFT -> GPU minutes per config for the
64 cross pairs; reuses the q00 dumps on lustre5 (frames + cross frames, m0.3 complete). New code: a sink mode in
`two_baryon_mom_contract_claude.cc` (FFT correlation + orbit averaging), cold-config brute validation, tuo run.
Files: `two_baryon_mom_contract_claude.cc`, `two_baryon_momblock_claude.h`, launcher, aggregator, notebook.
Open: shell set; sink smearing; store all orbits vs a list; same-frame pairs only first (no cross needed) as a pilot.

Implementation design (2026-12-31):
- Correlation by FFT (Grid `FFT::forward` $=\sum_{\mathbf x}e^{-i\mathbf p\cdot\mathbf x}$, `backward` includes $1/V$):
  $$\sum_{\mathbf x}D_S(\mathbf x)D_{\bar S}(\mathbf x+\mathbf r)=\mathcal F^{-1}_\text{bw}\big[\,\overline{\mathcal F(\overline{D_S})}\;\mathcal F(D_{\bar S})\,\big](\mathbf r),$$
  accumulated in momentum space over the 35 complement pairs $\{S,\bar S\}$ (both orders, 4 forward FFTs per pair),
  ONE backward FFT per (source pair, kind, set), spatial mask $\{1,1,1,0\}$. $C_{\mathbf r}=C_{-\mathbf r}$ by construction.
  Normalisation: $C_{\mathbf r}(t)=24^4\sum_{\mathbf x}\sum_S\epsilon_S D_S D_{\bar S}$, so $\sum_{\mathbf r}C_{\mathbf r}(t)=C_0(t)$ (P=0 sink)
  = per-pair SELF-CHECK in the binary.
- Orbit reduction on the host (single rank, as production): minimum-image $|r_\mu|\le L/2$, sorted triple
  $(n_1\le n_2\le n_3)$ = cubic-group orbit label; $L=24$: 455 orbits. Store orbit SUMS (+ multiplicities in meta).
- Sources: per SOURCE CLASS (pairs grouped by $|\mathbf r_\text{src}|^2$ from the actual source coordinates, so
  same-frame and any cross frame use one rule), summed over the pairs of the class; meta lists class $r^2$ and pair
  counts. Single baryons for the ratio denominators are already in the files (CB / CBA / CBB).
- Output: datasets `RS_sk<k>_set<s>_cls<c>` (vector<Complex>, orbit-major, nOrb x T) + meta `rsOrbitFlat`, `rsOrbitMult`,
  `rsClassR2`, `rsClassNpair`. ~4 MB/config/dir with 4 kinds x 2 sets.
- Validation: cold $8^4$ brute force $\sum_{\mathbf x}\det Q(\mathbf x,\mathbf x+\mathbf r)$ at a few $(\mathbf r,t)$ (`--brute`),
  self-check $\sum_\text{orbits}=C_0$ per pair, regression of the existing datasets (unchanged); lat.1000 timing.
- Cost estimate: 140 FFTs ($24^3\times48$, spatial) per (pair, kind, set); cross dir 64 pairs -> minutes per config per
  (kind,set); all 8 m0.3 dirs ~ 20-30 node-h (kinds/sets to be chosen).

Sub-chunks:
- 8a header: `OrbitMap` (orbit labels/multiplicity) + `TwoBaryonBlocks::RelSepAccumulate` (FFT correlation, momentum-space
  accumulation) + host orbit reduction. Files: `two_baryon_momblock_claude.h`.
- 8b driver: `--relsep` (+ kind/set selection), source classes, per-pair self-check, HDF5 output, `--brute` relsep check.
  Files: `two_baryon_mom_contract_claude.cc`.
- 8c local tests: cold $8^4$ same-frame + cross (brute, self-check, regression), lat.1000 timing. Files: `tmp_claude.sh`.
- 8d tuo: launcher knob `RELSEP=1` (new out dirs `obs_twobaryon_rs_2448_*`), pdebug 1 config, production chains on the
  m0.3 frame-0 + cross dirs. Files: `run_two_baryon_mom_flux_claude.sh`.
- 8e analysis (via the llnl session while pulls are blocked): $C_{r'r}(t)$ matrix (sink orbits/shells x source classes,
  not square in general, not hermitian), the user's ASYMMETRIC left-column GEVP (asymm_gevp.pdf):
  $C(t_0)^+C(t)\,v=\lambda v$ with rows+columns normalised at $t_0$ and a truncated SVD for the pseudo-inverse (as in
  the Dec-15 GEVP study); ground level vs $2M_B$ (and ratio form). Files: `grid_claude/scattering/relsep_gevp_claude.py`.

USER DECISIONS (2026-12-31): sink kinds = POINT ONLY to start ("trial and errors depending on the result"); source sets =
BOTH (smeared w=3 + point); pilot = m0.3 frame 0 + 3 cross frames (6,0,0,0), (6,6,0,0), (6,6,6,0).

### DEFERRED TODO -- two-baryon spin channels (user 2026-12-16)
"Baryons with nontrivial spin configurations -- say 1-, and their mixture": BB (S=0,2), BB* (B* = 1^- baryon), B*B*,
coupled J^P=1^-. Draft plan `two_baryon_spin_channels_impl_plan_claude.md` (needs full-PD corner propagators, ~4x solves,
~2 TB/ensemble stored or on-the-fly). User: "Mark this as a TODO. We wait for the m0.3." Open: channel order, storage,
1^- operator choice. 2026-12-17 (George via the user): spin dependence -> S=0 (0^+) BB channel is the FIRST priority.

### DEFERRED TODO -- light ensembles m0.01 / m0.05 (user 2026-12-16, relayed by the Global organizer)
"Once the method is fixed, we should do the m0.01 and 0.05." Trigger: the user's go after the statistics/method work
(ratio method, windows, frames) is settled. Nothing to do now.
- Ensembles: m0.01 (b10p800) and m0.05 (b10p840), sea M5 = 1.5 (valence 1.5).
- New q00 8-corner dumps needed (none exist for light masses; the bvar full-PD dumps are origin-only).
- Extend ENS in the dump launchers (`run_q00_frames_flux_claude.sh`/re-dump style, frame 0 = origin 0 0 0 0 needs a
  frame-0 dump path) and in `run_two_baryon_mom_flux_claude.sh`; contraction + aggregation (`gevp_h5_claude.py --mom`,
  SEA_M5 default 1.5 already right); jackknife bins m0.01 20, m0.05 10 (project rule).
- Config set: Sungwoo's configs with the thermalization cuts used elsewhere (m0.01 traj >= 160, m0.05 traj >= 500)
  unless the user says otherwise.
- Cost estimate before submitting: light solves much more expensive (m0.01 especially; deflation question).

### Later (not in this plan)
Luescher: threshold expansion for $a$ from $\Delta E_0$ (note Sec. 3.2), $q^*\cot\delta_0$ from the
excited levels; moving frames (parked below).

## Verification summary
Chunk 2 (a)-(d) on cold; real-config $m_\text{eff}(C^{(0)})\to 2M_B+\Delta E_0$ with
$|\Delta E_0|\lesssim0.02$ expected if the interaction is weak; Step-2 $p=0$ entry equals Step 1.

## CAVEAT: m0.1 and m0.4 are MIXED ACTION (found 2026-12-15, user to decide)
Sea parameters from Sungwoo's archived HMC XMLs (`grid_claude/sungwoo_xml_params_claude.txt`, one
parameter set per stream, Ls 16, b 1.5, c 0.5 everywhere): sea $M_5=1.8$ for m0.1 (b10p865) and m0.4
(b11p045); $M_5=1.5$ for m0.2 (b10p990), m0.3 (b11p035), m0.05, m0.01. Every q00 dump (all two-baryon /
single-baryon data here, September and now) used VALENCE $M_5=1.5$ (PropRecord / meta `M5`).
=> two-baryon data UNITARY at m0.2, m0.3; MIXED ACTION (valence 1.5 on sea 1.8) at m0.1, m0.4.
**USER DECISION 2026-12-15 (relayed via Global organizer / baryons):** measurements on 24c m0.1 and m0.4
must use valence $M_5=1.8$ (= sea); everything else stays 1.5. The existing m0.1/m0.4 q00 dumps and all
two-baryon data built on them (Sept. gevp, the Dec. mom production) are NOT to be used; they must be
redone at 1.8. m0.2 and m0.3 are fine. No code edits until the user approves the redo.

Where $M_5$ enters (only the SOLVE matters; contraction drivers just copy it into metadata):
- `point2all_prop_dumper_claude.cc:141-166`: positional `<config> <M5> <mass> <outfile>` (argv[2]);
  cold default 1.5 at `:165`; Mobius operators at `:226,:231`; stored in PropRecord at `:473`.
- q00 production run script on tuo `test/run_prop_dumper/run_prop_dumper_flux_claude.sh` (written by the
  remote agent per `point2all_prop_dumper_remote_handoff_claude.md`; NOT in the local tree) -- passes M5
  positionally; must be 1.8 for b10p865 (m0.1) and b11p045 (m0.4).
- old v0 driver `test/run_two_baryon/run_two_baryon_flux_claude.sh:42` (`M5=1.5`, one value for all
  ensembles) and local smoke `test/run_two_baryon/run_claude.sh:16`.
- `two_baryon_gevp_contract_claude.cc`, `two_baryon_mom_contract_claude.cc`: no solve; M5 only read from
  the q00 PropRecord into `meta` (useful as the check that a redone dump is 1.8).
Redo scope (when approved): re-dump q00 for m0.1 (92 cfgs) and m0.4 (113 cfgs), both source sets
(smeared w=3 N=40 + point), at M5=1.8, into NEW dirs (no overwrite of the 1.5 dumps), then rerun
`run_two_baryon_mom_flux_claude.sh` with DUMP_SM/DUMP_PT/OUTDIR pointed at them. The Dec. 1.5 mom
outputs for m0.1/m0.4 stay on disk but are excluded from analysis.

**Redo scripts (written 2026-12-15, user runs; order = archive FIRST, then re-dump, then contraction):**
1. `test/run_two_baryon_redump/archive_M5wrong_remote_claude.sh` (oslic: lustre5 + lustre2; DRYRUN=1
   default; `mkdir -p` + `mv -n` only) -> `<base>/archive_M5wrong/<orig name>` for two_baryon_2448_<e>[_point],
   obs_gevp_2448_<e>[_point|_ss], obs_twobaryon_mom_2448_<e>, and the July two_baryon.* files of
   obs_nc4nf1_2448_b11p045_m0p4000. Dedicated archive dir (not a `_archive_M5wrong` sibling) because
   the rsync include 'obs_gevp_2448_*/' and the gevp_h5_claude.py regexes (\w includes '_') would
   re-match sibling names.
2. `grid_claude/archive_M5wrong_local_claude.sh` (DRYRUN=1 default) -> `grid_claude/archive_M5wrong_claude/
   <relpath>`: obs_gevp_2448 m0.1/m0.4 dirs, gevp_h5_out_claude gevp_/twobaryon_mom_ files, single-mass
   gevp_dE plots, props_2448_b11p045_m0p4000 (2 lime), gevp.1000.h5, gevp_mom.1000.h5, gevp_1000_*.png.
   (July two_baryon.*.h5 already moved with the meson session's obs_nc4nf1_..._archive_M5wrong.)
3. `test/run_two_baryon_redump/run_q00_redump_flux_claude.sh`: ENS m0p1000|m0p4000 only, M5=1.8, SRC
   smeared|point, -N 8 -n 32, --mpi 2.2.2.4 --split 1 1 1 4, CLIST = archived config set, refuses an
   output dir holding M5 != 1.8 dumps, logs stored M5 + record count per file; wall blocker env.
4. Contraction: `run_two_baryon_mom_flux_claude.sh` now skips dumps whose stored M5 != sea M5
   (M5_EXPECT 1.8 at b10p865/b11p045); `gevp_h5_claude.py --mom` skips configs with valence M5 != sea
   M5 (tested: m0.4 1.5 file skipped). v0 `run_two_baryon_flux_claude.sh:42-43` M5=1.8 (old line commented).


## Decisions (user, 2026-12-15) -- former open questions
1. **Driver**: NEW file `two_baryon_mom_contract_claude.cc`; production driver untouched.
2. **Source pairs**: all 28 per set computed; python averages over the 5 strict classes.
3. **Sinks in the GEVP**: BOTH the $P=0$ sinks and the old fixed-point corner-pair sinks (point
   and smeared), in one rectangular $C(t)$, solved with the user's asymmetric-GEVP left column
   ($C(t_0)^+C(t)v=\lambda v$, levels in source space; #levels <= source rank). Caveat noted:
   the fixed-point rows (and the unprojected sources) carry the $P\ne0$ tower, so the $P=0$
   rows are what separates the threshold level; compare with the $P=0$-only GEVP. The new driver
   therefore also writes fixed-point sinks for ALL 28 source pairs (sink pairs = the 3 anchored
   class reps as in v1), so every sink row has the same source columns.
4. **Aggregation**: extend `grid_claude/gevp_h5_claude.py`.
5. **Data on tuo**: CONFIRMED 2026-12-15, `/p/lustre5/matsumoto5/two_baryon_2448_b*_m*[_point]/`
   92/93/88/113 `.prop.lime` per source set. No re-dump needed.

## Chunk log
- 2026-09-22: old Chunk 0 (irrep plan) written.
- 2026-12-15: plan rewritten (P=0 first, at-rest shells second); decisions 1-5 settled; Chunk 1 started.
- 2026-12-15: Chunk 1 CODED (not compiled; compile is Chunk 2). `two_baryon_momblock_claude.h`
  (`TwoBaryonBlocks`: 70-subset table, device kernel `Block`, `P0Sums`, `AssembleP0`, host
  `HostDet8`); `two_baryon_mom_contract_claude.cc` (all 28 pairs, sink kinds k: 0 = point +
  one per REPEATABLE `--sink-smear w N` (user: as many sinks as useful), datasets
  `C2Bp0_sk<k>_set<s>_pair<ab>`, `C2Bfp_sk<k>_snk<cd>_set<s>_pair<ab>`, `CB_sk<k>_set<s>_corner<Y>`,
  `meta` incl. `checkMaxRel`; built-in per-site Laplace vs Leibniz self-check `--check n`).
  Subset table / signs / P=0 factorisation verified in numpy (7e-16 vs brute double sum).
- 2026-12-15: Chunk 2 CODED, handed to user: driver `--brute` (host-LU double sum, pairs (0,1),(0,7),
  every sink kind; pair (a,a) = 0); `two_baryon_mom_check_claude.py` (regression vs old
  ColdConfig.gevp.h5 [same point cold q00, sink smear 2.0 20] and gevp.1000.h5 [point sink],
  set1 == set0, effective masses); `Grid_sdm_build/tmp_claude.sh` -> `two_baryon_mom_chunk2_claude.log`.
  Reuses existing 8^4 point cold `ColdConfig.prop.lime` (no re-dump). No local lat.1000 GAUGE config
  -> real-config smeared sink untested locally (tested on cold; real one on tuo in Chunk 3).
- 2026-12-15: Chunk 2 PASSED (`Grid_sdm_build/two_baryon_mom_chunk2_claude.log`). Cold 8^4: P=0 blocks vs
  brute double sum 5e-13 (point) / 6e-13 (smeared sink); pair (a,a) = 0 exactly; per-site Laplace vs
  Leibniz <= 5e-11; regression vs old ColdConfig.gevp.h5 (fixed-point + CB, both sink kinds) 6e-16;
  set1 == set0 exact. lat.1000 (m0.4, point sink): self-check 2e-14, regression vs gevp.1000.h5 1e-14;
  TIMING 2.5 s per (sink kind, set) for 28 pairs on TITAN V. One-config m_eff: P=0 sink tracks
  2 m_B (dE_eff fluctuates +-0.1 around 0 at t=6-14), fixed-point sink sits 0.2-0.5 above ->
  supports the 'Sept dE was a mixture' diagnosis (needs statistics).
- 2026-12-15: Chunk 3 WRITTEN (user submits): `test/run_two_baryon_mom/run_two_baryon_mom_flux_claude.sh`
  (ENS per job, CLIST, sinks SINKS default '2.0 20 3.0 40 4.5 70' = user choice; set0 smeared, set1 point;
  out /p/lustre5/matsumoto5/obs_twobaryon_mom_2448_<ens>/mom.<idx>.h5, skip-if-exists, .inprogress rename),
  handoff `two_baryon_mom_production_handoff_claude.md`, `rsync_pull_gevp_claude.sh` extended
  (obs_twobaryon_mom_2448_*/mom.*.h5, REMOTE_BASE=/p/lustre5/matsumoto5). Validation job first:
  ENS=m0p4000 CLIST=1000 -> compare with local gevp_mom.1000.h5.
- 2026-12-15: Chunk 3 VALIDATION PASSED on tuolumne (pdebug, m0.4 lat.1000, HIP): SELF-CHECK 2e-14; remote
  kind0/set0 == local gevp_mom.1000.h5 (120 datasets, 4e-16); fixed-point + CB of kind 0 (point sink) and
  kind 2 (3.0 40) == old _ss gevp.1000.h5 C2B/CB and C2Bss/CBss (both sets, 9.7e-15 / 8.5e-15). Wall 30 s per
  config (2 sets x 4 sink kinds; contraction 1-5.5 s per kind/set, grows with smearing N). 961 datasets/file,
  4.4 MB. Production submission = user.
- 2026-12-15: Chunk 4a DONE: `grid_claude/gevp_h5_claude.py --mom` -> `gevp_h5_out_claude/twobaryon_mom_<ens>.h5`
  (C2Bp0[conf,kind,set,pair,t], C2Bfp[conf,kind,set,snk,pair,t], CB[conf,kind,set,corner,t], confs,
  check_max_rel; attrs pairs/snk_fp/sink_width/...). Default mode unchanged. GOTCHA: Grid Hdf5Writer puts
  long meta vectors (pairFlat, subset*) as DATASETS in group meta, short ones as attrs (meta_get handles
  both). Tested on lat.1000 (exact). Production 4 ENS submitted by user.
- 2026-12-15: all 4 pending jobs CANCELLED by user (ENS not visible in jobspec; default would be m0p4000);
  RESUBMITTED m0.2 and m0.3 only with `flux batch --env=ENS=...`. m0.1/m0.4 wait for the M5=1.8 re-dump.
- 2026-12-15 16:35: remote archive run by user; queued: mom m0.2/m0.3 (f3rAwtsvSUP1, f3rAwu2Y4JMD), 4 q00 re-dumps M5 1.8
  (f3rAxb*), mom m0.4/m0.1 (f3rAy2*, afterok on all 4 re-dumps). Local archive script not yet run.
- 2026-12-15 STATE SAVED. Job ids: mom m0.2/m0.3 f3rAwtsvSUP1, f3rAwu2Y4JMD; re-dumps f3rAxbA2gnbq, f3rAxbJA8rDV,
  f3rAxbSN2sgB, f3rAxbaBh5uh (probably m0.4 sm/pt, m0.1 sm/pt); mom m0.4/m0.1 f3rAy2KcyiNB, f3rAy2UQyTJo. Next:
  check re-dump .out ('configs (113)/(92)', 'M5=1.8 records=8'), pull + `gevp_h5_claude.py --mom`, Chunk 4b.
- 2026-12-16: m0.2 (93) / m0.3 (88) contractions DONE, all self-checks PASSED (max 2.7e-13), pulled + aggregated
  (`twobaryon_mom_b10p990_m0p2000.h5`, `twobaryon_mom_b11p035_m0p3000.h5`); full-ensemble regression of fixed-point +
  CB vs Sept `gevp_<ens>.h5` 3e-14. Local archive run by user. m0.1/m0.4 still queued. Chunk 4b data-ready.
- 2026-12-16: Chunk 4b notebook `grid_claude/analyze_two_baryon_p0_claude.ipynb` WRITTEN + run on m0.2 (user: t0=2, N=2;
  M_B from the baryon section). Plots in `grid_claude/two_baryon_p0_png_claude/`. Findings (m0.2, PRELIMINARY):
  raw P=0 sink m_eff -> 2M_B for all 4 sink kinds (w=4.5 earliest); GEVP B (16 x 10) level 0 E0 4.55 (t=3) -> 3.97(2)
  at t~10-19, dE0 ~ 0.00-0.03(3) with the OLD 11-11 M_B (eep 1.97712(1146)), i.e. consistent with ~0, NOT +0.27 (Sept);
  level 1 unresolved. GEVP A (P=0 rows only, 4 x 10): normalized singular values of C(t0) 1, 2.6e-3, 7e-4, 2e-4 ->
  effectively rank 1, N=2 ill-posed (erratic); A with N=1 gives dE0 -> ~0.01(3) at t>=12. B singular values
  1, .75, .75, .36, 1e-4, ... (rank ~4).
  M_B: baryons session says NEWEST = 2026-11-24 plateau analysis (bvar_level_plateau_<ens>_k6_claude.txt): m0.2 E+
  1.958272(12456), T2+ 1.954941(15947); m0.3 E+ 2.451093(9141), T2+ 2.452641(9254); user has not declared final M_B;
  E+/T2+/avg = user's call; plateau jackknife samples not saved (baryons can write them; same configs/bins as ours).
  NOTE: switching M_B 1.977 -> 1.958 shifts dE0 by +0.038, i.e. comparable to dE0 itself. OPEN: M_B choice; A with N=1?
- 2026-12-16: CORRELATED jackknife dE0 = E_0 - 2 M_B per sample (user request). M_B samples written by the baryons session:
  `bvar_mom_png_claude/bvar_level_plateau_k6_L0_Jsamples_claude.npz` (11-24 plateau, keys <ens>__000_<irrep>__L0,
  __center, __window [t=21..23], __confs, __binsize=4; same confs/bins as ours, verified in the notebook). Center = jk
  sample mean on both sides (baryons' center is a jk mean). Notebook knobs MB_SRC=plateau1124, MB_IRREP eep|t2p|avg,
  MB_MODE=correlated. GEVP B dE0 (E+): m0.2 t=12-19 +0.065(25) +0.051(40) +0.055(43) +0.025(37) +0.012(41) +0.057(36)
  +0.015(39) +0.009(45); m0.3 t=10-19 +0.012(37) +0.025(34) -0.007(34) +0.013(41) -0.020(33) +0.048(37) -0.002(37)
  +0.030(29) -0.039(37) -0.025(37). Correlation shrinks the error ~0.037 -> ~0.026 at some t. Windows: user by eye.
  m0.3 run via exec of the notebook cells with ENS overridden (pngs saved; notebook itself holds the m0.2 outputs).
- 2026-12-16: TMAX 20 -> 24 (user: use larger t; data are full T=48, forward region to T/2). Wrap-around term
  (one baryon forward, 2- partner backward) ~ e^{M t - M'(T-t)} ~ 2e-4 at t=23 -> negligible. GEVP B dE0 t=20-23:
  m0.2 +0.054(48) +0.061(43) -0.020(54) -0.002(70); m0.3 -0.004(49) -0.005(25) +0.018(38) -0.077(53). Still ~0;
  late-t errors grow. Conclusion unchanged: sign not resolved (repulsive window 0..p^2/M_B ~ 0.03).
- 2026-12-16: user "keep B": notebook knob ROWSETS = ("all",) (old ("P0","all") commented); GEVP-A plot cell skips
  unless "P0" in ROWSETS; dE0 plot + table show B only. Stale gevpA_*_claude.png/pdf remain in two_baryon_p0_png_claude/.
- 2026-12-16: BUG FOUND + FIXED: point-source columns ~1e10 larger than smeared at t0 -> rank-2 truncation used point
  directions only (old "B" == point-only). gevp_levels now also column-normalises (fixed mean norms at t0). Source study
  (row+col normalised, dE0 error t=10..20): smeared-only 0.036/0.033, point-only 0.038/0.036, both 0.039/0.039 (m0.2/m0.3);
  BOTH suppresses excited states strongly at early t (m0.3 dE0 ~0 from t~6 vs t~10 smeared-only). USER: use BOTH + column
  normalisation (notebook default now). New B dE0: m0.2 t=10..22 +0.008(30) +0.050(28) +0.047(42) +0.011(40) -0.014(45)
  -0.015(46) +0.013(46); m0.3 t=6..22 +0.027(41) +0.025(26) -0.056(41) -0.030(39) -0.018(30) -0.027(38) -0.038(45) +0.017(48) -0.009(33).
- 2026-12-16: SOURCE INDEPENDENCE (P=0 sink, rel. err, binned jk): single baryon 1 corner -> 8 corners gain 2.1-3.7
  (ideal 2.83: corners ~independent); two-baryon 1 pair -> 28 pairs gain 1.7-2.3 (ideal 5.29, but 28 pairs share 8
  corners, ~4 disjoint pairs -> ideal ~2). => noise is SOURCE-sampling limited, more source points per config WILL help.
  User asks: more t_src or intermediate spatial points. Dumper hardcodes t_src=0 (point2all_prop_dumper_claude.cc:300).

---

- 2026-12-31 QUARTER-DISTANCE CHECK m0.3 (llnl session, read-only on lustre5; script grid_claude/scattering/
  quarter_ratio_claude.py; note grid_claude/scattering/quarter_distance_claude/quarter_distance_m03_claude.md): r=6
  dE_eff 0.05-0.06 falling to 0.030(4) at t=22 (3 axes agree), edge rising to 0.015(5), r>=17 ~0 -> no plateau in
  [14,20]; geometry split = non-convergence; dE(m0.3) bracketed ~0.015-0.03 by eye; repulsive robust.

## PARKED: September irrep plan (moving frames, group-theory module)

Kept for later; not part of the current order.
- `lattice_irreps_claude.py`: $O_h$ (48 signed permutations, 10 irreps), little groups
  $C_{4v}$(8) / $C_{2v}$(4) / $C_{3v}$(6) as stabilisers, character projectors on pair bases,
  subduction $J\to\Lambda$, self-test vs Luu-Savage $A_1^+$ tables; Goeckeler 2012 labels
  (arXiv:1206.4141); Morningstar 2013 (arXiv:1303.6816) machinery.
- Moving frames $\mathbf P=(0,0,1),(1,1,0),(1,1,1)$: little-group $A_1$ sinks, $q^{*2}/q_1^2=
  0.25,0.5,0.75$ (note 5.4 table); S-D mixing; spin factor $|4,4\rangle=(A_1\oplus A_2)/\sqrt2$
  of $C_{4v}$ (note 5.4: re-check degeneracy per frame). Rummukainen-Gottlieb hep-lat/9503028,
  Kim-Sachrajda-Sharpe hep-lat/0507006.
- Rest-frame shell content $\{p,-p\}$: $p^2=1: A_{1g}+E_g$; 2: $A_{1g}+E_g+T_{2g}$; 3:
  $A_{1g}+T_{2g}$; 4: $A_{1g}+E_g$; 5: $A_{1g}+A_{2g}+2E_g+T_{1g}+T_{2g}$.
- Tier B (full spin projection): store $q_{10}$ (zero extra solves, 2x storage, re-dump). Deferred.
