/*************************************************************************************
  hermitian_lowmode_claude.cc -- low modes of the contact-subtracted Mobius DWF propagator

    S(m_v) = (D_eff(m_v)^{-1} - 1) / (1 - m_v),    S w = s w,   1/s = m_v + x,

  from the HERMITIAN red-black normal operator. Same S, same output file as propagator_lowmode_claude.cc (Arnoldi), fewer solves.

  Why it works: with exact chiral symmetry D_eff is normal and \gamma5 maps x -> x^*. A zero mode is an eigenvector of D_eff and of
  \gamma5 D_eff; a pair x = \pm i\lambda spans one 2-dimensional space invariant under both. So the low space of the hermitian operator
  is the low space of S up to residual-mass effects, and a small matrix of S on that space gives x.

  Steps:
   1. Block of Nblk vectors, Chebyshev-filtered subspace iteration on H = M^\dagger M (red-black Schur operator of the 5D matrix),
      filter in single precision, Rayleigh-Ritz in double. A block cannot miss a nearly degenerate partner (|Q| = 2, narrow pairs).
   2. The Nkeep lowest vectors are mapped to 4D (even checkerboard reconstructed, ExportPhysicalFermionSolution) and orthonormalised.
   3. S is applied once to each (one 5D solve each); Rayleigh-Ritz with S_ij = <q_i|S q_j>. The wanted modes (|x| < xcut and the next
      two) whose residual is too large add their residual vector to the basis; repeat, at most maxpass times. Targets: rtol for
      |x| < xcut, rtol2 for the next two, which only have to show the gap. The error of x is of second order in the residual.
  The solves are mixed-precision CG, deflated with all Nblk vectors at every restart. Each solve still runs to inner_tol in double
  precision, so deflation changes the cost only, not the result.

  Sources (cite):
   - Subspace iteration with Chebyshev acceleration: H. Rutishauser, Numer. Math. 16 (1970) 205; filter bounds from the Ritz values:
     Y. Zhou, Y. Saad, M. L. Tiago, J. R. Chelikowsky, J. Comput. Phys. 219 (2006) 172.
   - Mixed-precision CG: Grid's MixedPrecisionConjugateGradient; cf. M. A. Clark et al., Comput. Phys. Commun. 181 (2010) 1517,
     arXiv:0911.3191.
   - Mobius DWF and its 4D effective operator: R. C. Brower, H. Neff, K. Orginos, arXiv:1206.5214.
   - 5D eigenvector -> 4D vector: as in disc_lma_v2_common_claude.h (BuildPhysicalA2A).

  CLI: --config <NERSC file> [--mv 0.01] [--msea 0.01] [--M5 1.5] [--Ls 16] [--out <file.h5>]
       [--nblk 8] [--nkeep 6] [--deg 200] [--nfilt 4] [--ftol 0.05] [--lo_frac 0.0015] [--lmax 0 (= estimate)]
       [--xcut 0.01] [--rtol 2e-3] [--rtol2 3e-2] [--maxpass 4]
  Filter: at most nfilt passes; stops when |H v - e v|/e < ftol for the Nkeep lowest vectors, or when a pass no longer improves it by
  a factor 3 (single-precision floor). Defaults from the scan on 16^3x8 (plan nf1_topological_vev_measurement_impl_plan_claude.md).
       [--inner_tol 1e-8] [--inner_maxit 100000] [--mp_inner_tol 1e-5] [--mp_norm_mult 2.0] [--defl 1] [--check 1]
  Output (boss rank, HDF5), sorted by decreasing |s|: s_re, s_im, x_re, x_im, chi, resid_rel, eval5, and the run parameters.
  Log lines prefixed "PROP s", "FILTER", "PASS", "SOLVER".
*************************************************************************************/
#include <Grid/Grid.h>
#include <ctime>
#include <filesystem>

using namespace Grid;

typedef SchurDiagMooeeOperator<MobiusFermionD, LatticeFermionD> SchurOpD;
typedef SchurDiagMooeeOperator<MobiusFermionF, LatticeFermionF> SchurOpF;

// Mixed-precision CG on the red-black normal equations, called by SchurRedBlackDiagMooeeSolve. With defl the single-precision solve
// of every restart starts from the low-mode solution of the current residual.
class DeflatedSchurCG : public OperatorFunction<LatticeFermionD> {
public:
  using OperatorFunction<LatticeFermionD>::operator();
  SchurOpF& LinF;
  GridBase* FrbGridF;
  DeflatedGuesser<LatticeFermionF>& guess;
  int defl;
  RealD tol;
  int maxit;
  RealD mp_inner_tol;
  RealD mp_norm_mult;
  int ncall;
  long it_double;
  long it_single;
  RealD seconds;

  DeflatedSchurCG(SchurOpF& LinF_, GridBase* FrbGridF_, DeflatedGuesser<LatticeFermionF>& guess_, int defl_, RealD tol_, int maxit_,
                  RealD mp_inner_tol_, RealD mp_norm_mult_)
    : LinF(LinF_), FrbGridF(FrbGridF_), guess(guess_), defl(defl_), tol(tol_), maxit(maxit_), mp_inner_tol(mp_inner_tol_),
      mp_norm_mult(mp_norm_mult_), ncall(0), it_double(0), it_single(0), seconds(0.0) {}

  void operator()(LinearOperatorBase<LatticeFermionD>& LinD, const LatticeFermionD& in, LatticeFermionD& out) {
    RealD t = usecond();
    MixedPrecisionConjugateGradient<LatticeFermionD, LatticeFermionF> MPCG(tol, maxit, 8, FrbGridF, LinF, LinD);
    // 8 restarts at most (3 are typical): close to the target the deflated start can satisfy the single-precision solve without
    // lowering the true residual, and the loop then repeats without progress; the final double CG needs only a few iterations.
    MPCG.InnerTolerance = mp_inner_tol;
    MPCG.OuterLoopNormMult = mp_norm_mult;
    if (defl) {
      MPCG.useGuesser(guess);
    }
    MPCG(in, out);
    it_single += MPCG.TotalInnerIterations;
    it_double += MPCG.TotalFinalStepIterations;
    seconds += (usecond() - t) * 1.0e-6;
    ncall = ncall + 1;
  }

  void report() {
    RealD n = std::max(ncall, 1);
    std::cout << GridLogMessage << "SOLVER deflated=" << defl << "  solves " << ncall << "  iterations per solve: single "
              << it_single / n << "  double " << it_double / n << "  CG time per solve " << seconds / n << " s" << std::endl;
  }
};

// S(m_v) on 4D fields; one 5D red-black solve per application.
class PropagatorOp : public LinearFunction<LatticeFermionD> {
public:
  using LinearFunction<LatticeFermionD>::operator();
  MobiusFermionD& D;
  SchurRedBlackDiagMooeeSolve<LatticeFermionD>& solver;
  LatticeFermionD src5;
  LatticeFermionD sol5;

  PropagatorOp(MobiusFermionD& D_, SchurRedBlackDiagMooeeSolve<LatticeFermionD>& solver_, GridBase* FGrid)
    : D(D_), solver(solver_), src5(FGrid), sol5(FGrid) {}

  void operator()(const LatticeFermionD& in, LatticeFermionD& out) {
    D.ImportPhysicalFermionSource(in, src5);
    sol5 = Zero();
    solver(D, src5, sol5);
    D.ExportPhysicalFermionSolution(sol5, out);
  }
};

static std::complex<double> to_std(const ComplexD& z) {
  return std::complex<double>(z.real(), z.imag());
}

static double modulus(const std::complex<double>& z) {
  return std::hypot(z.real(), z.imag());
}

// Modified Gram-Schmidt of V[n] against V[0..n-1], twice, then normalise. Returns the norm left relative to the initial one.
static RealD orthonormalise(std::vector<LatticeFermionD>& V, int n) {
  RealD n0 = std::sqrt(norm2(V[n]));
  for (int pass = 0; pass < 2; ++pass) {
    for (int j = 0; j < n; ++j) {
      ComplexD c = innerProduct(V[j], V[n]);
      V[n] = V[n] - c * V[j];
    }
  }
  RealD n1 = std::sqrt(norm2(V[n]));
  V[n] = V[n] * (1.0 / n1);
  return n1 / n0;
}

// Largest eigenvalue of H from a short power iteration (a lower bound; the caller adds a margin).
static RealD estimate_lmax(SchurOpF& H, const LatticeFermionF& start, int niter) {
  LatticeFermionF v(start.Grid());
  LatticeFermionF Hv(start.Grid());
  v = start;
  RealD lam = 0.0;
  for (int i = 0; i < niter; ++i) {
    RealD nn = std::sqrt(norm2(v));
    v = v * (1.0 / nn);
    H.HermOp(v, Hv);
    lam = real(innerProduct(v, Hv));
    v = Hv;
  }
  return lam;
}

// Orthonormalise the block, diagonalise H on it (double precision), rotate. On return eval ascending; prints the residuals of the
// nshow lowest vectors and returns the largest of them.
static RealD rayleigh_ritz_hermitian(SchurOpD& H, std::vector<LatticeFermionD>& V, std::vector<RealD>& eval, int pass, int nshow) {
  int n = V.size();
  LatticeFermionD Hv(V[0].Grid());
  for (int i = 0; i < n; ++i) {
    orthonormalise(V, i);
  }
  Eigen::MatrixXcd A(n, n);
  for (int j = 0; j < n; ++j) {
    Hv.Checkerboard() = V[j].Checkerboard();
    H.HermOp(V[j], Hv);
    for (int i = 0; i < n; ++i) {
      A(i, j) = to_std(innerProduct(V[i], Hv));
    }
  }
  Eigen::MatrixXcd B = 0.5 * (A + A.adjoint());
  Eigen::SelfAdjointEigenSolver<Eigen::MatrixXcd> es(B);
  Eigen::MatrixXcd Qt = es.eigenvectors().transpose();
  basisRotate(V, Qt, 0, n, 0, n, n);
  eval.resize(n);
  for (int i = 0; i < n; ++i) {
    eval[i] = es.eigenvalues()(i);
  }
  RealD worst = 0.0;
  for (int i = 0; i < nshow; ++i) {
    H.HermOp(V[i], Hv);
    Hv = Hv - eval[i] * V[i];
    RealD rel = std::sqrt(norm2(Hv)) / eval[i];
    worst = std::max(worst, rel);
    std::cout << GridLogMessage << "FILTER pass " << pass << "  eval5[" << i << "] = " << eval[i] << "  |Hv - ev|/e = " << rel << std::endl;
  }
  std::cout << GridLogMessage << "FILTER pass " << pass << "  eval5[" << n - 1 << "] = " << eval[n - 1] << std::endl;
  return worst;
}

// Right singular vector v_o (odd) of the red-black operator -> 4D vector: even part -M_ee^{-1} M_eo v_o, then the physical boundary.
static void map_to_4d(MobiusFermionD& D, const LatticeFermionD& v_o, LatticeFermionD& out) {
  LatticeFermionD full(D.FermionGrid());
  LatticeFermionD te(D.FermionRedBlackGrid());
  LatticeFermionD te2(D.FermionRedBlackGrid());
  full = Zero();
  D.Meooe(v_o, te);
  D.MooeeInv(te, te2);
  te2 = -te2;
  setCheckerboard(full, te2);
  setCheckerboard(full, v_o);
  D.ExportPhysicalFermionSolution(full, out);
}

int main(int argc, char** argv) {
  Grid_init(&argc, &argv);

  std::vector<Complex> boundary = {1, 1, 1, -1};
  const RealD b = 1.5;
  const RealD c = 0.5;

  RealD mv = 0.01;
  RealD msea = 0.01;
  RealD M5 = 1.5;
  int Ls = 16;
  int Nblk = 8;
  int Nkeep = 6;
  int deg = 200;
  int nfilt = 4;
  RealD ftol = 0.05;
  RealD lo_frac = 0.0015;
  RealD lmax = 0.0;
  RealD xcut = 0.01;
  RealD rtol = 2.0e-3;
  RealD rtol2 = 3.0e-2;
  int maxpass = 4;
  RealD inner_tol = 1.0e-8;
  int inner_maxit = 100000;
  RealD mp_inner_tol = 1.0e-5;
  RealD mp_norm_mult = 2.0;
  int defl = 1;
  int check = 1;
  std::string out_h5 = "";

  if (!GridCmdOptionExists(argv, argv + argc, "--config")) {
    std::cout << GridLogError << "--config required" << std::endl;
    Grid_finalize();
    return 1;
  }
  std::string cfg = GridCmdOptionPayload(argv, argv + argc, "--config");
  if (GridCmdOptionExists(argv, argv + argc, "--mv")) mv = std::stod(GridCmdOptionPayload(argv, argv + argc, "--mv"));
  if (GridCmdOptionExists(argv, argv + argc, "--msea")) msea = std::stod(GridCmdOptionPayload(argv, argv + argc, "--msea"));
  if (GridCmdOptionExists(argv, argv + argc, "--M5")) M5 = std::stod(GridCmdOptionPayload(argv, argv + argc, "--M5"));
  if (GridCmdOptionExists(argv, argv + argc, "--Ls")) Ls = std::stoi(GridCmdOptionPayload(argv, argv + argc, "--Ls"));
  if (GridCmdOptionExists(argv, argv + argc, "--nblk")) Nblk = std::stoi(GridCmdOptionPayload(argv, argv + argc, "--nblk"));
  if (GridCmdOptionExists(argv, argv + argc, "--nkeep")) Nkeep = std::stoi(GridCmdOptionPayload(argv, argv + argc, "--nkeep"));
  if (GridCmdOptionExists(argv, argv + argc, "--deg")) deg = std::stoi(GridCmdOptionPayload(argv, argv + argc, "--deg"));
  if (GridCmdOptionExists(argv, argv + argc, "--nfilt")) nfilt = std::stoi(GridCmdOptionPayload(argv, argv + argc, "--nfilt"));
  if (GridCmdOptionExists(argv, argv + argc, "--ftol")) ftol = std::stod(GridCmdOptionPayload(argv, argv + argc, "--ftol"));
  if (GridCmdOptionExists(argv, argv + argc, "--lo_frac")) lo_frac = std::stod(GridCmdOptionPayload(argv, argv + argc, "--lo_frac"));
  if (GridCmdOptionExists(argv, argv + argc, "--lmax")) lmax = std::stod(GridCmdOptionPayload(argv, argv + argc, "--lmax"));
  if (GridCmdOptionExists(argv, argv + argc, "--xcut")) xcut = std::stod(GridCmdOptionPayload(argv, argv + argc, "--xcut"));
  if (GridCmdOptionExists(argv, argv + argc, "--rtol")) rtol = std::stod(GridCmdOptionPayload(argv, argv + argc, "--rtol"));
  if (GridCmdOptionExists(argv, argv + argc, "--rtol2")) rtol2 = std::stod(GridCmdOptionPayload(argv, argv + argc, "--rtol2"));
  if (GridCmdOptionExists(argv, argv + argc, "--maxpass")) maxpass = std::stoi(GridCmdOptionPayload(argv, argv + argc, "--maxpass"));
  if (GridCmdOptionExists(argv, argv + argc, "--inner_tol")) inner_tol = std::stod(GridCmdOptionPayload(argv, argv + argc, "--inner_tol"));
  if (GridCmdOptionExists(argv, argv + argc, "--inner_maxit")) inner_maxit = std::stoi(GridCmdOptionPayload(argv, argv + argc, "--inner_maxit"));
  if (GridCmdOptionExists(argv, argv + argc, "--mp_inner_tol")) mp_inner_tol = std::stod(GridCmdOptionPayload(argv, argv + argc, "--mp_inner_tol"));
  if (GridCmdOptionExists(argv, argv + argc, "--mp_norm_mult")) mp_norm_mult = std::stod(GridCmdOptionPayload(argv, argv + argc, "--mp_norm_mult"));
  if (GridCmdOptionExists(argv, argv + argc, "--defl")) defl = std::stoi(GridCmdOptionPayload(argv, argv + argc, "--defl"));
  if (GridCmdOptionExists(argv, argv + argc, "--check")) check = std::stoi(GridCmdOptionPayload(argv, argv + argc, "--check"));
  if (GridCmdOptionExists(argv, argv + argc, "--out")) out_h5 = GridCmdOptionPayload(argv, argv + argc, "--out");
  if (out_h5 == "") {
    std::string base = cfg.substr(cfg.find_last_of('/') + 1);
    std::ostringstream fn;
    fn << "hermitian_lowmode_" << base << "_mv" << mv << "_claude.h5";
    out_h5 = fn.str();
  }
  GRID_ASSERT(Nkeep <= Nblk);
  GRID_ASSERT(nfilt >= 1);
  GRID_ASSERT(deg >= 1);

  GridCartesian* UGrid = SpaceTimeGrid::makeFourDimGrid(
      GridDefaultLatt(), GridDefaultSimd(Nd, vComplexD::Nsimd()), GridDefaultMpi());
  GridRedBlackCartesian* UrbGrid = SpaceTimeGrid::makeFourDimRedBlackGrid(UGrid);
  GridCartesian* FGrid = SpaceTimeGrid::makeFiveDimGrid(Ls, UGrid);
  GridRedBlackCartesian* FrbGrid = SpaceTimeGrid::makeFiveDimRedBlackGrid(Ls, UGrid);
  GridCartesian* UGridF = SpaceTimeGrid::makeFourDimGrid(
      GridDefaultLatt(), GridDefaultSimd(Nd, vComplexF::Nsimd()), GridDefaultMpi());
  GridRedBlackCartesian* UrbGridF = SpaceTimeGrid::makeFourDimRedBlackGrid(UGridF);
  GridCartesian* FGridF = SpaceTimeGrid::makeFiveDimGrid(Ls, UGridF);
  GridRedBlackCartesian* FrbGridF = SpaceTimeGrid::makeFiveDimRedBlackGrid(Ls, UGridF);

  LatticeGaugeFieldD Umu(UGrid);
  FieldMetaData header;
  NerscIO::readConfiguration(Umu, header, cfg);
  LatticeGaugeFieldF UmuF(UGridF);
  precisionChange(UmuF, Umu);
  std::cout << GridLogMessage << "loaded " << cfg << "  Nc=" << Nc << std::endl;
  std::cout << GridLogMessage << "hermitian_lowmode: mv=" << mv << " msea=" << msea << " M5=" << M5 << " Ls=" << Ls
            << " b=" << b << " c=" << c << " nblk=" << Nblk << " nkeep=" << Nkeep << " deg=" << deg << " nfilt=" << nfilt
            << " lo_frac=" << lo_frac << " xcut=" << xcut << " rtol=" << rtol << " rtol2=" << rtol2 << " maxpass=" << maxpass << " inner_tol=" << inner_tol
            << " mp_inner_tol=" << mp_inner_tol << " mp_norm_mult=" << mp_norm_mult << " defl=" << defl << " out=" << out_h5 << std::endl;

  MobiusFermionD::ImplParams Params(boundary);
  MobiusFermionD Ddwf(Umu, *FGrid, *FrbGrid, *UGrid, *UrbGrid, mv, M5, b, c, Params);
  MobiusFermionF::ImplParams ParamsF(boundary);
  MobiusFermionF DdwfF(UmuF, *FGridF, *FrbGridF, *UGridF, *UrbGridF, mv, M5, b, c, ParamsF);
  SchurOpD HD(Ddwf);
  SchurOpF HF(DdwfF);

  RealD t0 = usecond();

  // ---------------- 1. low space of H = M^\dagger M: Chebyshev-filtered subspace iteration ----------------
  GridParallelRNG RNG5F(FGridF);
  RNG5F.SeedFixedIntegers({5, 6, 7, 8});
  std::vector<LatticeFermionF> VF(Nblk, LatticeFermionF(FrbGridF));
  std::vector<LatticeFermionD> VD(Nblk, LatticeFermionD(FrbGrid));
  {
    LatticeFermionF tmp(FGridF);
    for (int i = 0; i < Nblk; ++i) {
      gaussian(RNG5F, tmp);
      pickCheckerboard(Odd, VF[i], tmp);
    }
  }
  int napply = 0;
  if (lmax <= 0.0) {
    lmax = 1.1 * estimate_lmax(HF, VF[0], 50);
    napply = napply + 50;
  }
  RealD lo = lo_frac * lmax;
  std::vector<RealD> eval;
  RealD worst_old = 0.0;
  int nfilt_done = 0;
  for (int p = 0; p < nfilt; ++p) {
    std::cout << GridLogMessage << "FILTER pass " << p << "  window [" << lo << ", " << lmax << "]  degree " << deg << std::endl;
    Chebyshev<LatticeFermionF> Cheby(lo, lmax, deg + 1);
    LatticeFermionF out(FrbGridF);
    for (int i = 0; i < Nblk; ++i) {
      RealD nn = std::sqrt(norm2(VF[i]));
      VF[i] = VF[i] * (1.0 / nn);
      out.Checkerboard() = VF[i].Checkerboard();
      Cheby(HF, VF[i], out);
      VD[i].Checkerboard() = VF[i].Checkerboard();
      precisionChange(VD[i], out);
    }
    napply = napply + Nblk * deg;
    RealD worst = rayleigh_ritz_hermitian(HD, VD, eval, p, Nkeep);
    nfilt_done = p + 1;
    for (int i = 0; i < Nblk; ++i) {
      precisionChange(VF[i], VD[i]);
    }
    // lo = eval[Nblk - 1];   // next filter: damp everything above the largest Ritz value of the block
    // After the first pass the largest Ritz value is far too high (random start, nearly all weight in the bulk): never raise lo.
    lo = std::min(lo, eval[Nblk - 1]);
    if (worst < ftol) {
      break;
    }
    if (p > 0 && worst < 1.0 && worst > worst_old / 3.0) {
      break;
    }
    worst_old = worst;
  }
  if (eval[Nblk - 1] > 0.1 * lmax) {
    std::cout << GridLogMessage << "WARNING: Ritz value " << eval[Nblk - 1] << " near the top of the window; raise lmax or nfilt" << std::endl;
  }
  RealD t1 = usecond();
  std::cout << GridLogMessage << "FILTER done: " << nfilt_done << " passes, " << napply << " single-precision operator applications, time " << (t1 - t0) * 1.0e-6
            << " s" << std::endl;

  // ---------------- deflated solver ----------------
  DeflatedGuesser<LatticeFermionF> guess(VF, eval);
  DeflatedSchurCG CG(HF, FrbGridF, guess, defl, inner_tol, inner_maxit, mp_inner_tol, mp_norm_mult);
  SchurRedBlackDiagMooeeSolve<LatticeFermionD> solver(CG);
  PropagatorOp S(Ddwf, solver, FGrid);
  Gamma g5(Gamma::Algebra::Gamma5);

  // self-check: \gamma5-hermiticity, <y|S x> = <\gamma5 S \gamma5 y|x> (2 solves)
  if (check) {
    GridParallelRNG RNG4(UGrid);
    RNG4.SeedFixedIntegers({1, 2, 3, 4});
    LatticeFermionD x4(UGrid);
    LatticeFermionD y4(UGrid);
    LatticeFermionD Sx(UGrid);
    LatticeFermionD Sy(UGrid);
    LatticeFermionD tmp(UGrid);
    gaussian(RNG4, x4);
    gaussian(RNG4, y4);
    S(x4, Sx);
    tmp = g5 * y4;
    S(tmp, Sy);
    tmp = g5 * Sy;
    ComplexD a = innerProduct(y4, Sx);
    ComplexD d = innerProduct(tmp, x4);
    ComplexD diff = a - d;
    std::cout << GridLogMessage << "CHECK S gamma5-hermiticity: |<y|Sx> - <g5 S g5 y|x>|/(||y|| ||Sx||) = "
              << std::hypot(diff.real(), diff.imag()) / std::sqrt(norm2(y4) * norm2(Sx)) << std::endl;
  }

  // ---------------- 2. and 3. 4D basis, Rayleigh-Ritz with S ----------------
  std::vector<LatticeFermionD> Q;    // orthonormal basis
  std::vector<LatticeFermionD> SQ;   // S applied to it
  Q.reserve(Nkeep * (maxpass + 1));
  SQ.reserve(Nkeep * (maxpass + 1));
  for (int i = 0; i < Nkeep; ++i) {
    Q.emplace_back(UGrid);
    map_to_4d(Ddwf, VD[i], Q[i]);
    orthonormalise(Q, i);
  }

  std::vector<std::complex<double>> s(Nkeep);
  std::vector<RealD> chi(Nkeep);
  std::vector<RealD> resid(Nkeep);
  int nconv = 0;
  int nwant = 0;
  int npass = 0;
  for (int pass = 0; pass < maxpass; ++pass) {
    npass = pass + 1;
    for (int i = SQ.size(); i < (int)Q.size(); ++i) {
      SQ.emplace_back(UGrid);
      S(Q[i], SQ[i]);
    }
    int n = Q.size();
    Eigen::MatrixXcd A(n, n);
    for (int i = 0; i < n; ++i) {
      for (int j = 0; j < n; ++j) {
        A(i, j) = to_std(innerProduct(Q[i], SQ[j]));
      }
    }
    Eigen::ComplexEigenSolver<Eigen::MatrixXcd> es(A);
    std::vector<std::pair<RealD, int>> ord(n);
    for (int i = 0; i < n; ++i) {
      ord[i] = std::make_pair(-modulus(es.eigenvalues()(i)), i);
    }
    std::sort(ord.begin(), ord.end());

    // wanted modes: |x| < xcut and the next two
    nwant = 2;
    for (int k = 0; k < n; ++k) {
      std::complex<double> x = 1.0 / std::complex<double>(es.eigenvalues()(ord[k].second)) - mv;
      if (modulus(x) < xcut) {
        nwant = nwant + 1;
      }
    }
    nwant = std::min(nwant, Nkeep);

    nconv = 0;
    std::vector<LatticeFermionD> add;
    add.reserve(Nkeep);
    for (int k = 0; k < Nkeep; ++k) {
      int e = ord[k].second;
      s[k] = es.eigenvalues()(e);
      LatticeFermionD w(UGrid);
      LatticeFermionD r(UGrid);
      w = Zero();
      r = Zero();
      for (int i = 0; i < n; ++i) {
        std::complex<double> y = es.eigenvectors()(i, e);
        ComplexD yc(y.real(), y.imag());
        w = w + yc * Q[i];
        r = r + yc * SQ[i];
      }
      RealD wn = norm2(w);
      LatticeFermionD g5w(UGrid);
      g5w = g5 * w;
      chi[k] = real(innerProduct(w, g5w)) / wn;
      r = r - ComplexD(s[k].real(), s[k].imag()) * w;
      resid[k] = std::sqrt(norm2(r) / wn) / modulus(s[k]);
      if (k < nwant) {
        std::complex<double> x = 1.0 / s[k] - mv;
        RealD target = (modulus(x) < xcut) ? rtol : rtol2;
        if (resid[k] < target) {
          nconv = nconv + 1;
        } else {
          add.push_back(r);
        }
      }
      std::cout << GridLogMessage << "PASS " << pass << "  basis " << n << "  mode " << k << "  |s| = " << modulus(s[k]) << "  resid_rel = "
                << resid[k] << (k < nwant ? "  wanted" : "") << std::endl;
    }
    std::cout << GridLogMessage << "PASS " << pass << "  converged " << nconv << " of " << nwant << " wanted" << std::endl;
    if (nconv == nwant || pass + 1 == maxpass) {
      break;
    }
    for (int k = 0; k < (int)add.size(); ++k) {
      Q.push_back(add[k]);
      RealD left = orthonormalise(Q, Q.size() - 1);
      if (left < 1.0e-8) {
        Q.pop_back();   // already in the space
      }
    }
    if (Q.size() == SQ.size()) {
      break;
    }
  }
  int nsolve = SQ.size();
  CG.report();
  std::cout << GridLogMessage << "  modes wanted " << nwant << "  converged " << nconv << "  solves " << nsolve << " in " << npass
            << " passes  time " << (usecond() - t1) * 1.0e-6 << " s" << std::endl;
  if (nconv < nwant) {
    std::cout << GridLogMessage << "WARNING: not all wanted modes converged to rtol " << rtol << " / rtol2 " << rtol2 << std::endl;
  }

  // ---------------- output ----------------
  std::vector<RealD> s_re(Nkeep);
  std::vector<RealD> s_im(Nkeep);
  std::vector<RealD> x_re(Nkeep);
  std::vector<RealD> x_im(Nkeep);
  int nnear = 0;
  std::cout << GridLogMessage << "PROP s  k   Re(s)   Im(s)   Re(x)   Im(x)   chi   resid_rel   Re s(msea)" << std::endl;
  for (int k = 0; k < Nkeep; ++k) {
    std::complex<double> x = 1.0 / s[k] - mv;
    std::complex<double> ssea = 1.0 / (x + msea);
    s_re[k] = s[k].real();
    s_im[k] = s[k].imag();
    x_re[k] = x.real();
    x_im[k] = x.imag();
    if (modulus(x) < xcut) {
      nnear = nnear + 1;
    }
    std::cout << GridLogMessage << "PROP s  " << k << "  " << std::setprecision(8) << s_re[k] << "  " << s_im[k] << "  " << x_re[k] << "  "
              << x_im[k] << "  " << std::setprecision(4) << chi[k] << "  " << resid[k] << "  " << ssea.real() << std::endl;
  }
  if (nnear > Nkeep - 2) {
    std::cout << GridLogMessage << "WARNING: " << nnear << " near-zero modes of " << Nkeep << " kept; rerun with larger --nkeep" << std::endl;
  }

  if (UGrid->IsBoss()) {
    int nc = Nc;
    const std::string tmp_h5 = out_h5 + ".tmp" + std::to_string((long)std::time(nullptr));
    {
      Hdf5Writer WR(tmp_h5);
      write(WR, "config", cfg);
      write(WR, "Nc", nc);
      write(WR, "mv", mv);
      write(WR, "msea", msea);
      write(WR, "M5", M5);
      write(WR, "Ls", Ls);
      write(WR, "nblk", Nblk);
      write(WR, "nkeep", Nkeep);
      write(WR, "deg", deg);
      write(WR, "nfilt", nfilt_done);
      write(WR, "xcut", xcut);
      write(WR, "rtol", rtol);
      write(WR, "rtol2", rtol2);
      write(WR, "inner_tol", inner_tol);
      write(WR, "nwant", nwant);
      write(WR, "Nconv", nconv);
      write(WR, "nsolve", nsolve);
      write(WR, "eval5", eval);
      write(WR, "s_re", s_re);
      write(WR, "s_im", s_im);
      write(WR, "x_re", x_re);
      write(WR, "x_im", x_im);
      write(WR, "chi", chi);
      write(WR, "resid_rel", resid);
    }
    std::filesystem::rename(tmp_h5, out_h5);
    std::cout << GridLogMessage << "wrote " << Nkeep << " modes to " << out_h5 << " (HDF5)" << std::endl;
  }

  std::cout << GridLogMessage << "hermitian_lowmode done, total " << (usecond() - t0) * 1.0e-6 << " s (without reading the config)" << std::endl;
  Grid_finalize();
  return 0;
}
