/*************************************************************************************
  propagator_lowmode_claude.cc -- largest eigenvalues (= low modes) of the contact-subtracted Mobius DWF propagator

    S(m_v) = (D_eff(m_v)^{-1} - 1) / (1 - m_v),

  D_eff = 4D effective (finite-L_s overlap) operator, with the chirality <v|\gamma5|v> of each eigenvector. S is applied
  exactly as in the disconnected-loop code (disc_multipleGamma_binary_claude.cc): ImportPhysicalFermionSource -> 5D solve ->
  ExportPhysicalFermionSolution. No Pauli-Villars inversion is needed.

  Purpose:
    tr S = \sum_n s_n. S is \gamma5-hermitian at any L_s, so \chi != 0 only for real s_n; real modes = chiral part.

  Mass shift. D_eff(m) is linear in m, hence 1/s = m + x with x independent of m (same eigenvectors at every m):
    1/s_n(m_v) = m_v + x_n,   s_n(m) = 1 / (m + x_n).
  Overlap limit: x_n = i\xi_n, zero modes x_n = 0. At finite L_s, Re x_n of a real mode is its own residual mass shift;
  its scatter \delta decides whether the real modes come out first.

  Sources (cite):
   - Implicitly restarted Arnoldi: D. C. Sorensen, SIAM J. Matrix Anal. Appl. 13 (1992) 357
     (ImplicitlyRestartedArnoldi_claude.h in this directory).
   - Mobius DWF and its 4D effective operator: R. C. Brower, H. Neff, K. Orginos, arXiv:1206.5214.
   - Mixed-precision CG (--mixed 1): Grid's MixedPrecisionConjugateGradient, restarted defect correction (single-precision inner CG,
     double-precision residual); cf. M. A. Clark et al., Comput. Phys. Commun. 181 (2010) 1517, arXiv:0911.3191.

  CLI: --config <NERSC file> [--mv 0.01] [--msea 0.01] [--M5 1.5] [--Ls 16] [--nstop 8] [--nk 16] [--nm 32]
       [--eresid 1e-6] [--maxit 8] [--inner_tol 1e-8] [--inner_maxit 100000] [--out <file.h5>]
       [--mixed 0|1] [--mp_inner_tol 1e-5] [--mp_norm_mult 2.0]
  --inner_tol is the tolerance of each 5D solve, with --mixed 0 and 1 alike. --mp_inner_tol: tolerance of the single-precision CG.
  --mp_norm_mult: the single-precision loop stops at |r|^2 < mp_norm_mult * (inner_tol |b|)^2; a double CG then finishes the solve.
  Output (boss rank, HDF5), sorted by decreasing |s|: s_re, s_im, x_re, x_im, chi, resid_rel, and the run parameters.
  Log lines prefixed "PROP s".
*************************************************************************************/
#include <Grid/Grid.h>
#include <ctime>
#include <filesystem>
#include "ImplicitlyRestartedArnoldi_claude.h"   // not part of upstream Grid; copy kept next to this file

using namespace Grid;

// Solver of the red-black Schur normal equations, called by SchurRedBlackDiagMooeeSolve; counts iterations and time.
//   mixed = 0: double-precision CG.  mixed = 1: MixedPrecisionConjugateGradient; LinF is the same Schur operator in single precision.
// The final step of the mixed solver is a double CG to the same tolerance, so both give the same accuracy.
class SchurCG : public OperatorFunction<LatticeFermionD> {
public:
  using OperatorFunction<LatticeFermionD>::operator();
  SchurDiagMooeeOperator<MobiusFermionF, LatticeFermionF> LinF;
  GridBase* FrbGridF;
  int mixed;
  RealD tol;
  int maxit;
  RealD mp_inner_tol;
  RealD mp_norm_mult;
  int ncall;
  long it_double;   // CG iterations in double precision
  long it_single;   // CG iterations in single precision
  RealD seconds;

  SchurCG(MobiusFermionF& DF, GridBase* FrbGridF_, int mixed_, RealD tol_, int maxit_, RealD mp_inner_tol_, RealD mp_norm_mult_)
    : LinF(DF), FrbGridF(FrbGridF_), mixed(mixed_), tol(tol_), maxit(maxit_), mp_inner_tol(mp_inner_tol_), mp_norm_mult(mp_norm_mult_),
      ncall(0), it_double(0), it_single(0), seconds(0.0) {}

  void operator()(LinearOperatorBase<LatticeFermionD>& LinD, const LatticeFermionD& in, LatticeFermionD& out) {
    RealD t = usecond();
    if (mixed) {
      MixedPrecisionConjugateGradient<LatticeFermionD, LatticeFermionF> MPCG(tol, maxit, 50, FrbGridF, LinF, LinD);
      MPCG.InnerTolerance = mp_inner_tol;
      MPCG.OuterLoopNormMult = mp_norm_mult;
      MPCG(in, out);
      it_single += MPCG.TotalInnerIterations;
      it_double += MPCG.TotalFinalStepIterations;
    } else {
      ConjugateGradient<LatticeFermionD> CG(tol, maxit);
      CG(LinD, in, out);
      it_double += CG.IterationsToComplete;
    }
    seconds += (usecond() - t) * 1.0e-6;
    ncall = ncall + 1;
  }

  void report(const std::string& name) {
    RealD n = std::max(ncall, 1);
    std::cout << GridLogMessage << "SOLVER " << name << ": mixed=" << mixed << "  solves " << ncall << "  iterations per solve: single "
              << it_single / n << "  double " << it_double / n << "  CG time per solve " << seconds / n << " s" << std::endl;
  }
};

// S(m_v) as a LinearFunction on 4D fields; one 5D red-black Schur CG solve per application.
class PropagatorOp : public LinearFunction<LatticeFermionD> {
public:
  using LinearFunction<LatticeFermionD>::operator();
  MobiusFermionD& D;
  SchurRedBlackDiagMooeeSolve<LatticeFermionD>& solver;
  LatticeFermionD src5;
  LatticeFermionD sol5;
  int nsolve;

  PropagatorOp(MobiusFermionD& D_, SchurRedBlackDiagMooeeSolve<LatticeFermionD>& solver_, GridBase* FGrid)
    : D(D_), solver(solver_), src5(FGrid), sol5(FGrid), nsolve(0) {}

  void operator()(const LatticeFermionD& in, LatticeFermionD& out) {
    D.ImportPhysicalFermionSource(in, src5);
    sol5 = Zero();
    solver(D, src5, sol5);
    D.ExportPhysicalFermionSolution(sol5, out);
    nsolve = nsolve + 1;
  }
};

int main(int argc, char** argv) {
  Grid_init(&argc, &argv);

  std::vector<Complex> boundary = {1, 1, 1, -1};
  const RealD b = 1.5;
  const RealD c = 0.5;

  RealD mv = 0.01;
  RealD msea = 0.01;
  RealD M5 = 1.5;
  int Ls = 16;
  int Nstop = 8;
  int Nk = 16;
  int Nm = 32;
  RealD eresid = 1.0e-6;
  int maxit = 8;
  RealD inner_tol = 1.0e-8;
  int inner_maxit = 100000;
  int mixed = 0;
  RealD mp_inner_tol = 1.0e-5;
  RealD mp_norm_mult = 2.0;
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
  if (GridCmdOptionExists(argv, argv + argc, "--nstop")) Nstop = std::stoi(GridCmdOptionPayload(argv, argv + argc, "--nstop"));
  if (GridCmdOptionExists(argv, argv + argc, "--nk")) Nk = std::stoi(GridCmdOptionPayload(argv, argv + argc, "--nk"));
  if (GridCmdOptionExists(argv, argv + argc, "--nm")) Nm = std::stoi(GridCmdOptionPayload(argv, argv + argc, "--nm"));
  if (GridCmdOptionExists(argv, argv + argc, "--eresid")) eresid = std::stod(GridCmdOptionPayload(argv, argv + argc, "--eresid"));
  if (GridCmdOptionExists(argv, argv + argc, "--maxit")) maxit = std::stoi(GridCmdOptionPayload(argv, argv + argc, "--maxit"));
  if (GridCmdOptionExists(argv, argv + argc, "--inner_tol")) inner_tol = std::stod(GridCmdOptionPayload(argv, argv + argc, "--inner_tol"));
  if (GridCmdOptionExists(argv, argv + argc, "--inner_maxit")) inner_maxit = std::stoi(GridCmdOptionPayload(argv, argv + argc, "--inner_maxit"));
  if (GridCmdOptionExists(argv, argv + argc, "--mixed")) mixed = std::stoi(GridCmdOptionPayload(argv, argv + argc, "--mixed"));
  if (GridCmdOptionExists(argv, argv + argc, "--mp_inner_tol")) mp_inner_tol = std::stod(GridCmdOptionPayload(argv, argv + argc, "--mp_inner_tol"));
  if (GridCmdOptionExists(argv, argv + argc, "--mp_norm_mult")) mp_norm_mult = std::stod(GridCmdOptionPayload(argv, argv + argc, "--mp_norm_mult"));
  if (GridCmdOptionExists(argv, argv + argc, "--out")) out_h5 = GridCmdOptionPayload(argv, argv + argc, "--out");
  if (out_h5 == "") {
    std::string base = cfg.substr(cfg.find_last_of('/') + 1);
    std::ostringstream fn;
    fn << "propagator_lowmode_" << base << "_mv" << mv << "_claude.h5";
    out_h5 = fn.str();
  }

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
  std::cout << GridLogMessage << "loaded " << cfg << "  Nc=" << Nc << std::endl;
  std::cout << GridLogMessage << "propagator_lowmode: mv=" << mv << " msea=" << msea << " M5=" << M5 << " Ls=" << Ls
            << " b=" << b << " c=" << c << " Nstop=" << Nstop << " Nk=" << Nk << " Nm=" << Nm << " eresid=" << eresid
            << " maxit=" << maxit << " inner_tol=" << inner_tol << " mixed=" << mixed << " mp_inner_tol=" << mp_inner_tol
            << " mp_norm_mult=" << mp_norm_mult << " out=" << out_h5 << std::endl;

  GridParallelRNG RNG4(UGrid);
  RNG4.SeedFixedIntegers({1, 2, 3, 4});

  MobiusFermionD::ImplParams Params(boundary);
  MobiusFermionD Ddwf(Umu, *FGrid, *FrbGrid, *UGrid, *UrbGrid, mv, M5, b, c, Params);

  LatticeGaugeFieldF UmuF(UGridF);
  precisionChange(UmuF, Umu);
  MobiusFermionF::ImplParams ParamsF(boundary);
  MobiusFermionF DdwfF(UmuF, *FGridF, *FrbGridF, *UGridF, *UrbGridF, mv, M5, b, c, ParamsF);

  // ConjugateGradient<LatticeFermionD> CG(inner_tol, inner_maxit);
  SchurCG CG(DdwfF, FrbGridF, mixed, inner_tol, inner_maxit, mp_inner_tol, mp_norm_mult);
  SchurRedBlackDiagMooeeSolve<LatticeFermionD> solver(CG);
  PropagatorOp S(Ddwf, solver, FGrid);

  Gamma g5(Gamma::Algebra::Gamma5);

  // ---------------- self-check: \gamma5-hermiticity, <y|S x> = <\gamma5 S \gamma5 y|x> (2 solves) ----------------
  {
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

  // ---------------- IRA on S ----------------
  S.nsolve = 0;
  RealD t0 = usecond();
  std::cout << GridLogMessage << "==== IRA on S(mv=" << mv << ") ====" << std::endl;
  ImplicitlyRestartedArnoldi<LatticeFermionD> IRA(S, Nstop, Nk, Nm, eresid, maxit, IRAlargestModulus);
  IRA.final_residual = false;   // the Rayleigh-quotient loop below computes the residuals (was: both, Nstop solves twice)
  std::vector<ComplexD> sval(Nm);
  std::vector<LatticeFermionD> W(Nm, LatticeFermionD(UGrid));
  LatticeFermionD src(UGrid);
  gaussian(RNG4, src);
  int Nconv = 0;
  IRA.calc(sval, W, src, Nconv);
  int nsolve_ira = S.nsolve;
  // std::cout << GridLogMessage << "  IRA Nconv=" << Nconv << " keeping " << Nstop << "  solves " << nsolve_ira
  //           << " (last " << Nstop << " = residual check)  IRA time " << (usecond() - t0) * 1.0e-6 << " s" << std::endl;
  std::cout << GridLogMessage << "  IRA Nconv=" << Nconv << " keeping " << Nstop << "  solves " << nsolve_ira
            << "  IRA time " << (usecond() - t0) * 1.0e-6 << " s" << std::endl;

  // ---------------- Rayleigh quotient, chirality, relative residual (Nstop more solves) ----------------
  std::vector<ComplexD> s(Nstop);
  std::vector<RealD> chi(Nstop);
  std::vector<RealD> resid(Nstop);
  LatticeFermionD Sv(UGrid);
  LatticeFermionD r(UGrid);
  for (int i = 0; i < Nstop; ++i) {
    RealD nn = std::sqrt(norm2(W[i]));
    W[i] = W[i] * (1.0 / nn);
    S(W[i], Sv);
    s[i] = innerProduct(W[i], Sv);
    r = Sv - s[i] * W[i];
    resid[i] = std::sqrt(norm2(r)) / std::hypot(s[i].real(), s[i].imag());
    r = g5 * W[i];
    chi[i] = real(innerProduct(W[i], r));
  }

  CG.report("all solves");

  std::vector<std::pair<RealD, int>> ord(Nstop);
  for (int i = 0; i < Nstop; ++i) {
    ord[i] = std::make_pair(-std::hypot(s[i].real(), s[i].imag()), i);
  }
  std::sort(ord.begin(), ord.end());

  std::vector<RealD> s_re(Nstop);
  std::vector<RealD> s_im(Nstop);
  std::vector<RealD> x_re(Nstop);
  std::vector<RealD> x_im(Nstop);
  std::vector<RealD> chi_s(Nstop);
  std::vector<RealD> resid_s(Nstop);
  std::cout << GridLogMessage << "PROP s  k   Re(s)   Im(s)   Re(x)   Im(x)   chi   resid_rel   Re s(msea)" << std::endl;
  for (int k = 0; k < Nstop; ++k) {
    int i = ord[k].second;
    ComplexD x = ComplexD(1.0, 0.0) / s[i] - ComplexD(mv, 0.0);
    ComplexD ssea = ComplexD(1.0, 0.0) / (x + ComplexD(msea, 0.0));
    s_re[k] = s[i].real();
    s_im[k] = s[i].imag();
    x_re[k] = x.real();
    x_im[k] = x.imag();
    chi_s[k] = chi[i];
    resid_s[k] = resid[i];
    std::cout << GridLogMessage << "PROP s  " << k << "  " << std::setprecision(8) << s_re[k] << "  " << s_im[k] << "  "
              << x_re[k] << "  " << x_im[k] << "  " << std::setprecision(4) << chi_s[k] << "  " << resid_s[k] << "  "
              << ssea.real() << std::endl;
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
    write(WR, "Nstop", Nstop);
    write(WR, "Nk", Nk);
    write(WR, "Nm", Nm);
    write(WR, "eresid", eresid);
    write(WR, "inner_tol", inner_tol);
    write(WR, "mixed", mixed);
    write(WR, "mp_inner_tol", mp_inner_tol);
    write(WR, "mp_norm_mult", mp_norm_mult);
    write(WR, "Nconv", Nconv);
    write(WR, "nsolve_ira", nsolve_ira);
    write(WR, "s_re", s_re);
    write(WR, "s_im", s_im);
    write(WR, "x_re", x_re);
    write(WR, "x_im", x_im);
    write(WR, "chi", chi_s);
    write(WR, "resid_rel", resid_s);
    }
    std::filesystem::rename(tmp_h5, out_h5);
    std::cout << GridLogMessage << "wrote " << Nstop << " modes to " << out_h5 << " (HDF5)" << std::endl;
  }

  std::cout << GridLogMessage << "propagator_lowmode done, total " << (usecond() - t0) * 1.0e-6 << " s (from IRA start)" << std::endl;
  Grid_finalize();
  return 0;
}
