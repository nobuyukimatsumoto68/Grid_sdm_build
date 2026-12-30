/*
 * flow_polyakov_claude.cc
 *
 * Flowed Polyakov loop, topological charge and energy density along the Wilson flow, one h5 file per gauge configuration.
 * For the finite-temperature ensembles: locate the deconfinement transition / crossover (Polyakov-loop susceptibility) and
 * measure Q at a flow time that does not wrap around the short temporal direction, sqrt(8 t) < N_t / 2.
 * Plan: grid_claude/nf1_topological_vev_measurement_impl_plan_claude.md, chunk 1.
 *
 * Methods:
 *   Wilson flow, RK3 integrator: M. Luescher, JHEP 08 (2010) 071, arXiv:1006.4518 (Grid WilsonFlow).
 *   Normalization: the flow action and the plaquette energy both use WilsonGaugeAction(N_c) set HERE, because Grid before
 *   2025-08-20 has a hardcoded 3.0 in both places (flow time and energy wrong for N_c = 4). The clover energy has no such factor.
 *   Flowed Polyakov loop: P. Petreczky, H.-P. Schadler, PRD 92 (2015) 094517, arXiv:1509.07874.
 *   Q clover: WilsonLoops::TopologicalCharge; Q 5Li: P. de Forcrand, M. Garcia Perez, I.-O. Stamatescu,
 *   NPB 499 (1997) 409, hep-lat/9701012 (WilsonLoops::TopologicalCharge5Li).
 *
 * Input: --list <file>, one configuration per line: "<gauge file> <output h5>". Existing outputs are skipped (rerun = resume);
 * missing gauge files are skipped. Each h5 is written to <file>.tmp<time> and renamed only when complete.
 *
 * Output arrays over the measurement steps (step 0 and every MEAS): t, polyakov_re, polyakov_im (spatial average, trace / N_c),
 * t2E_plaq, t2E_clover, Q_clover, Q5Li; plus plaq0.
 *
 * Usage: flow_polyakov_claude --list <file> --grid 16.16.16.8 --mpi 1.1.1.1
 * One or several MPI ranks per process; several processes on one node each get their own list.
 * Env: FLOW_STEPS (100), FLOW_STEP_SIZE (0.02), FLOW_MEAS (10)  -> t = 0, 0.2, ..., 2.0
 *      FLOW_DEADLINE_EPOCH (graceful stop, 0 = off), FLOW_TPT_SECONDS (first estimate of the time per config).
 */
#include <Grid/Grid.h>
#include <cstdlib>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

// older Grid versions do not define GRID_ASSERT
#ifndef GRID_ASSERT
#include <cassert>
#define GRID_ASSERT(b) assert(b)
#endif

using namespace Grid;

static double env_or(const char* name, double def)
{
  const char* e = std::getenv(name);
  if (e == nullptr) {
    return def;
  }
  return std::atof(e);
}

int main(int argc, char** argv)
{
  Grid_init(&argc, &argv);

  if (!GridCmdOptionExists(argv, argv + argc, "--list")) {
    std::cout << GridLogError << "--list required" << std::endl;
    Grid_finalize();
    return 1;
  }
  const std::string listfile = GridCmdOptionPayload(argv, argv + argc, "--list");

  const int nsteps = (int)env_or("FLOW_STEPS", 100);
  const double eps = env_or("FLOW_STEP_SIZE", 0.02);
  const int meas = (int)env_or("FLOW_MEAS", 10);
  const long deadline = (long)env_or("FLOW_DEADLINE_EPOCH", 0);
  double max_dur = env_or("FLOW_TPT_SECONDS", 0.0);
  const double margin = 1.2;

  std::vector<std::string> cfgs;
  std::vector<std::string> outs;
  {
    std::ifstream in(listfile);
    GRID_ASSERT(in.good());
    std::string a;
    std::string b;
    while (in >> a >> b) {
      cfgs.push_back(a);
      outs.push_back(b);
    }
  }

  GridCartesian* UGrid = SpaceTimeGrid::makeFourDimGrid(GridDefaultLatt(),
                                                        GridDefaultSimd(Nd, vComplex::Nsimd()),
                                                        GridDefaultMpi());
  LatticeGaugeField Umu(UGrid);
  LatticeGaugeField Uflow(UGrid);

  // SU(N_c)-normalized flow action, independent of the default inside the Grid version used (see header)
  WilsonGaugeAction<PeriodicGimplR> SGflow((RealD)Nc);
  const RealD vol = UGrid->gSites();
  // private temporary name: two jobs that accidentally share an output never write the same file
  const std::string tmptag = ".tmp" + std::to_string((long)std::time(nullptr));

  std::cout << GridLogMessage << "# flow_polyakov: list=" << listfile << " n=" << cfgs.size() << " steps=" << nsteps
            << " eps=" << eps << " meas=" << meas << std::endl;

  for (int i = 0; i < (int)cfgs.size(); i++) {
    if (std::filesystem::exists(outs[i])) {
      continue;
    }
    if (!std::filesystem::exists(cfgs[i])) {
      std::cout << GridLogMessage << "# skipping (no gauge file) " << cfgs[i] << std::endl;
      continue;
    }
    // stop before the wall if the next config would not finish (max_dur = longest config so far)
    // decided by the boss rank and shared, so that all ranks stop together
    if (deadline > 0) {
      uint64_t stop = 0;
      if (UGrid->IsBoss() && (double)std::time(nullptr) + margin * max_dur > (double)deadline) {
        stop = 1;
      }
      UGrid->GlobalSum(stop);
      if (stop > 0) {
        std::cout << GridLogMessage << "# deadline: stopping before " << cfgs[i] << std::endl;
        break;
      }
    }
    const double w0 = usecond();

    FieldMetaData header;
    NerscIO::readConfiguration(Umu, header, cfgs[i]);
    const RealD plaq0 = WilsonLoops<PeriodicGimplR>::avgPlaquette(Umu);

    std::vector<RealD> tv;
    std::vector<RealD> lre;
    std::vector<RealD> lim;
    std::vector<RealD> t2Ep;
    std::vector<RealD> t2Ec;
    std::vector<RealD> qc;
    std::vector<RealD> q5;
    WilsonFlow<PeriodicGimplR> WF(eps, nsteps, meas);
    WF.resetActions();
    WF.setGaugeAction(&SGflow);
    // the measurement callback must capture the output vectors (std::function interface of WilsonFlow)
    WF.addMeasurement(meas, [&tv, &lre, &lim, &t2Ep, &t2Ec, &qc, &q5, &SGflow, vol](int step, RealD t, const PeriodicGimplR::GaugeField& U) {
      ComplexD pol = WilsonLoops<PeriodicGimplR>::avgPolyakovLoop(U);
      tv.push_back(t);
      lre.push_back(pol.real());
      lim.push_back(pol.imag());
      // t^2 E = 2 t^2 S[U; beta = N_c] / V (plaquette form); not energyDensityPlaquette, which has the 3.0 in older Grid
      t2Ep.push_back(2.0 * t * t * SGflow.S(U) / vol);
      t2Ec.push_back(WilsonFlow<PeriodicGimplR>::energyDensityCloverleaf(t, U));
      qc.push_back(WilsonLoops<PeriodicGimplR>::TopologicalCharge(U));
      q5.push_back(WilsonLoops<PeriodicGimplR>::TopologicalCharge5Li(U));
    });
    WF.smear(Uflow, Umu);

    if (UGrid->IsBoss()) {
      std::filesystem::create_directories(std::filesystem::path(outs[i]).parent_path());
      const std::string tmp = outs[i] + tmptag;
      {
        Hdf5Writer WR(tmp);
        write(WR, "t", tv);
        write(WR, "polyakov_re", lre);
        write(WR, "polyakov_im", lim);
        write(WR, "t2E_plaq", t2Ep);
        write(WR, "t2E_clover", t2Ec);
        write(WR, "Q_clover", qc);
        write(WR, "Q5Li", q5);
        write(WR, "plaq0", plaq0);
      }
      std::filesystem::rename(tmp, outs[i]);
    }
    const double dur = (usecond() - w0) * 1.0e-6;
    if (dur > max_dur) {
      max_dur = dur;
    }
    std::cout << GridLogMessage << "# done " << (i + 1) << "/" << cfgs.size() << " " << outs[i] << "  "
              << dur << " s  t=" << tv.back() << " |L|=" << std::hypot(lre.back(), lim.back())
              << " Q5Li=" << q5.back() << std::endl;
  }
  std::cout << GridLogMessage << "# flow_polyakov finished" << std::endl;
  Grid_finalize();
  return 0;
}
