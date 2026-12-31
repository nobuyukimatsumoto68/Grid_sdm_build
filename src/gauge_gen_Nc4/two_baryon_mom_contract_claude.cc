/*
 * two_baryon_mom_contract_claude.cc
 *
 * Two-baryon correlators with MOMENTUM-PROJECTED sinks (Step 1: P = 0, both baryons at
 * rest) plus the v1 fixed-point sinks, for the SU(Nc=4) SDM scattering study. Reads the
 * stored q00 point-to-all propagator records (point2all_prop_dumper_claude.cc); the
 * reading / sink-smearing path is copied from two_baryon_gevp_contract_claude.cc, which
 * stays untouched as the validated production reference.
 *
 * Operators. Source op = (source set s, corner pair (a,b)), corners {0, L_mu/2}^3 indexed
 * by bits (bit0 -> x, bit1 -> y, bit2 -> z); ALL 28 pairs a<b per set (averaging over
 * equivalent pairs is done in python). Sink kinds k: k = 0 point sink, k >= 1 one per
 * --sink-smear w N (covariant Gaussian on the q00 sink index). Per sink kind:
 *   C2Bp0 : P = 0 sink  B(0) B(0)   (baryon blocks, two_baryon_momblock_claude.h)
 *   C2Bfp : fixed-point sink corner pairs {0,1},{0,3},{0,7} (as v1)
 *   CB    : single baryon p = 0 per corner
 * All of them go into one rectangular C(t) for the asymmetric GEVP (left column of the
 * user's note asymm_gevp.pdf: C(t0)^+ C(t) v = lambda v).
 *
 * References:
 *   W. Detmold, K. Orginos, PRD 87 (2013) 114512, arXiv:1207.1452;
 *   T. Doi, M. G. Endres, CPC 184 (2013) 117, arXiv:1205.0585 (block contraction);
 *   B. Blossier et al., JHEP 0904:094 (2009), arXiv:0902.1265 (GEVP);
 *   Grid: P. Boyle et al., arXiv:1512.03487.
 * Plan: two_baryon_irrep_ops_impl_plan_claude.md (this directory).
 *
 * Source frames (Chunk 6, 2026-12-16): the corner geometry may be translated (dumper --origin x y z t).
 * The origin is read from the records; fixed-point sink corners are translated with it, and every output
 * series is written in t - t_origin (no sign: 4- and 8-quark operators, (-1)^4 under the AP time wrap).
 *
 * CLI:
 *   --src <file.prop.lime>   repeatable, one per source set (set index = order)
 *   --out <file.h5>
 *   --config <NERSC cfg>     gauge field for sink smearing (cold if absent)
 *   --sink-smear <w> <N>     repeatable; each adds one smeared sink kind
 *   --pairs all|anchored     source pairs (default all = 28; anchored = {0,1},{0,3},{0,7})
 *   --check <n>              per-site Laplace self-check at n random site pairs (default 4)
 *   --srcB <file.prop.lime>  CROSS-FRAME mode (2026-12-18): frame-B q00 per source set (same order as --src);
 *                            writes C2Bx_sk<k>_set<s>_A<a>_B<b> (64 pairs), CBA_/CBB_ single baryons; same t0 needed
 *   --brute                  P = 0 vs brute-force double sink sum (host LU), pairs (0,1),(0,7)
 *                            of set 0, every sink kind; pair (a,a) = 0. Small lattices only.
 *                            With --relsep also C_r(t) vs brute sum_x det Q(x, x+r) at a few r.
 *   --relsep                 Chunk 8 (2026-12-31): RELATIVE-SEPARATION P = 0 sink C_r(t) = 24^4 sum_x det Q(x, x+r)
 *                            for all r (FFT), reduced to cubic orbits of r, summed over the source pairs of each
 *                            source class (pair separation^2): RS_sk<k>_set<s>_cls<c> (orbit-major nOrb x T) + rsmeta.
 *                            Per-pair self-check sum_orbits == C0. Single rank. Default kind: 0 (point sink).
 *   --relsep-kind <k>        repeatable: sink kinds with RS output (default 0 only)
 */

#include <Grid/Grid.h>
#include <algorithm>
#include <vector>
#include <string>
#include <sstream>
#include <memory>
#include <random>

#include "two_baryon_momblock_claude.h"

using namespace std;
using namespace Grid;

static const int n_src = 8; // 8 spatial corners {0, L_mu/2}^3

typedef std::vector<std::vector<ComplexD>> CMat; // small dense complex matrix
typedef std::array<int,2> Pair;

static const RealD POW24_4 = 24.0*24.0*24.0*24.0; // (4!)^4

// Scalar complex determinant via the Leibniz formula (reference for the self-check).
// Copied from two_baryon_gevp_contract_claude.cc.
static ComplexD detLeibniz(const std::vector<std::vector<ComplexD>> &A)
{
  int n = A.size();
  std::vector<int> perm(n);
  for(int i=0;i<n;i++) perm[i]=i;
  ComplexD det = 0.0;
  do {
    int inv=0;
    for(int i=0;i<n;i++)
      for(int j=i+1;j<n;j++)
        if(perm[i]>perm[j]) inv++;
    double sign = (inv%2==0) ? 1.0 : -1.0;
    ComplexD term = sign;
    for(int i=0;i<n;i++) term *= A[i][perm[i]];
    det += term;
  } while(std::next_permutation(perm.begin(), perm.end()));
  return det;
}

// Extract the 4x4 colour block of a LatticeColourMatrix at global site X.
static CMat colourBlockAt(const LatticeColourMatrix &q, const Coordinate &X)
{
  ColourMatrix cm;
  peekSite(cm, q, X);
  CMat P(Nc, std::vector<ComplexD>(Nc));
  for(int i=0;i<Nc;i++)
    for(int j=0;j<Nc;j++)
      P[i][j] = static_cast<ComplexD>(cm()()(i,j));
  return P;
}

// Complex determinant via Gaussian elimination with partial pivoting (host, O(n^3)).
// Copied from two_baryon_corr_claude.cc (reformatted). Independent of the Laplace blocks.
static ComplexD detLU(CMat A)
{
  int n = A.size();
  ComplexD det(1.0, 0.0);
  for(int k=0; k<n; k++){
    int piv = k;
    double best = abs(A[k][k]);
    for(int i=k+1; i<n; i++){
      double v = abs(A[i][k]);
      if( v > best ){
        best = v;
        piv = i;
      }
    }
    if( best == 0.0 ) return ComplexD(0.0, 0.0);
    if( piv != k ){
      std::swap(A[piv], A[k]);
      det = det * ComplexD(-1.0, 0.0);
    }
    det = det * A[k][k];
    ComplexD inv = ComplexD(1.0, 0.0) / A[k][k];
    for(int i=k+1; i<n; i++){
      ComplexD f = A[i][k] * inv;
      for(int j=k+1; j<n; j++){
        A[i][j] = A[i][j] - f * A[k][j];
      }
    }
  }
  return det;
}

// Brute-force P = 0 reference C(t) = 24^4 sum_{x1,x2} det Q(x1,x2) with host LU
// (V3^2 site pairs per t: small lattices only, single rank).
static std::vector<ComplexD> BruteP0(const LatticeColourMatrix &qa, const LatticeColourMatrix &qb,
                                     const Coordinate &latt)
{
  GridBase *grid = qa.Grid();
  assert( grid->ProcessorCount() == 1 && "--brute needs a single rank" );
  int64_t vol = grid->gSites();
  std::vector<LatticeColourMatrix::scalar_object> ha(vol);
  std::vector<LatticeColourMatrix::scalar_object> hb(vol);
  unvectorizeToLexOrdArray(ha, qa);
  unvectorizeToLexOrdArray(hb, qb);
  int T  = latt[Tdir];
  int V3 = latt[0] * latt[1] * latt[2];
  std::vector<ComplexD> C(T, ComplexD(0.0, 0.0));
  CMat Q(8, std::vector<ComplexD>(8));
  for(int t=0; t<T; t++){
    ComplexD acc(0.0, 0.0);
    for(int x1=0; x1<V3; x1++){
      int64_t l1 = x1 + (int64_t)V3 * t;   // lexicographic: x fastest, t slowest
      for(int x2=0; x2<V3; x2++){
        int64_t l2 = x2 + (int64_t)V3 * t;
        for(int i=0; i<Nc; i++){
          for(int j=0; j<Nc; j++){
            Q[i][j]       = ha[l1]()()(i,j);
            Q[i][j+Nc]    = hb[l1]()()(i,j);
            Q[i+Nc][j]    = ha[l2]()()(i,j);
            Q[i+Nc][j+Nc] = hb[l2]()()(i,j);
          }
        }
        acc += detLU(Q);
      }
    }
    C[t] = POW24_4 * acc;
  }
  return C;
}

// Brute-force relative-separation reference (Chunk 8): C_r(t) = 24^4 sum_x det Q(x, x + r), host LU,
// small lattices only, single rank. r = spatial separation (components in [0, L)).
static std::vector<ComplexD> BruteRelSep(const LatticeColourMatrix &qa, const LatticeColourMatrix &qb,
                                         const Coordinate &latt, const std::array<int,3> &r)
{
  GridBase *grid = qa.Grid();
  assert( grid->ProcessorCount() == 1 && "--brute needs a single rank" );
  int64_t vol = grid->gSites();
  std::vector<LatticeColourMatrix::scalar_object> ha(vol);
  std::vector<LatticeColourMatrix::scalar_object> hb(vol);
  unvectorizeToLexOrdArray(ha, qa);
  unvectorizeToLexOrdArray(hb, qb);
  int T  = latt[Tdir];
  int Lx = latt[0];
  int Ly = latt[1];
  int Lz = latt[2];
  int V3 = Lx * Ly * Lz;
  std::vector<ComplexD> C(T, ComplexD(0.0, 0.0));
  CMat Q(8, std::vector<ComplexD>(8));
  for(int t=0; t<T; t++){
    ComplexD acc(0.0, 0.0);
    for(int z=0; z<Lz; z++){
      for(int y=0; y<Ly; y++){
        for(int x=0; x<Lx; x++){
          int64_t l1 = x + Lx * (y + Ly * z) + (int64_t)V3 * t;
          int x2 = (x + r[0]) % Lx;
          int y2 = (y + r[1]) % Ly;
          int z2 = (z + r[2]) % Lz;
          int64_t l2 = x2 + Lx * (y2 + Ly * z2) + (int64_t)V3 * t;
          for(int i=0; i<Nc; i++){
            for(int j=0; j<Nc; j++){
              Q[i][j]       = ha[l1]()()(i,j);
              Q[i][j+Nc]    = hb[l1]()()(i,j);
              Q[i+Nc][j]    = ha[l2]()()(i,j);
              Q[i+Nc][j+Nc] = hb[l2]()()(i,j);
            }
          }
          acc += detLU(Q);
        }
      }
    }
    C[t] = POW24_4 * acc;
  }
  return C;
}

// Chunk 8 self-check: max_t |sum_orbits C_orb(t) - C0(t)| / max_t |C0(t)| (orbit sums cover every r once).
static RealD relSepSumCheck(const std::vector<ComplexD> &orb, int nOrb, int T, const std::vector<ComplexD> &c0)
{
  RealD c0max = 0.0;
  for(int t=0; t<T; t++){
    c0max = std::max(c0max, (RealD)abs(c0[t]));
  }
  RealD worst = 0.0;
  for(int t=0; t<T; t++){
    ComplexD sum(0.0, 0.0);
    for(int o=0; o<nOrb; o++){
      sum += orb[(int64_t)o * T + t];
    }
    worst = std::max(worst, (RealD)(abs(sum - c0[t]) / (c0max + 1e-300)));
  }
  return worst;
}

// Row-major 8x8 Q from the four colour blocks; block map of two_baryon_corr_prod_claude.cc:
//   rows 0-3 = sink x1, rows 4-7 = sink x2, cols 0-3 = source a, cols 4-7 = source b.
static void assembleQ8(const CMat &OO, const CMat &OM, const CMat &MO, const CMat &MM,
                       ComplexD *Q8)
{
  for(int i=0;i<Nc;i++){
    for(int j=0;j<Nc;j++){
      Q8[8*i      + j]      = OO[i][j];
      Q8[8*i      + j + Nc] = OM[i][j];
      Q8[8*(i+Nc) + j]      = MO[i][j];
      Q8[8*(i+Nc) + j + Nc] = MM[i][j];
    }
  }
}

// Per-record metadata written by the dumper (field order MUST match
// point2all_prop_dumper_claude.cc PropRecord for deserialisation).
class PropRecord: Serializable {
public:
  GRID_SERIALIZABLE_CLASS_MEMBERS(PropRecord,
    std::string,      config,
    std::vector<int>, srcCoord,
    int,              srcIndex,
    double,           mass,
    double,           M5,
    double,           b,
    double,           c,
    int,              Ls,
    double,           smearWidth,
    int,              smearNiter,
    std::string,      store,
    std::string,      prec);
};

// One correlator series C(t).
class CorrFile: Serializable {
public:
  GRID_SERIALIZABLE_CLASS_MEMBERS(CorrFile, std::vector<Complex>, data);
};

// Run / operator metadata.
class MomMeta: Serializable {
public:
  GRID_SERIALIZABLE_CLASS_MEMBERS(MomMeta,
    std::string,         config,
    double,              mass,
    double,              M5,
    double,              b,
    double,              c,
    int,                 Ls,
    int,                 T,
    int,                 nSet,
    std::vector<double>, srcSetWidth,     // per source set
    std::vector<int>,    srcSetNiter,
    int,                 nPair,
    std::vector<int>,    pairFlat,        // 2*nPair: source pairs (a,b)
    int,                 nSnkFp,
    std::vector<int>,    snkFpFlat,       // 2*nSnkFp: fixed-point sink pairs (c,d)
    int,                 nSinkKind,
    std::vector<double>, sinkWidth,       // per sink kind (kind 0 = point: 0)
    std::vector<int>,    sinkNiter,
    std::vector<int>,    subsetFlat,      // 4*70
    std::vector<double>, subsetSign,      // 70
    std::vector<int>,    origin,          // source frame origin (x,y,z,t); outputs are in t - t_origin
    std::vector<int>,    originB,         // CROSS-FRAME mode: origin of frame B (= origin when not cross)
    double,              checkMaxRel);    // per-site Laplace self-check
};

// Chunk 8 relative-separation sink metadata (separate record "rsmeta" so MomMeta stays unchanged).
class RelSepMeta: Serializable {
public:
  GRID_SERIALIZABLE_CLASS_MEMBERS(RelSepMeta,
    int,                 nOrb,
    std::vector<int>,    orbitFlat,       // 3*nOrb: sorted min-image (n1,n2,n3)
    std::vector<int>,    orbitMult,       // nOrb
    std::vector<int>,    kinds,           // sink kinds with RS output
    int,                 nClass,
    std::vector<int>,    classR2,         // source-pair separation^2 per class
    std::vector<int>,    classNpair,      // pairs summed per class
    double,              sumCheckMaxRel); // max over pairs of |sum_orbits - C0| / max|C0|
};

// Read one q00 source set (n_src single-precision records), promote to double.
// Copied from two_baryon_gevp_contract_claude.cc.
static void readQ00Set(const std::string &infile,
                       GridCartesian *UGrid, GridCartesian *UGridF,
                       std::vector<LatticeColourMatrix> &q00,
                       std::vector<PropRecord> &recs)
{
  q00.assign(n_src, LatticeColourMatrix(UGrid));
  recs.assign(n_src, PropRecord());
  std::vector<bool> got(n_src, false);

  ScidacReader RD;
  RD.open(infile);
  for(int r=0; r<n_src; r++){
    LatticeColourMatrixF q00F(UGridF);
    PropRecord rec;
    RD.readScidacFieldRecord(q00F, rec);

    int idx = rec.srcIndex;
    assert( idx >= 0 && idx < n_src && "srcIndex out of range" );
    assert( rec.store == std::string("q00") && "record store != q00" );
    assert( !got[idx] && "duplicate srcIndex in file" );

    precisionChange(q00[idx], q00F);
    recs[idx] = rec;
    got[idx]  = true;
  }
  RD.close();
  for(int i=0; i<n_src; i++) assert( got[i] && "missing a corner record" );
}

static Coordinate cornerCoord(int corner, int t, const Coordinate &latt)
{
  Coordinate X(Nd, 0);
  for(int mu=0; mu<3; mu++){
    X[mu] = ((corner>>mu)&1) * (latt[mu]/2);
  }
  X[Tdir] = t;
  return X;
}

// Sink corner c of the frame with spatial origin o (2026-12-16, Chunk 6): o + {0, L/2}^3 mod L.
static Coordinate cornerCoordO(int corner, int t, const Coordinate &latt, const std::vector<int> &o)
{
  Coordinate X(Nd, 0);
  for(int mu=0; mu<3; mu++){
    X[mu] = (o[mu] + ((corner>>mu)&1) * (latt[mu]/2)) % latt[mu];
  }
  X[Tdir] = t;
  return X;
}

// Squared minimum-image separation of source corner a (frame origin oA) and corner b (frame origin oB).
static int pairSepR2(int a, int b, const Coordinate &latt, const std::vector<int> &oA, const std::vector<int> &oB)
{
  Coordinate XA = cornerCoordO(a, 0, latt, oA);
  Coordinate XB = cornerCoordO(b, 0, latt, oB);
  int r2 = 0;
  for(int mu=0; mu<3; mu++){
    int d = RelSepOrbits::MinImage(XB[mu] - XA[mu], latt[mu]);
    r2 += d * d;
  }
  return r2;
}

// Chunk 8: relative-separation sink of one source pair: FFT correlation (w[6] = C(r,t) afterwards), orbit
// reduction, per-pair self-check against its P = 0 sink c0, accumulation into its source-class sum acc.
// w = 7 work fields (D1, D2, W, F1, F2, acc, C).
static void relSepPair(TwoBaryonBlocks &blocks, FFT &fft, const RelSepOrbits &orb,
                       const LatticeColourMatrix &qa, const LatticeColourMatrix &qb,
                       std::vector<LatticeComplex> &w, int T, const std::vector<ComplexD> &c0,
                       std::vector<ComplexD> &acc, RealD &sumCheck)
{
  blocks.RelSepCorr(qa, qb, fft, w[0], w[1], w[2], w[3], w[4], w[5], w[6]);
  std::vector<ComplexD> orbv((size_t)orb.nOrb * T, ComplexD(0.0, 0.0));
  orb.Reduce(w[6], orbv);
  RealD rel = relSepSumCheck(orbv, orb.nOrb, T, c0);
  sumCheck = std::max(sumCheck, rel);
  for(size_t i=0; i<orbv.size(); i++){
    acc[i] += orbv[i];
  }
}

// Chunk 8 --brute: C(r,t) (field from relSepPair) vs BruteRelSep at a few r; returns max over r, t of
// |FFT - brute| / max_{r,t} |C(r,t)| (natural scale of the field: FFT rounding is absolute at that level, and
// C_r vanishes at r = 0, so a per-r scale would compare rounding noise with rounding noise).
static RealD relSepBrute(const LatticeColourMatrix &qa, const LatticeColourMatrix &qb, const LatticeComplex &C,
                         const Coordinate &latt, const std::vector<ComplexD> &c0)
{
  int T = latt[Tdir];
  int h = latt[0] / 2;
  std::vector<std::array<int,3>> rs = { {0,0,0}, {1,0,0}, {1,2,3}, {h,0,0}, {h,h,h} };
  // RealD c0max = 0.0;
  // for(int t=0; t<T; t++){
  //   c0max = std::max(c0max, (RealD)abs(c0[t]));
  // }
  std::vector<LatticeComplex::scalar_object> hostC(C.Grid()->gSites());
  unvectorizeToLexOrdArray(hostC, C);
  RealD fmax = 0.0;
  for(size_t l=0; l<hostC.size(); l++){
    fmax = std::max(fmax, (RealD)abs(TensorRemove(hostC[l])));
  }
  RealD worst = 0.0;
  for(size_t ir=0; ir<rs.size(); ir++){
    std::vector<ComplexD> ref = BruteRelSep(qa, qb, latt, rs[ir]);
    // RealD scale = 1.0e-12 * c0max;
    // for(int t=0; t<T; t++){
    //   scale = std::max(scale, (RealD)abs(ref[t]));
    // }
    RealD scale = fmax;
    RealD rel = 0.0;
    for(int t=0; t<T; t++){
      Coordinate X(Nd, 0);
      X[0] = rs[ir][0];
      X[1] = rs[ir][1];
      X[2] = rs[ir][2];
      X[Tdir] = t;
      TComplex v;
      peekSite(v, C, X);
      rel = std::max(rel, (RealD)(abs(TensorRemove(v) - ref[t]) / (scale + 1e-300)));
    }
    std::cout << GridLogMessage << "BRUTE relsep r=(" << rs[ir][0] << "," << rs[ir][1] << "," << rs[ir][2]
              << ") max |FFT - brute| / max|C| = " << rel << std::endl;
    worst = std::max(worst, rel);
  }
  return worst;
}

// Time relative to the source time: out[t] = v[(t + t0) mod T].
static std::vector<ComplexD> rollT(const std::vector<ComplexD> &v, int t0)
{
  int T = v.size();
  std::vector<ComplexD> out(T);
  for(int t=0; t<T; t++){
    out[t] = v[(t + t0) % T];
  }
  return out;
}

static void writeCorr(Hdf5Writer &WR, const std::string &name, const std::vector<ComplexD> &v)
{
  CorrFile CF;
  CF.data.resize(v.size());
  for(size_t t=0; t<v.size(); t++){
    CF.data[t] = v[t];
  }
  write(WR, name, CF);
}

int main(int argc, char ** argv)
{
  Grid_init(&argc, &argv);

  // ------------------------------------------------------------------
  // CLI
  // ------------------------------------------------------------------
  std::vector<std::string> srcFiles;
  std::vector<std::string> srcFilesB;      // CROSS-FRAME mode (2026-12-18): frame-B q00 files, same set order as --src
  std::string outfile = "ColdConfig.mom.h5";
  std::string configFile;
  std::vector<RealD> sinkWidth;   // per sink kind; kind 0 = point sink
  std::vector<int>   sinkNiter;
  std::string pairMode = "all";
  int nCheck = 4;
  bool doBrute = false;
  bool doRelSep = false;              // Chunk 8 (2026-12-31)
  std::vector<int> relSepKinds;
  sinkWidth.push_back(0.0);
  sinkNiter.push_back(0);
  for(int i=0; i<argc; i++){
    std::string arg(argv[i]);
    if( arg == "--src" )    srcFiles.push_back(argv[i+1]);
    if( arg == "--srcB" )   srcFilesB.push_back(argv[i+1]);
    if( arg == "--out" )    outfile = argv[i+1];
    if( arg == "--config" ) configFile = argv[i+1];
    if( arg == "--pairs" )  pairMode = argv[i+1];
    if( arg == "--check" )  nCheck = std::stoi(argv[i+1]);
    if( arg == "--brute" )  doBrute = true;
    if( arg == "--relsep" ) doRelSep = true;
    if( arg == "--relsep-kind" ) relSepKinds.push_back(std::stoi(argv[i+1]));
    if( arg == "--sink-smear" ){
      RealD w = std::stod(argv[i+1]);
      int   N = std::stoi(argv[i+2]);
      assert( w > 0.0 && N > 0 && "--sink-smear needs w > 0 and N > 0" );
      sinkWidth.push_back(w);
      sinkNiter.push_back(N);
    }
  }
  if( srcFiles.empty() ) srcFiles.push_back("ColdConfig.prop.lime");
  assert( pairMode == "all" || pairMode == "anchored" );
  int nSinkKind = sinkWidth.size();
  if( doRelSep && relSepKinds.empty() ) relSepKinds.push_back(0);
  for(size_t i=0; i<relSepKinds.size(); i++){
    assert( relSepKinds[i] >= 0 && relSepKinds[i] < nSinkKind && "--relsep-kind out of range" );
  }

  // ------------------------------------------------------------------
  // Grids (double for contraction, single to read the F records).
  // ------------------------------------------------------------------
  Coordinate latt        = GridDefaultLatt();
  Coordinate mpi_layout  = GridDefaultMpi();
  GridCartesian * UGrid  = SpaceTimeGrid::makeFourDimGrid(latt,
                             GridDefaultSimd(Nd, vComplex::Nsimd()),  mpi_layout);
  GridCartesian * UGridF = SpaceTimeGrid::makeFourDimGrid(latt,
                             GridDefaultSimd(Nd, vComplexF::Nsimd()), mpi_layout);
  int T = latt[Tdir];

  std::cout << GridLogMessage << "lattice = "
            << latt[0] << "." << latt[1] << "." << latt[2] << "." << latt[3] << std::endl;
  std::cout << GridLogMessage << "output  = " << outfile << std::endl;
  for(size_t s=0; s<srcFiles.size(); s++)
    std::cout << GridLogMessage << "source set [" << s << "] " << srcFiles[s] << std::endl;
  for(int k=0; k<nSinkKind; k++)
    std::cout << GridLogMessage << "sink kind [" << k << "] w=" << sinkWidth[k]
              << " N=" << sinkNiter[k] << std::endl;

  // ------------------------------------------------------------------
  // Read the source sets: q00[set][corner].
  // ------------------------------------------------------------------
  int nSet = srcFiles.size();
  std::vector<std::vector<LatticeColourMatrix>> q00(nSet);
  std::vector<std::vector<PropRecord>>          recs(nSet);
  for(int s=0; s<nSet; s++){
    readQ00Set(srcFiles[s], UGrid, UGridF, q00[s], recs[s]);
    for(int i=0; i<n_src; i++){
      const PropRecord &R = recs[s][i];
      std::cout << GridLogMessage << "  set " << s << " corner " << i
                << " coord=(" << R.srcCoord[0] << "," << R.srcCoord[1] << ","
                << R.srcCoord[2] << "," << R.srcCoord[3] << ")"
                << " w=" << R.smearWidth << " N=" << R.smearNiter
                << " norm2=" << norm2(q00[s][i]) << std::endl;
    }
  }

  // Source frame origin (Chunk 6): corner 0 of set 0; every corner of every set must be origin + offset.
  std::vector<int> origin(Nd, 0);
  for(int mu=0; mu<Nd; mu++){
    origin[mu] = recs[0][0].srcCoord[mu];
  }
  for(int s=0; s<nSet; s++){
    for(int i=0; i<n_src; i++){
      Coordinate X = cornerCoordO(i, origin[Tdir], latt, origin);
      for(int mu=0; mu<Nd; mu++){
        assert( recs[s][i].srcCoord[mu] == X[mu] && "source records do not form one translated corner frame" );
      }
    }
  }
  std::cout << GridLogMessage << "source frame origin = (" << origin[0] << "," << origin[1] << ","
            << origin[2] << "," << origin[3] << "); outputs in t - " << origin[3] << std::endl;

  // CROSS-FRAME mode (2026-12-18, plan Chunk 6): second frame B with the same source sets, all 64 pairs
  // (corner a of frame A, corner b of frame B) at P = 0; direct term 576 C_B^{A,a} C_B^{B,b}. Both frames must
  // share the source time slice (equal-time two-baryon source).
  bool cross = !srcFilesB.empty();
  std::vector<std::vector<LatticeColourMatrix>> q00B;
  std::vector<std::vector<PropRecord>>          recsB;
  std::vector<int> originB = origin;
  if( cross ){
    assert( (int)srcFilesB.size() == nSet && "--srcB must be given once per --src (same set order)" );
    q00B.resize(nSet);
    recsB.resize(nSet);
    for(int s=0; s<nSet; s++){
      readQ00Set(srcFilesB[s], UGrid, UGridF, q00B[s], recsB[s]);
      assert( recsB[s][0].smearWidth == recs[s][0].smearWidth && "frame A/B source sets differ in smearing" );
    }
    for(int mu=0; mu<Nd; mu++){
      originB[mu] = recsB[0][0].srcCoord[mu];
    }
    assert( originB[Tdir] == origin[Tdir] && "cross-frame pairs need the same source time slice" );
    for(int s=0; s<nSet; s++){
      for(int i=0; i<n_src; i++){
        Coordinate X = cornerCoordO(i, originB[Tdir], latt, originB);
        for(int mu=0; mu<Nd; mu++){
          assert( recsB[s][i].srcCoord[mu] == X[mu] && "frame-B records do not form one translated corner frame" );
        }
      }
    }
    std::cout << GridLogMessage << "CROSS-FRAME mode: frame B origin = (" << originB[0] << "," << originB[1] << ","
              << originB[2] << "," << originB[3] << "), 64 pairs (A corner, B corner)" << std::endl;
  }
  // cross results [kind][set][a*8+b][t], single baryon of frame A / B [kind][set][corner][t]
  std::vector<std::vector<std::vector<std::vector<ComplexD>>>> C0x;
  std::vector<std::vector<std::vector<std::vector<ComplexD>>>> CBA;
  std::vector<std::vector<std::vector<std::vector<ComplexD>>>> CBBx;

  // Gauge field only if a smeared sink is requested.
  std::vector<LatticeColourMatrix> U;
  if( nSinkKind > 1 ){
    LatticeGaugeField Umu(UGrid);
    if( !configFile.empty() ){
      std::cout << GridLogMessage << "loading gauge config " << configFile << std::endl;
      FieldMetaData header;
      NerscIO::readConfiguration(Umu, header, configFile);
    } else {
      std::cout << GridLogMessage << "no --config: cold gauge for sink smearing" << std::endl;
      SU<Nc>::ColdConfiguration(Umu);
    }
    U.assign(Nd, LatticeColourMatrix(UGrid));
    for(int mu=0; mu<Nd; mu++){
      U[mu] = PeekIndex<LorentzIndex>(Umu, mu);
    }
  }

  // ------------------------------------------------------------------
  // Operator tables.
  // ------------------------------------------------------------------
  std::vector<Pair> pairs;
  if( pairMode == "all" ){
    for(int a=0; a<n_src; a++){
      for(int b=a+1; b<n_src; b++){
        pairs.push_back(Pair{ {a, b} });
      }
    }
  } else {
    pairs = { {0,1}, {0,3}, {0,7} };
  }
  std::vector<Pair> snkFp = { {0,1}, {0,3}, {0,7} };
  int nPair  = pairs.size();
  int nSnkFp = snkFp.size();

  TwoBaryonBlocks blocks;

  // ---- Chunk 8 (2026-12-31): relative-separation sink setup. Source classes = distinct pair separation^2
  //      (same-frame: the source pairs; cross: all 64 (A corner, B corner) pairs, frame B at originB). ----
  std::unique_ptr<RelSepOrbits> rsOrb;
  std::unique_ptr<FFT>          rsFFT;
  std::vector<LatticeComplex>   rsW;
  std::vector<int>              rsClassR2;
  std::vector<int>              rsClassNpair;
  std::vector<int>              rsPairClass;   // same-frame: per pair index ip; cross: per a*8+b
  std::vector<std::vector<std::vector<std::vector<ComplexD>>>> rsAcc;   // [kind idx][set][class][nOrb*T]
  RealD rsSumCheck = 0.0;
  RealD rsTime = 0.0;
  if( doRelSep ){
    rsOrb.reset(new RelSepOrbits(latt));
    rsFFT.reset(new FFT(UGrid));
    rsW.assign(7, LatticeComplex(UGrid));
    int nrs = cross ? n_src * n_src : nPair;
    std::vector<int> r2pair(nrs);
    for(int i=0; i<nrs; i++){
      int a = cross ? i / n_src : pairs[i][0];
      int b = cross ? i % n_src : pairs[i][1];
      r2pair[i] = pairSepR2(a, b, latt, origin, cross ? originB : origin);
    }
    rsClassR2 = r2pair;
    std::sort(rsClassR2.begin(), rsClassR2.end());
    rsClassR2.erase(std::unique(rsClassR2.begin(), rsClassR2.end()), rsClassR2.end());
    rsClassNpair.assign(rsClassR2.size(), 0);
    rsPairClass.assign(nrs, -1);
    for(int i=0; i<nrs; i++){
      int c = std::lower_bound(rsClassR2.begin(), rsClassR2.end(), r2pair[i]) - rsClassR2.begin();
      rsPairClass[i] = c;
      rsClassNpair[c]++;
    }
    rsAcc.assign(relSepKinds.size(), std::vector<std::vector<std::vector<ComplexD>>>(nSet,
                 std::vector<std::vector<ComplexD>>(rsClassR2.size(),
                 std::vector<ComplexD>((size_t)rsOrb->nOrb * T, ComplexD(0.0, 0.0)))));
    std::cout << GridLogMessage << "RELSEP sink: " << rsOrb->nOrb << " cubic orbits of r, kinds";
    for(size_t i=0; i<relSepKinds.size(); i++){
      std::cout << " " << relSepKinds[i];
    }
    std::cout << "; source classes (r^2:npair)";
    for(size_t c=0; c<rsClassR2.size(); c++){
      std::cout << " " << rsClassR2[c] << ":" << rsClassNpair[c];
    }
    std::cout << std::endl;
  }

  // Self-check sites: nCheck random (x1, x2) at a common random t, plus one x1 == x2.
  std::vector<Coordinate> checkX1;
  std::vector<Coordinate> checkX2;
  {
    std::mt19937 gen(20261215);
    for(int k=0; k<nCheck; k++){
      Coordinate X1(Nd, 0);
      Coordinate X2(Nd, 0);
      int t = gen() % T;
      for(int mu=0; mu<3; mu++){
        X1[mu] = gen() % latt[mu];
        X2[mu] = gen() % latt[mu];
      }
      X1[Tdir] = t;
      X2[Tdir] = t;
      checkX1.push_back(X1);
      checkX2.push_back(X2);
    }
    if( nCheck > 0 ){
      Coordinate Xsame = checkX1[0];
      checkX1.push_back(Xsame);
      checkX2.push_back(Xsame);
    }
  }
  std::vector<Coordinate> checkAll;
  for(size_t k=0; k<checkX1.size(); k++){
    checkAll.push_back(checkX1[k]);
  }
  for(size_t k=0; k<checkX2.size(); k++){
    checkAll.push_back(checkX2[k]);
  }
  RealD checkMaxRel = 0.0;

  // Results, indexed [kind][set][pair][t] etc.
  std::vector<std::vector<std::vector<std::vector<ComplexD>>>> C0(nSinkKind);
  std::vector<std::vector<std::vector<std::vector<std::vector<ComplexD>>>>> Cfp(nSinkKind);
  std::vector<std::vector<std::vector<std::vector<ComplexD>>>> CB(nSinkKind);

  std::vector<LatticeColourMatrix> qk(n_src, LatticeColourMatrix(UGrid)); // sink-kind work set
  LatticeComplex D(UGrid);

  for(int k=0; k<nSinkKind; k++){
    C0[k].assign(nSet, std::vector<std::vector<ComplexD>>(nPair));
    Cfp[k].assign(nSet, std::vector<std::vector<std::vector<ComplexD>>>(nSnkFp,
                  std::vector<std::vector<ComplexD>>(nPair, std::vector<ComplexD>(T))));
    CB[k].assign(nSet, std::vector<std::vector<ComplexD>>(n_src, std::vector<ComplexD>(T)));

    for(int s=0; s<nSet; s++){
      RealD t0 = usecond();
      int ik = -1;                       // Chunk 8: index of kind k in relSepKinds (-1 = no RS output)
      for(size_t i=0; i<relSepKinds.size(); i++){
        if( relSepKinds[i] == k ) ik = i;
      }

      // Sink kind k of set s: raw q00 (k = 0) or sink-smeared copy.
      for(int Y=0; Y<n_src; Y++){
        qk[Y] = q00[s][Y];
        if( k > 0 ){
          CovariantSmearing<PeriodicGimplD>::GaussianSmear(U, qk[Y], sinkWidth[k], sinkNiter[k], Tdir);
        }
      }

      // ---- CROSS-FRAME mode: 64 pairs (A corner a, B corner b), P = 0 sink, then skip the same-frame sections ----
      if( cross ){
        if( (int)C0x.size() < nSinkKind ){
          C0x.resize(nSinkKind);
          CBA.resize(nSinkKind);
          CBBx.resize(nSinkKind);
        }
        if( C0x[k].empty() ){
          C0x[k].assign(nSet, std::vector<std::vector<ComplexD>>(n_src * n_src));
          CBA[k].assign(nSet, std::vector<std::vector<ComplexD>>(n_src, std::vector<ComplexD>(T)));
          CBBx[k].assign(nSet, std::vector<std::vector<ComplexD>>(n_src, std::vector<ComplexD>(T)));
        }
        std::vector<LatticeColourMatrix> qkB(n_src, LatticeColourMatrix(UGrid));
        for(int Y=0; Y<n_src; Y++){
          qkB[Y] = q00B[s][Y];
          if( k > 0 ){
            CovariantSmearing<PeriodicGimplD>::GaussianSmear(U, qkB[Y], sinkWidth[k], sinkNiter[k], Tdir);
          }
        }
        for(int a=0; a<n_src; a++){
          for(int b=0; b<n_src; b++){
            std::vector<std::vector<ComplexD>> Dt;
            blocks.P0Sums(qk[a], qkB[b], D, T, Dt, nullptr, nullptr);
            C0x[k][s][a * n_src + b] = blocks.AssembleP0(Dt);
            if( doRelSep && ik >= 0 ){
              int i = a * n_src + b;
              RealD tr0 = usecond();
              relSepPair(blocks, *rsFFT, *rsOrb, qk[a], qkB[b], rsW, T, C0x[k][s][i],
                         rsAcc[ik][s][rsPairClass[i]], rsSumCheck);
              rsTime += usecond() - tr0;
              if( doBrute && s == 0 && a == 0 && b == 1 ){
                RealD relb = relSepBrute(qk[a], qkB[b], rsW[6], latt, C0x[k][s][i]);
                checkMaxRel = std::max(checkMaxRel, relb);
                std::cout << GridLogMessage << "BRUTE relsep cross kind " << k << " pair(A0,B1) max rel = " << relb << std::endl;
              }
            }
            if( b == 0 ){
              for(int t=0; t<T; t++){
                CBA[k][s][a][t] = 24.0 * Dt[0][t];
              }
            }
            if( a == 0 ){
              for(int t=0; t<T; t++){
                CBBx[k][s][b][t] = 24.0 * Dt[TwoBaryonBlocks::nsub-1][t];
              }
            }
          }
        }
        if( doBrute && s == 0 ){
          for(int b=0; b<n_src; b += 7){
            std::vector<ComplexD> ref = BruteP0(qk[0], qkB[b], latt);
            RealD refMax = 0.0;
            for(int t=0; t<T; t++){
              refMax = std::max(refMax, (RealD)abs(ref[t]));
            }
            RealD rel = 0.0;
            for(int t=0; t<T; t++){
              rel = std::max(rel, (RealD)(abs(C0x[k][s][b][t] - ref[t]) / refMax));
            }
            checkMaxRel = std::max(checkMaxRel, rel);
            std::cout << GridLogMessage << "BRUTE cross kind " << k << " pair(A0,B" << b << ") max rel/max = " << rel << std::endl;
          }
        }
        RealD t1x = usecond();
        std::cout << GridLogMessage << "CROSS sink kind " << k << " set " << s << ": 64 pairs done in "
                  << (t1x - t0) / 1.0e6 << " s" << std::endl;
        continue;
      }

      // ---- P = 0 sink via baryon blocks ----
      std::vector<bool> haveCB(n_src, false);
      for(int ip=0; ip<nPair; ip++){
        int a = pairs[ip][0];
        int b = pairs[ip][1];
        bool doCheck = ( k == 0 && s == 0 && ip == 0 && nCheck > 0 );
        std::vector<std::vector<ComplexD>> Dt;
        std::vector<std::vector<ComplexD>> peekD;
        if( doCheck ){
          blocks.P0Sums(qk[a], qk[b], D, T, Dt, &checkAll, &peekD);
        } else {
          blocks.P0Sums(qk[a], qk[b], D, T, Dt, nullptr, nullptr);
        }
        C0[k][s][ip] = blocks.AssembleP0(Dt);
        if( doRelSep && ik >= 0 ){
          RealD tr0 = usecond();
          relSepPair(blocks, *rsFFT, *rsOrb, qk[a], qk[b], rsW, T, C0[k][s][ip],
                     rsAcc[ik][s][rsPairClass[ip]], rsSumCheck);
          rsTime += usecond() - tr0;
          if( doBrute && s == 0 && ip == 0 ){
            RealD relb = relSepBrute(qk[a], qk[b], rsW[6], latt, C0[k][s][ip]);
            checkMaxRel = std::max(checkMaxRel, relb);
            std::cout << GridLogMessage << "BRUTE relsep kind " << k << " pair(" << a << "," << b
                      << ") max rel = " << relb << std::endl;
          }
        }

        // Single baryon p = 0: 24 * sum det q^a = 24 Dt_{0123}; 24 Dt_{4567} for corner b.
        if( !haveCB[a] ){
          for(int t=0; t<T; t++){
            CB[k][s][a][t] = 24.0 * Dt[0][t];
          }
          haveCB[a] = true;
        }
        if( !haveCB[b] ){
          for(int t=0; t<T; t++){
            CB[k][s][b][t] = 24.0 * Dt[TwoBaryonBlocks::nsub-1][t];
          }
          haveCB[b] = true;
        }

        // Per-site Laplace self-check: 24^4 sum_S eps_S D_S(x1) D_Sbar(x2) vs Leibniz det.
        if( doCheck ){
          int nck = checkX1.size();
          for(int kk=0; kk<nck; kk++){
            ComplexD lap(0.0, 0.0);
            for(int iS=0; iS<TwoBaryonBlocks::nsub; iS++){
              lap += blocks.sign[iS] * peekD[iS][kk] * peekD[blocks.comp[iS]][nck + kk];
            }
            lap = POW24_4 * lap;
            CMat OO = colourBlockAt(qk[a], checkX1[kk]);
            CMat OM = colourBlockAt(qk[b], checkX1[kk]);
            CMat MO = colourBlockAt(qk[a], checkX2[kk]);
            CMat MM = colourBlockAt(qk[b], checkX2[kk]);
            CMat Q(8, std::vector<ComplexD>(8));
            for(int i=0; i<Nc; i++){
              for(int j=0; j<Nc; j++){
                Q[i][j]       = OO[i][j];
                Q[i][j+Nc]    = OM[i][j];
                Q[i+Nc][j]    = MO[i][j];
                Q[i+Nc][j+Nc] = MM[i][j];
              }
            }
            ComplexD ref = POW24_4 * detLeibniz(Q);
            // RealD scale = abs(ref);
            // if( scale == 0.0 ) scale = 1.0;
            // natural scale (2026-12-16): sum_S |D_S(x1) D_Sbar(x2)|, so exact zeros are not compared to noise
            RealD scale = 0.0;
            for(int iS=0; iS<TwoBaryonBlocks::nsub; iS++){
              scale += abs(peekD[iS][kk]) * abs(peekD[blocks.comp[iS]][nck + kk]);
            }
            scale = POW24_4 * scale + 1e-300;
            RealD rel = abs(lap - ref) / scale;
            bool same = ( kk == nck - 1 );   // last check pair has x1 == x2
            checkMaxRel = std::max(checkMaxRel, rel);
            std::cout << GridLogMessage << "CHECK pair(" << a << "," << b << ") site " << kk
                      << (same ? " (x1==x2, expect 0)" : "")
                      << " blocks " << lap << " leibniz " << ref << " rel " << rel << std::endl;
          }
        }
      }
      for(int Y=0; Y<n_src; Y++){
        assert( haveCB[Y] || pairMode == "anchored" );
      }

      // ---- --brute (small lattices): P = 0 blocks vs brute-force double sum with host LU,
      //      for pairs (0,1) and (0,7); and pair (a,a) must vanish (two identical baryons). ----
      if( doBrute && s == 0 ){
        for(int ip=0; ip<nPair; ip++){
          int a = pairs[ip][0];
          int b = pairs[ip][1];
          bool want = ( a == 0 && ( b == 1 || b == 7 ) );
          if( !want ) continue;
          std::vector<ComplexD> ref = BruteP0(qk[a], qk[b], latt);
          RealD refMax = 0.0;
          for(int t=0; t<T; t++){
            refMax = std::max(refMax, (RealD)abs(ref[t]));
          }
          RealD rel = 0.0;
          for(int t=0; t<T; t++){
            RealD r = abs(C0[k][s][ip][t] - ref[t]) / refMax;
            rel = std::max(rel, r);
            std::cout << GridLogMessage << "BRUTE kind " << k << " pair(" << a << "," << b << ") t " << t
                      << " blocks " << C0[k][s][ip][t] << " brute " << ref[t]
                      << " rel/max " << r << std::endl;
          }
          checkMaxRel = std::max(checkMaxRel, rel);
          std::cout << GridLogMessage << "BRUTE kind " << k << " pair(" << a << "," << b
                    << ") max rel/max = " << rel << std::endl;

          std::vector<std::vector<ComplexD>> Dtaa;
          blocks.P0Sums(qk[a], qk[a], D, T, Dtaa, nullptr, nullptr);
          std::vector<ComplexD> Caa = blocks.AssembleP0(Dtaa);
          RealD aaMax = 0.0;
          for(int t=0; t<T; t++){
            aaMax = std::max(aaMax, (RealD)abs(Caa[t]));
          }
          RealD aaRel = aaMax / refMax;
          checkMaxRel = std::max(checkMaxRel, aaRel);
          std::cout << GridLogMessage << "BRUTE kind " << k << " pair(" << a << "," << a
                    << ") max|C| / max|C(" << a << "," << b << ")| = " << aaRel << " (expect 0)" << std::endl;
        }
      }

      // ---- fixed-point sinks: corner colour blocks once, then host Laplace det8 ----
      // blk[Y][c][t] = q^Y at sink corner c, time t.
      std::vector<std::vector<std::vector<CMat>>> blk(n_src,
          std::vector<std::vector<CMat>>(n_src, std::vector<CMat>(T)));
      for(int Y=0; Y<n_src; Y++){
        for(int c=0; c<n_src; c++){
          for(int t=0; t<T; t++){
            // blk[Y][c][t] = colourBlockAt(qk[Y], cornerCoord(c, t, latt));
            blk[Y][c][t] = colourBlockAt(qk[Y], cornerCoordO(c, t, latt, origin));   // frame-translated sink
          }
        }
      }
      for(int i=0; i<nSnkFp; i++){
        int cc = snkFp[i][0];
        int dd = snkFp[i][1];
        for(int ip=0; ip<nPair; ip++){
          int a = pairs[ip][0];
          int b = pairs[ip][1];
          for(int t=0; t<T; t++){
            ComplexD Q8[64];
            assembleQ8(blk[a][cc][t], blk[b][cc][t], blk[a][dd][t], blk[b][dd][t], Q8);
            Cfp[k][s][i][ip][t] = POW24_4 * blocks.HostDet8(Q8);
          }
          // Leibniz cross-check of the host Laplace det8 on one entry per sink pair.
          if( k == 0 && s == 0 && ip == 0 ){
            CMat Q(8, std::vector<ComplexD>(8));
            ComplexD Q8[64];
            int tc = (origin[Tdir] + 1) % T;    // t - t_origin = 1
            assembleQ8(blk[a][cc][tc], blk[b][cc][tc], blk[a][dd][tc], blk[b][dd][tc], Q8);
            for(int r=0; r<8; r++){
              for(int c=0; c<8; c++){
                Q[r][c] = Q8[8*r + c];
              }
            }
            ComplexD ref = POW24_4 * detLeibniz(Q);
            // RealD scale = abs(ref);
            // if( scale == 0.0 ) scale = 1.0;
            RealD scale = POW24_4 * blocks.HostDet8AbsSum(Q8) + 1e-300;   // natural scale (2026-12-16)
            RealD rel = abs(Cfp[k][s][i][ip][tc] - ref) / scale;
            checkMaxRel = std::max(checkMaxRel, rel);
            std::cout << GridLogMessage << "CHECK fixed-point snk(" << cc << "," << dd
                      << ") t-t0=1 laplace " << Cfp[k][s][i][ip][tc] << " leibniz " << ref
                      << " rel " << rel << std::endl;
          }
        }
      }

      RealD t1 = usecond();
      std::cout << GridLogMessage << "sink kind " << k << " set " << s << ": "
                << nPair << " pairs done in " << (t1 - t0) / 1.0e6 << " s" << std::endl;
    }
  }
  if( doRelSep ){
    checkMaxRel = std::max(checkMaxRel, rsSumCheck);
    std::cout << GridLogMessage << "RELSEP per-pair check |sum_orbits - C0| / max|C0| = " << rsSumCheck
              << "; relsep time " << rsTime / 1.0e6 << " s" << std::endl;
  }
  std::cout << GridLogMessage << "SELF-CHECK max rel = " << checkMaxRel
            << ( checkMaxRel < 1.0e-8 ? "  PASSED" : "  FAILED" ) << std::endl;

  // Print the anchored body-diagonal P = 0 and fixed-point series of the point sink (same-frame mode only).
  if( cross ){
    nPair = 0;
  }
  for(int ip=0; ip<nPair; ip++){
    if( pairs[ip][0] == 0 && pairs[ip][1] == 7 ){
      std::vector<ComplexD> p0r = rollT(C0[0][0][ip], origin[Tdir]);
      std::vector<ComplexD> fpr = rollT(Cfp[0][0][2][ip], origin[Tdir]);
      for(int t=0; t<T; t++){
        std::cout << GridLogMessage << "  set0 pair(0,7) t-t0 " << t
                  << " C2Bp0 " << p0r[t]
                  << " C2Bfp(0,7) " << fpr[t] << std::endl;
      }
    }
  }

  // ------------------------------------------------------------------
  // HDF5 output.
  //   C2Bp0_sk<k>_set<s>_pair<a><b>
  //   C2Bfp_sk<k>_snk<c><d>_set<s>_pair<a><b>
  //   CB_sk<k>_set<s>_corner<Y>
  // ------------------------------------------------------------------
  std::unique_ptr<Hdf5Writer> WR;
  if(UGrid->IsBoss()) WR = std::make_unique<Hdf5Writer>(outfile);
  if(WR){
    MomMeta meta;
    meta.config = recs[0][0].config;
    meta.mass   = recs[0][0].mass;
    meta.M5     = recs[0][0].M5;
    meta.b      = recs[0][0].b;
    meta.c      = recs[0][0].c;
    meta.Ls     = recs[0][0].Ls;
    meta.T      = T;
    meta.nSet   = nSet;
    for(int s=0; s<nSet; s++){
      meta.srcSetWidth.push_back(recs[s][0].smearWidth);
      meta.srcSetNiter.push_back(recs[s][0].smearNiter);
    }
    meta.nPair = nPair;
    for(int ip=0; ip<nPair; ip++){
      meta.pairFlat.push_back(pairs[ip][0]);
      meta.pairFlat.push_back(pairs[ip][1]);
    }
    meta.nSnkFp = nSnkFp;
    for(int i=0; i<nSnkFp; i++){
      meta.snkFpFlat.push_back(snkFp[i][0]);
      meta.snkFpFlat.push_back(snkFp[i][1]);
    }
    meta.nSinkKind = nSinkKind;
    meta.sinkWidth = sinkWidth;
    meta.sinkNiter = sinkNiter;
    for(int iS=0; iS<TwoBaryonBlocks::nsub; iS++){
      for(int m=0; m<4; m++){
        meta.subsetFlat.push_back(blocks.subset[iS][m]);
      }
      meta.subsetSign.push_back(blocks.sign[iS]);
    }
    meta.origin = origin;
    meta.originB = originB;
    meta.checkMaxRel = checkMaxRel;
    write(*WR, std::string("meta"), meta);

    if( cross ){
      // C2Bx_sk<k>_set<s>_A<a>_B<b>: P = 0 sink, source baryons at corner a of frame A and corner b of frame B;
      // CBA_/CBB_sk<k>_set<s>_corner<Y>: single baryon p = 0 of frame A / B (direct term = 576 CBA^a CBB^b / 24^2 x 24^2).
      for(int k=0; k<nSinkKind; k++){
        for(int s=0; s<nSet; s++){
          for(int a=0; a<n_src; a++){
            for(int b=0; b<n_src; b++){
              std::ostringstream nm;
              nm << "C2Bx_sk" << k << "_set" << s << "_A" << a << "_B" << b;
              writeCorr(*WR, nm.str(), rollT(C0x[k][s][a * n_src + b], origin[Tdir]));
            }
          }
          for(int Y=0; Y<n_src; Y++){
            std::ostringstream na;
            na << "CBA_sk" << k << "_set" << s << "_corner" << Y;
            writeCorr(*WR, na.str(), rollT(CBA[k][s][Y], origin[Tdir]));
            std::ostringstream nbb;
            nbb << "CBB_sk" << k << "_set" << s << "_corner" << Y;
            writeCorr(*WR, nbb.str(), rollT(CBBx[k][s][Y], origin[Tdir]));
          }
        }
      }
    }
    if( doRelSep ){
      // Chunk 8: RS_sk<k>_set<s>_cls<c> = sum over the source pairs of class c of the orbit sums
      // C_orb(t) = sum_{r in orbit} C_r(t), orbit-major (nOrb x T), each orbit series in t - t_origin.
      RelSepMeta rm;
      rm.nOrb = rsOrb->nOrb;
      for(int o=0; o<rsOrb->nOrb; o++){
        for(int m=0; m<3; m++){
          rm.orbitFlat.push_back(rsOrb->orbit[o][m]);
        }
      }
      rm.orbitMult = rsOrb->mult;
      rm.kinds = relSepKinds;
      rm.nClass = rsClassR2.size();
      rm.classR2 = rsClassR2;
      rm.classNpair = rsClassNpair;
      rm.sumCheckMaxRel = rsSumCheck;
      write(*WR, std::string("rsmeta"), rm);
      for(size_t ik=0; ik<relSepKinds.size(); ik++){
        for(int s=0; s<nSet; s++){
          for(size_t c=0; c<rsClassR2.size(); c++){
            std::vector<ComplexD> flat((size_t)rsOrb->nOrb * T);
            for(int o=0; o<rsOrb->nOrb; o++){
              std::vector<ComplexD> ser(rsAcc[ik][s][c].begin() + (size_t)o * T,
                                        rsAcc[ik][s][c].begin() + (size_t)(o + 1) * T);
              std::vector<ComplexD> rol = rollT(ser, origin[Tdir]);
              for(int t=0; t<T; t++){
                flat[(size_t)o * T + t] = rol[t];
              }
            }
            std::ostringstream nm;
            nm << "RS_sk" << relSepKinds[ik] << "_set" << s << "_cls" << c;
            writeCorr(*WR, nm.str(), flat);
          }
        }
      }
    }
    for(int k=0; k<nSinkKind && !cross; k++){
      for(int s=0; s<nSet; s++){
        for(int ip=0; ip<nPair; ip++){
          std::ostringstream nm;
          nm << "C2Bp0_sk" << k << "_set" << s << "_pair" << pairs[ip][0] << pairs[ip][1];
          writeCorr(*WR, nm.str(), rollT(C0[k][s][ip], origin[Tdir]));
        }
        for(int i=0; i<nSnkFp; i++){
          for(int ip=0; ip<nPair; ip++){
            std::ostringstream nm;
            nm << "C2Bfp_sk" << k << "_snk" << snkFp[i][0] << snkFp[i][1]
               << "_set" << s << "_pair" << pairs[ip][0] << pairs[ip][1];
            writeCorr(*WR, nm.str(), rollT(Cfp[k][s][i][ip], origin[Tdir]));
          }
        }
        for(int Y=0; Y<n_src; Y++){
          if( pairMode == "anchored" && Y != 0 && Y != 1 && Y != 3 && Y != 7 ) continue;
          std::ostringstream nm;
          nm << "CB_sk" << k << "_set" << s << "_corner" << Y;
          writeCorr(*WR, nm.str(), rollT(CB[k][s][Y], origin[Tdir]));
        }
      }
    }
  }
  std::cout << GridLogMessage << "wrote " << outfile << std::endl;

  Grid_finalize();
}
