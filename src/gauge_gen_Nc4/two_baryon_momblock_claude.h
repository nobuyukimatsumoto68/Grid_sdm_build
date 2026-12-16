/*
 * two_baryon_momblock_claude.h
 *
 * Baryon blocks for momentum-projected two-baryon sinks (SU(Nc=4) SDM, "0000" baryon,
 * q00 = Pauli-Dirac spin-(0,0) point-to-all propagator, row = sink colour, col = source colour).
 *
 * The 8x8 two-baryon matrix Q(x1,x2) of a source corner pair (a,b) has rows 0-3 = sink
 * colour at x1, rows 4-7 = sink colour at x2, columns 0-3 = source colour of corner a,
 * columns 4-7 = source colour of corner b. The generalised Laplace expansion along rows 0-3
 *
 *   det Q(x1,x2) = sum_{S subset {0..7}, |S|=4} eps_S D_S(x1) D_{Sbar}(x2),
 *   eps_S = (-1)^{sum_{i in S} i + 6},
 *   D_S(x) = det( [ q^a(x) | q^b(x) ]_{rows 0-3, cols S} )   (70 baryon blocks)
 *
 * factorises the double sink sum, so a momentum-projected sink costs 70 single-site fields
 * per pair instead of a V^2 sum. P = 0 sink (both baryons at rest):
 *
 *   C0(t) = 24^4 sum_S eps_S Dt_S(t) Dt_{Sbar}(t),   Dt_S(t) = sum_{\vec x} D_S(\vec x, t).
 *
 * The x1 = x2 term vanishes automatically (equal rows). S = {0,1,2,3} is det q^a, i.e. the
 * single-baryon density / 24.
 *
 * References:
 *   W. Detmold, K. Orginos, PRD 87 (2013) 114512, arXiv:1207.1452 (multi-baryon blocks);
 *   T. Doi, M. G. Endres, CPC 184 (2013) 117, arXiv:1205.0585 (unified contraction);
 *   Grid: P. Boyle et al., arXiv:1512.03487.
 * Plan: two_baryon_irrep_ops_impl_plan_claude.md (this directory).
 *
 * GOTCHA (Grid accelerator_for): the macro declares locals nt / lambda / iter1 / iter2 /
 * lane; never use those names inside a kernel. Kernels live in PUBLIC member functions
 * (CUDA forbids extended lambdas in private members).
 */
#pragma once

#include <Grid/Grid.h>
#include <vector>
#include <array>

NAMESPACE_BEGIN(Grid);

// --------------------------------------------------------------------------
// 4x4 determinant of a row-major M[16] (Laplace along rows 0-1, no division).
// Same formula as Det4 in baryon_pd_common_claude.h; renamed so both headers can coexist.
// Element type: ComplexD on the host / GPU lane, vComplexD on a CPU build.
// --------------------------------------------------------------------------
template<class E>
accelerator_inline E Det4Block(const E *M)
{
  E m01 = M[0]*M[5]  - M[1]*M[4];
  E m02 = M[0]*M[6]  - M[2]*M[4];
  E m03 = M[0]*M[7]  - M[3]*M[4];
  E m12 = M[1]*M[6]  - M[2]*M[5];
  E m13 = M[1]*M[7]  - M[3]*M[5];
  E m23 = M[2]*M[7]  - M[3]*M[6];
  E n01 = M[8]*M[13] - M[9]*M[12];
  E n02 = M[8]*M[14] - M[10]*M[12];
  E n03 = M[8]*M[15] - M[11]*M[12];
  E n12 = M[9]*M[14] - M[10]*M[13];
  E n13 = M[9]*M[15] - M[11]*M[13];
  E n23 = M[10]*M[15] - M[11]*M[14];
  return m01*n23 - m02*n13 + m03*n12 + m12*n03 - m13*n02 + m23*n01;
}

class TwoBaryonBlocks {
public:
  static constexpr int nsub = 70;           // C(8,4)
  std::vector<std::array<int,4>> subset;    // lexicographic 4-subsets of {0..7}
  std::vector<int>               comp;      // index of the complement subset
  std::vector<RealD>             sign;      // eps_S

  TwoBaryonBlocks()
  {
    std::vector<int> indexOfMask(256, -1);
    for(int i=0; i<8; i++){
      for(int j=i+1; j<8; j++){
        for(int k=j+1; k<8; k++){
          for(int l=k+1; l<8; l++){
            std::array<int,4> S = { i, j, k, l };
            int mask = (1<<i) | (1<<j) | (1<<k) | (1<<l);
            indexOfMask[mask] = subset.size();
            subset.push_back(S);
            int sum = i + j + k + l;
            sign.push_back( ((sum + 6) % 2 == 0) ? 1.0 : -1.0 );
          }
        }
      }
    }
    assert( (int)subset.size() == nsub );
    comp.resize(nsub);
    for(int s=0; s<nsub; s++){
      int mask = 0;
      for(int m=0; m<4; m++){
        mask |= (1 << subset[s][m]);
      }
      comp[s] = indexOfMask[255 ^ mask];
      assert( comp[s] >= 0 );
    }
    assert( subset[0][0] == 0 && subset[0][3] == 3 );          // {0,1,2,3}
    assert( subset[nsub-1][0] == 4 && subset[nsub-1][3] == 7 ); // {4,5,6,7}
  }

  // Baryon block field D_S(x) = det( [qa(x) | qb(x)]_{rows 0-3, cols S} ) for subset iS.
  // One fused kernel over sites. Columns c < Nc come from qa, c >= Nc from qb (col c-Nc).
  void Block(const LatticeColourMatrix &qa, const LatticeColourMatrix &qb, int iS,
             LatticeComplex &D)
  {
    assert( Nc == 4 );
    GridBase *grid = qa.Grid();
    const int c0 = subset[iS][0];
    const int c1 = subset[iS][1];
    const int c2 = subset[iS][2];
    const int c3 = subset[iS][3];
    autoView(vqa, qa, AcceleratorRead);
    autoView(vqb, qb, AcceleratorRead);
    autoView(vd,  D,  AcceleratorWrite);
    accelerator_for(ss, grid->oSites(), grid->Nsimd(), {
      typedef decltype(coalescedRead(vd[0])) cVec;
      typedef decltype(coalescedRead(vqa[0]()()(0,0))) Elem;
      int cols[4];
      cols[0] = c0;
      cols[1] = c1;
      cols[2] = c2;
      cols[3] = c3;
      Elem M[16];
      for(int i=0; i<4; i++){
        for(int j=0; j<4; j++){
          int cj = cols[j];
          if( cj < 4 ){
            M[4*i+j] = coalescedRead(vqa[ss]()()(i,cj));
          } else {
            M[4*i+j] = coalescedRead(vqb[ss]()()(i,cj-4));
          }
        }
      }
      Elem dv = Det4Block(M);
      cVec res;
      res()()() = dv;
      coalescedWrite(vd[ss], res);
    });
  }

  // P = 0 block sums Dt[iS][t] = sum_{\vec x} D_S(\vec x, t) for all 70 subsets of the pair.
  // D is a work field (overwritten). Optional: peek D_S at the global sites peekX
  // (peekD[iS][k]) for the per-site Laplace self-check.
  void P0Sums(const LatticeColourMatrix &qa, const LatticeColourMatrix &qb,
              LatticeComplex &D, int T,
              std::vector<std::vector<ComplexD>> &Dt,
              const std::vector<Coordinate> *peekX,
              std::vector<std::vector<ComplexD>> *peekD)
  {
    Dt.assign(nsub, std::vector<ComplexD>(T, ComplexD(0.0, 0.0)));
    if( peekX ){
      peekD->assign(nsub, std::vector<ComplexD>(peekX->size(), ComplexD(0.0, 0.0)));
    }
    for(int iS=0; iS<nsub; iS++){
      Block(qa, qb, iS, D);
      std::vector<TComplex> sl;
      sliceSum(D, sl, Tdir);
      for(int t=0; t<T; t++){
        Dt[iS][t] = TensorRemove(sl[t]);
      }
      if( peekX ){
        for(size_t k=0; k<peekX->size(); k++){
          TComplex v;
          peekSite(v, D, (*peekX)[k]);
          (*peekD)[iS][k] = TensorRemove(v);
        }
      }
    }
  }

  // C0(t) = 24^4 sum_S eps_S Dt_S(t) Dt_{Sbar}(t)   (P = 0 two-baryon sink).
  std::vector<ComplexD> AssembleP0(const std::vector<std::vector<ComplexD>> &Dt) const
  {
    const RealD pow24_4 = 24.0*24.0*24.0*24.0;
    int T = Dt[0].size();
    std::vector<ComplexD> C(T, ComplexD(0.0, 0.0));
    for(int t=0; t<T; t++){
      ComplexD acc(0.0, 0.0);
      for(int iS=0; iS<nsub; iS++){
        acc += sign[iS] * Dt[iS][t] * Dt[comp[iS]][t];
      }
      C[t] = pow24_4 * acc;
    }
    return C;
  }

  // Host 8x8 determinant of a row-major Q8[64] via the same Laplace expansion
  // (fixed-point sinks; 140 Det4 instead of 8! Leibniz terms).
  ComplexD HostDet8(const ComplexD *Q8) const
  {
    ComplexD det(0.0, 0.0);
    for(int iS=0; iS<nsub; iS++){
      ComplexD M1[16];
      ComplexD M2[16];
      int jS = comp[iS];
      for(int i=0; i<4; i++){
        for(int j=0; j<4; j++){
          M1[4*i+j] = Q8[8*i     + subset[iS][j]];
          M2[4*i+j] = Q8[8*(i+4) + subset[jS][j]];
        }
      }
      det += sign[iS] * Det4Block(M1) * Det4Block(M2);
    }
    return det;
  }

  // Natural size of det Q8 for self-checks: sum_S |D_S| |D_Sbar| (the Laplace terms before their
  // cancellation). A det that is exactly 0 (e.g. free field, x1 == x2) is then compared against a
  // non-zero scale instead of against rounding noise (2026-12-16).
  RealD HostDet8AbsSum(const ComplexD *Q8) const
  {
    RealD acc = 0.0;
    for(int iS=0; iS<nsub; iS++){
      ComplexD M1[16];
      ComplexD M2[16];
      int jS = comp[iS];
      for(int i=0; i<4; i++){
        for(int j=0; j<4; j++){
          M1[4*i+j] = Q8[8*i     + subset[iS][j]];
          M2[4*i+j] = Q8[8*(i+4) + subset[jS][j]];
        }
      }
      acc += abs(Det4Block(M1)) * abs(Det4Block(M2));
    }
    return acc;
  }
};

NAMESPACE_END(Grid);
