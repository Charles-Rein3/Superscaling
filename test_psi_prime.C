// test_psi_prime.C
// ============================================================================
// PART 1b -- TESTS OF THE VARIABLE AGAINST ANALYTIC RESULTS OF arXiv:2609.15431
// Run (from the folder containing psi_prime.h):
//   root -l -b -q 'test_psi_prime.C+'
// Checks: Delta M, psi'(E_LQE)=0, sign change across E_LQE, and that the slope of
// psi'/chi_F at E_LQE equals the paper's first Taylor coefficient L1 (Eq. 29 and Eq. 32).
// ============================================================================
#include <cmath>
#include <cstdio>
#include "psi_prime.h"
using namespace psiprime;

// Eq. (29) / (D3)
double L1_eq29(double Emu, double pT, double pz, double S) {
  double Mt = Mn - S;
  double X  = Emu - pz - Mt;
  double D  = (pT*pT + (Mp + X)*(Mp + X)) * (pT*pT + (Mp - X)*(Mp - X));
  return std::sqrt(2.0) / Mn * X*X / std::sqrt(D);
}

// Eq. (32)
double L1_eq32(double Emu, double pz, double S) {
  double Mt = Mn - S;
  double Ep = ELQE(Emu, pz, S) - Emu + Mt;                      // TAR proton energy, Eq. (9)
  return (Mt - (Emu - pz)) / (std::sqrt(2.0) * Mn * std::sqrt(Ep*Ep - Mp*Mp));
}

void test_psi_prime() {
  int nbad = 0, ntest = 0;

  double dM = DeltaM();
  printf("Delta M = %.3e   (paper: ~6.9e-4)\n", dM);
  ntest++; if (std::fabs(dM - 6.9e-4) > 0.1e-4) { printf("  FAIL\n"); nbad++; }

  printf("chi_F(carbon) = %.4f   chi_F(argon) = %.4f\n", ChiF(CARBON.kF), ChiF(ARGON.kF));

  // Ecal helpers
  ntest++; if (std::fabs(Ecal(0.5, 0.1, 0.04) - 0.64) > 1e-12) { printf("FAIL Ecal\n"); nbad++; }
  ntest++; if (std::fabs(ProtonKinetic(0.0)) > 1e-12 || std::fabs(ProtonKinetic(0.3) - 0.046791) > 1e-5) { printf("FAIL ProtonKinetic\n"); nbad++; }
  {
    double Emu = 0.5, pT = 0.3, pz = 0.4, pP = 0.5, BE = 0.04;
    double a = PsiPrimeCal(Emu, pT, pz, pP, BE, ARGON);
    double b = PsiPrime(Ecal(Emu, ProtonKinetic(pP), BE), Emu, pT, pz, ARGON.S, ARGON.kF);
    ntest++; if (!(std::fabs(a - b) < 1e-12) && !(std::isnan(a) && std::isnan(b))) { printf("FAIL PsiPrimeCal\n"); nbad++; }
  }

  const double pmu_[] = {0.3, 0.5, 0.8, 0.4, 1.0};     // muon momentum [GeV/c]
  const double cth_[] = {0.9, 0.8, 0.5, 0.95, 0.7};    // cos(theta_mu)
  const char*  tn[]   = {"carbon", "argon"};
  const Target tg[]   = {CARBON, ARGON};

  for (int it = 0; it < 2; it++) {
    const Target& T = tg[it];
    for (int i = 0; i < 5; i++) {
      double Emu = std::sqrt(pmu_[i]*pmu_[i] + Mmu*Mmu);
      double pz  = pmu_[i]*cth_[i], pT = pmu_[i]*std::sqrt(1 - cth_[i]*cth_[i]);
      double el  = ELQE(Emu, pz, T.S);
      if (!std::isfinite(el) || el <= Emu) { printf("%-6s p=%.2f cos=%.2f : skipped (E_LQE=%.3f not physical)\n", tn[it], pmu_[i], cth_[i], el); continue; }

      double h  = 1e-4;
      double p0 = PsiPrime(el, Emu, pT, pz, T.S, T.kF);
      double pp = PsiPrime(el + h, Emu, pT, pz, T.S, T.kF);
      double pn = PsiPrime(el - h, Emu, pT, pz, T.S, T.kF);
      double slope = (pp - pn) / (2*h) / ChiF(T.kF);        // numerical d(psi'/chi_F)/dE at E_LQE
      double L29 = L1_eq29(Emu, pT, pz, T.S);
      double L32 = L1_eq32(Emu, pz, T.S);
      double rel   = std::fabs(slope - L29) / std::fabs(L29);
      double rel32 = std::fabs(L32 - L29) / std::fabs(L29);

      double up = PsiPrime(el + 0.02, Emu, pT, pz, T.S, T.kF);
      double dn = PsiPrime(el - 0.02, Emu, pT, pz, T.S, T.kF);
      bool signOK = (!std::isfinite(up) || up > 0) && (!std::isfinite(dn) || dn < 0);

      bool ok = std::isfinite(p0) && std::fabs(p0) < 1e-9 && rel < 1e-3 && rel32 < 1e-6 && signOK;
      ntest++; if (!ok) nbad++;
      printf("%-6s p=%.2f cos=%.2f  E_LQE=%.4f  psi'(E_LQE)=%+.1e  slope=%.5f  L1(29)=%.5f  L1(32)=%.5f  %s\n",
             tn[it], pmu_[i], cth_[i], el, p0, slope, L29, L32, ok ? "ok" : "FAIL");
    }
  }
  if (nbad == 0) printf("ALL %d TESTS PASSED\n", ntest);
  else           printf("%d of %d TESTS FAILED\n", nbad, ntest);
}
