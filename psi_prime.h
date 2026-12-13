// psi_prime.h : truth-level superscaling variable psi' and the muon-only LQE energy
// Implements Eqs. (8), (14)-(18) of arXiv:2609.15431 (Amziane et al.).
// All energies/momenta in GeV; beam along +z.
#ifndef PSI_PRIME_H
#define PSI_PRIME_H

#include <cmath>
#include <cstdio>
#include "TF1.h"

namespace psiprime {

const double Mn  = 0.939565;   // neutron mass
const double Mp  = 0.938272;   // proton mass
const double Mmu = 0.105658;   // muon mass

// Target parameters: S = S_LQE-bar (fixed reconstruction offset), kF = Fermi momentum
struct Target { double S; double kF; };
const Target CARBON = {0.026, 0.228};   // Sec. III / Fig. 7
const Target ARGON  = {0.018, 0.241};   // Sec. V

// Eq. (17): chi_F = 1/sqrt( sqrt(1+eta_F^2) - 1 ),  eta_F = kF/Mn
inline double ChiF(double kF) {
  double eta = kF / Mn;
  return 1.0 / std::sqrt(std::sqrt(1 + eta*eta) - 1);
}

// psi'(Enu, muon kinematics), Eqs. (14)-(16), (18).
// Enu : true neutrino energy;  Emu : muon total energy
// pT, pz : muon transverse / longitudinal momentum (z = beam direction)
// Returns NaN if the kinematics are outside the domain of the formula.
inline double PsiPrime(double Enu, double Emu, double pT, double pz, double S, double kF) {
  const double dM = (Mn*Mn - Mp*Mp) / (4*Mn*Mn);              // Eq. (15)
  double w   = Enu - Emu;                                      // Eq. (18)
  double q   = std::sqrt(pT*pT + (Enu - pz)*(Enu - pz));
  double kap = q / (2*Mn);                                     // Eq. (16)
  double lam = (w - S) / (2*Mn);
  double tau = kap*kap - lam*lam;
  if (tau <= 0) return NAN;
  double rho = 1 - dM / tau;
  double arg = (1 + lam*rho)*tau + kap*std::sqrt(tau*(1 + tau*rho*rho));
  if (arg <= 0) return NAN;
  return ChiF(kF) * (lam - tau + dM) / std::sqrt(arg);        // Eq. (14)
}

// Eq. (8): muon-only quasielastic (target-at-rest) neutrino energy.
// psi' vanishes at Enu = ELQE (numerator of Eq. 14, see Eq. 19).
inline double ELQE(double Emu, double pz, double S) {
  double Mt = Mn - S;
  return (Mmu*Mmu - 2*Emu*Mt + Mt*Mt - Mp*Mp) / (2*(Emu - Mt - pz));
}

// TF1 wrapper: x[0] = Enu, par = {Emu, pT, pz, S, kF}
inline double PsiTF1(double* x, double* p) {
  return PsiPrime(x[0], p[0], p[1], p[2], p[3], p[4]);
}

// Self-test: psi' must vanish at ELQE and change sign across it.
inline void CheckPsi(const Target& T) {
  double pmu = 0.5, cth = 0.8;
  double Emu = std::sqrt(pmu*pmu + Mmu*Mmu), pz = pmu*cth, pT = pmu*std::sqrt(1 - cth*cth);
  TF1 f("fPsi", PsiTF1, 0.2, 1.5, 5);
  f.SetParameters(Emu, pT, pz, T.S, T.kF);
  double el = ELQE(Emu, pz, T.S);
  std::printf("psi' check: E_LQE=%.4f GeV  psi'(E_LQE)=%.2e  psi'(-0.1)=%.3f  psi'(+0.1)=%.3f\n",
              el, f.Eval(el), f.Eval(el - 0.1), f.Eval(el + 0.1));
}

} // namespace psiprime
#endif
