// psi_prime.h
// ============================================================================
// DEFINITION OF THE SUPERSCALING VARIABLE psi'
// ----------------------------------------------------------------------------
// Implements Eqs. (8), (14)-(18) of arXiv:2609.15431 (Amziane et al.,
// "Probing Neutrino-Energy Reconstruction with New Superscaling-Based Observables")
// plus the calorimetric energy Ecal = Emu + Tp + BE used to evaluate psi'.
// All energies and momenta in GeV; the beam is along +z.
// ============================================================================
#ifndef PSI_PRIME_H
#define PSI_PRIME_H

#include <cmath>
#include <cstdio>
#include "TF1.h"

namespace psiprime {

// ---- masses [GeV] ----
const double Mn  = 0.939565;   // neutron
const double Mp  = 0.938272;   // proton
const double Mmu = 0.105658;   // muon

// ---- target-dependent inputs ----
// S  = S_LQE-bar : fixed offset of the muon-only quasielastic reconstruction, Eq. (6)
// kF : Fermi momentum
struct Target { double S; double kF; };
const Target CARBON = {0.026, 0.228};   // paper Sec. III / Fig. 7
const Target ARGON  = {0.018, 0.241};   // paper Sec. V

// Eq. (15): Delta M = (Mn^2 - Mp^2) / (4 Mn^2)   (~6.9e-4 for n -> p)
inline double DeltaM() { return (Mn*Mn - Mp*Mp) / (4*Mn*Mn); }

// Eq. (17): chi_F = 1 / sqrt( sqrt(1 + eta_F^2) - 1 ),  eta_F = kF / Mn
inline double ChiF(double kF) {
  double eta = kF / Mn;
  return 1.0 / std::sqrt(std::sqrt(1 + eta*eta) - 1);
}

// Eqs. (14)-(16), (18): psi'(E, muon kinematics)
//   E      : neutrino energy used in omega and |q|  (true Enu, or Ecal for the reconstructed psi')
//   Emu    : muon total energy
//   pT, pz : muon transverse / longitudinal momentum (z = beam)
//   S, kF  : target parameters (see Target)
// Returns NaN where the formula is undefined (tau' <= 0 or a negative radicand).
inline double PsiPrime(double E, double Emu, double pT, double pz, double S, double kF) {
  const double dM = DeltaM();
  double w   = E - Emu;                                        // Eq. (18)
  double q   = std::sqrt(pT*pT + (E - pz)*(E - pz));           // Eq. (18)
  double kap = q / (2*Mn);                                     // Eq. (16)
  double lam = (w - S) / (2*Mn);                               // Eq. (16)
  double tau = kap*kap - lam*lam;                              // Eq. (16)
  if (tau <= 0) return NAN;
  double rho = 1 - dM / tau;                                   // Eq. (16)
  double arg = (1 + lam*rho)*tau + kap*std::sqrt(tau*(1 + tau*rho*rho));
  if (arg <= 0) return NAN;
  return ChiF(kF) * (lam - tau + dM) / std::sqrt(arg);         // Eq. (14)
}

// Eq. (8): muon-only quasielastic (target-at-rest) neutrino energy.
// psi' vanishes at E = ELQE (Eq. 19).
inline double ELQE(double Emu, double pz, double S) {
  double Mt = Mn - S;
  return (Mmu*Mmu - 2*Emu*Mt + Mt*Mt - Mp*Mp) / (2*(Emu - Mt - pz));
}

// ---- calorimetric reconstruction: Ecal = Emu + Tp + BE ----
inline double ProtonKinetic(double pProton) { return std::sqrt(pProton*pProton + Mp*Mp) - Mp; }
inline double Ecal(double Emu, double Tp, double BE) { return Emu + Tp + BE; }

// psi' evaluated at Ecal (reconstructed psi').  BE : binding energy in Ecal.
inline double PsiPrimeCal(double Emu, double pT, double pz, double pProton, double BE, const Target& T) {
  return PsiPrime(Ecal(Emu, ProtonKinetic(pProton), BE), Emu, pT, pz, T.S, T.kF);
}

// ---- TF1 interface: x[0] = E, par = {Emu, pT, pz, S, kF} ----
inline double PsiTF1(double* x, double* p) { return PsiPrime(x[0], p[0], p[1], p[2], p[3], p[4]); }

// Quick self-test: psi' must vanish at ELQE and change sign across it.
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
