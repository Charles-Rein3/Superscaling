#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include "TFile.h"
#include "TTree.h"
#include "TKey.h"
#include "TTreeFormula.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TPaveText.h"
#include "TStyle.h"
#include "psi_prime.h"

using namespace psiprime;

// ------------- signal definition: CC1p0pi (arXiv:2106.15809); keep identical to analyzer.cxx -------------
const double MU_MIN = 0.10, MU_MAX = 1.20;   // muon momentum [GeV/c]
const double P_MIN  = 0.30, P_MAX  = 1.00;   // the one proton [GeV/c]
const double PIC_MAX = 0.070;                // charged pions allowed only below this [GeV/c]

// ------------- reconstruction and binning -------------
const double BE    = 0.040;                  // binding energy in Ecal = Emu + Tp + BE [GeV]
const int    NBINS = 120;                    // bin width = (XHI-XLO)/NBINS = 0.025
const double XLO = -1.5, XHI = 2.5;          // x-axis range; outside values go to the end bins
const bool   scaleAxisToEndBins = true;      // true: y-axis tall enough for the end bins; false: end bins may be clipped

struct Sample { std::string file; std::string label; int color; };

TTree* FindTree(TFile* f) {
  TTree* t = (TTree*)f->Get("FlatTree_VARS");
  if (t) return t;
  TIter it(f->GetListOfKeys());
  while (TKey* k = (TKey*)it()) if (!strcmp(k->GetClassName(), "TTree")) return (TTree*)k->ReadObj();
  return 0;
}

TH1D* FillPsi(const Sample& s, int idx, const Target& T, bool requireQE, Long64_t maxEvents, Long64_t expected) {
  TFile* f = TFile::Open(s.file.c_str());
  if (!f || f->IsZombie()) { printf("cannot open %s\n", s.file.c_str()); return 0; }
  TTree* t = FindTree(f);
  if (!t) { printf("no TTree in %s\n", s.file.c_str()); return 0; }

  const char* wexpr = (t->GetBranch("Weight") && t->GetBranch("fScaleFactor")) ? "fScaleFactor*Weight" : "1";
  const char* mexpr = t->GetBranch("Mode") ? "Mode" : "0";
  TTreeFormula fLep("fLep", "PDGLep", t), fN("fN", "nfsp", t),
               fPdg("fPdg", "pdg", t), fPx("fPx", "px", t), fPy("fPy", "py", t), fPz("fPz", "pz", t),
               fMode("fMode", mexpr, t), fW("fW", wexpr, t);
  TTreeFormula* all[] = {&fLep, &fN, &fPdg, &fPx, &fPy, &fPz, &fMode, &fW};
  for (auto* x : all) if (x->GetNdim() == 0) { printf("bad branch/expression: %s (file %s)\n", x->GetTitle(), s.file.c_str()); return 0; }

  Long64_t Ntot = t->GetEntries(), N = Ntot;
  if (maxEvents > 0 && maxEvents < N) N = maxEvents;

  TH1D* h = new TH1D(Form("h_psi_ecal_%d", idx), "", NBINS, XLO, XHI);
  h->SetDirectory(0);
  const double bw = (XHI - XLO) / NBINS;
  Long64_t nSig = 0, nFill = 0, nUndef = 0, nUnder = 0, nOver = 0;
  double sumEcal = 0, sumPmu = 0;

  for (Long64_t i = 0; i < N; i++) {
    t->GetEntry(i);
    fLep.GetNdata(); fN.GetNdata(); fMode.GetNdata(); fW.GetNdata();
    int n = fPdg.GetNdata(); fPx.GetNdata(); fPy.GetNdata(); fPz.GetNdata();
    int nfsp = (int)fN.EvalInstance(0);
    if (nfsp < n) n = nfsp;
    int lep = (int)fLep.EvalInstance(0);

    int nMuons = 0, nProt = 0, nPiCh = 0, nPi0 = 0;
    double mpx = 0, mpy = 0, mpz = 0, pProt = 0;
    for (int k = 0; k < n; k++) {
      int pdg = (int)fPdg.EvalInstance(k);
      double px = fPx.EvalInstance(k), py = fPy.EvalInstance(k), pz = fPz.EvalInstance(k);
      double p = sqrt(px*px + py*py + pz*pz);
      if (pdg == lep)                              { nMuons++; mpx = px; mpy = py; mpz = pz; }
      else if (pdg == 2212 && p > P_MIN && p < P_MAX) { nProt++; pProt = p; }
      else if (abs(pdg) == 211 && p > PIC_MAX)     nPiCh++;
      else if (pdg == 111)                         nPi0++;
    }
    double pmu = sqrt(mpx*mpx + mpy*mpy + mpz*mpz);
    bool sig = abs(lep) == 13 && nMuons == 1 && pmu > MU_MIN && pmu < MU_MAX
               && nProt == 1 && nPiCh == 0 && nPi0 == 0
               && (!requireQE || (int)fMode.EvalInstance(0) == 1);
    if (!sig) continue;
    nSig++;

    double Emu  = sqrt(pmu*pmu + Mmu*Mmu);
    double Tp   = sqrt(pProt*pProt + Mp*Mp) - Mp;        // proton kinetic energy
    double Ecal = Emu + Tp + BE;                         // calorimetric energy
    double psi  = PsiPrime(Ecal, Emu, sqrt(mpx*mpx + mpy*mpy), mpz, T.S, T.kF);
    if (!std::isfinite(psi)) { nUndef++; continue; }

    double x = psi;                                      // fold under/overflow into the end bins
    if (x < XLO)       { x = XLO + 0.5*bw; nUnder++; }
    else if (x >= XHI) { x = XHI - 0.5*bw; nOver++;  }
    h->Fill(x, fW.EvalInstance(0));
    nFill++; sumEcal += Ecal; sumPmu += pmu;
  }

  printf("%-16s entries=%lld", s.label.c_str(), Ntot);
  if (expected > 0 && Ntot != expected) printf(" (** expected %lld **)", expected);
  printf("  used=%lld  signal=%lld (%.2f%%)  plotted=%lld (under=%lld over=%lld)  undefined=%lld  <Ecal>=%.3f  <pmu>=%.3f GeV\n",
         N, nSig, 100.0 * nSig / N, nFill, nUnder, nOver, nUndef, nFill ? sumEcal/nFill : 0, nFill ? sumPmu/nFill : 0);
  if (nUndef > 0) printf("   ** %lld signal events have undefined psi' (tau' <= 0) and cannot be drawn **\n", nUndef);

  double I = h->Integral("width");
  if (I > 0) h->Scale(1.0 / I);          // unit-area PDF, end bins included
  f->Close();
  return h;
}
