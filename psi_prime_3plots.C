// psi_prime_3plots_ecal.C
// ============================================================================
// PART 2 -- EVENT LOOP AND OVERLAY PLOTS FOR psi'_cal   (uses psi_prime.h)
// ----------------------------------------------------------------------------
// Reads flat-tree samples of 7 generator configurations, applies the CC1p0pi signal
// definition, evaluates psi' at Ecal = Emu + Tp + BE, and draws 3 overlays with
// identical axes. Underflow/overflow are folded into the first/last bin.
// Run (from the folder containing this file and psi_prime.h):
//   root -l -b -q 'psi_prime_3plots_ecal.C+' 2>&1 | tee psi_ecal.log
// ============================================================================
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

// ---------------------------------------------------------------------------
// 2a. SIGNAL DEFINITION: CC1p0pi (arXiv:2106.15809); keep identical to analyzer.cxx
// ---------------------------------------------------------------------------
const double MU_MIN = 0.10, MU_MAX = 1.20;   // muon momentum [GeV/c]
const double P_MIN  = 0.30, P_MAX  = 1.00;   // the one proton [GeV/c]
const double PIC_MAX = 0.070;                // charged pions allowed only below this [GeV/c]

// ---------------------------------------------------------------------------
// 2b. RECONSTRUCTION AND BINNING  (EDIT HERE)
// ---------------------------------------------------------------------------
const double BE    = 0.040;                  // binding energy in Ecal = Emu + Tp + BE [GeV]
const double XLO = -1.5, XHI = 2.5;          // x-axis range; values outside go into the end bins
const int    NBINS = 160;                    // bin width = (XHI-XLO)/NBINS = 0.025
const bool   scaleAxisToEndBins = true;      // true: y-axis tall enough for the end bins; false: end bins may be clipped

// ---------------------------------------------------------------------------
// 2c. EVENT LOOP
// ---------------------------------------------------------------------------
struct Sample { std::string file; std::string label; int color; };

TTree* FindTree(TFile* f) {
  TTree* t = (TTree*)f->Get("FlatTree_VARS");
  if (t) return t;
  TIter it(f->GetListOfKeys());
  while (TKey* k = (TKey*)it()) if (!strcmp(k->GetClassName(), "TTree")) return (TTree*)k->ReadObj();
  return 0;
}

TH1D* FillPsi(const Sample& s, int idx, const psiprime::Target& T, bool requireQE, Long64_t maxEvents, Long64_t expected) {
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

    // --- final-state particle census ---
    int nMuons = 0, nProt = 0, nPiCh = 0, nPi0 = 0;
    double mpx = 0, mpy = 0, mpz = 0, pProt = 0;
    for (int k = 0; k < n; k++) {
      int pdg = (int)fPdg.EvalInstance(k);
      double px = fPx.EvalInstance(k), py = fPy.EvalInstance(k), pz = fPz.EvalInstance(k);
      double p = sqrt(px*px + py*py + pz*pz);
      if (pdg == lep)                                 { nMuons++; mpx = px; mpy = py; mpz = pz; }
      else if (pdg == 2212 && p > P_MIN && p < P_MAX) { nProt++; pProt = p; }
      else if (abs(pdg) == 211 && p > PIC_MAX)        nPiCh++;
      else if (pdg == 111)                            nPi0++;
    }
    double pmu = sqrt(mpx*mpx + mpy*mpy + mpz*mpz);

    // --- signal definition ---
    bool sig = abs(lep) == 13 && nMuons == 1 && pmu > MU_MIN && pmu < MU_MAX
               && nProt == 1 && nPiCh == 0 && nPi0 == 0
               && (!requireQE || (int)fMode.EvalInstance(0) == 1);
    if (!sig) continue;
    nSig++;

    // --- psi' at the calorimetric energy ---
    double Emu  = sqrt(pmu*pmu + psiprime::Mmu*psiprime::Mmu);
    double Tp   = psiprime::ProtonKinetic(pProt);
    double eCal = psiprime::Ecal(Emu, Tp, BE);
    double psi  = psiprime::PsiPrime(eCal, Emu, sqrt(mpx*mpx + mpy*mpy), mpz, T.S, T.kF);
    if (!std::isfinite(psi)) { nUndef++; continue; }

    // --- fold underflow/overflow into the end bins ---
    double x = psi;
    if (x < XLO)       { x = XLO + 0.5*bw; nUnder++; }
    else if (x >= XHI) { x = XHI - 0.5*bw; nOver++;  }
    h->Fill(x, fW.EvalInstance(0));
    nFill++; sumEcal += eCal; sumPmu += pmu;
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

// ---------------------------------------------------------------------------
// 2d. PLOTTING
// ---------------------------------------------------------------------------
struct Style { int color; int width; int line; };

// which     : histogram indices, in LEGEND order
// sty       : style for each entry of 'which'
// drawOrder : positions into 'which', in the order they are drawn (last = on top)
// ymaxAxis  : y-axis maximum, identical for every plot
void DrawSet(const char* pdf, const std::vector<TH1D*>& H, const std::vector<Sample>& S,
             const std::vector<int>& which, const std::vector<Style>& sty,
             const std::vector<int>& drawOrder, double ymaxAxis) {
  TCanvas c(Form("c_%s", pdf), "c", 1000, 700);
  c.SetLeftMargin(0.11); c.SetBottomMargin(0.13); c.SetTopMargin(0.05); c.SetRightMargin(0.04);
  c.SetGrid(0, 1);

  // same legend box on every plot: opaque white so gridlines never run through the text
  TLegend leg(0.60, 0.68, 0.94, 0.93);
  leg.SetFillColor(kWhite); leg.SetFillStyle(1001); leg.SetBorderSize(1);
  leg.SetTextSize(0.038); leg.SetMargin(0.22);

  TPaveText note(0.13, 0.885, 0.45, 0.93, "NDC");
  note.SetFillColor(kWhite); note.SetBorderSize(0); note.SetTextSize(0.028); note.SetTextAlign(12);
  note.AddText("first/last bin include under-/overflow");

  for (size_t p = 0; p < which.size(); p++) {
    TH1D* h = H[which[p]];
    if (!h) { printf("  (%s skipped: histogram missing)\n", S[which[p]].label.c_str()); continue; }
    h->SetLineColor(sty[p].color); h->SetLineWidth(sty[p].width); h->SetLineStyle(sty[p].line);
    leg.AddEntry(h, S[which[p]].label.c_str(), "l");
  }

  bool first = true;
  for (int p : drawOrder) {
    TH1D* h = H[which[p]];
    if (!h) continue;
    if (first) {
      h->SetMinimum(0); h->SetMaximum(ymaxAxis);
      h->GetXaxis()->SetTitle("#psi'_{cal}");
      h->GetYaxis()->SetTitle("PDF");
      h->GetXaxis()->SetTitleSize(0.05); h->GetYaxis()->SetTitleSize(0.05);
      h->GetXaxis()->SetLabelSize(0.045); h->GetYaxis()->SetLabelSize(0.045);
      h->GetXaxis()->SetNdivisions(510); h->GetYaxis()->SetNdivisions(506);
      h->Draw("HIST"); first = false;
    } else h->Draw("HIST SAME");
  }
  note.Draw();
  leg.Draw();
  c.SaveAs(pdf);
  printf("wrote %s\n", pdf);
}

// ---------------------------------------------------------------------------
// 2e. MAIN: samples, fill, and the three overlays
// ---------------------------------------------------------------------------
void psi_prime_3plots_ecal() {
  const psiprime::Target T = psiprime::ARGON;   // use psiprime::CARBON to mimic the paper's target
  const bool requireQE = false;                 // true: also require Mode==1
  const Long64_t maxEvents = 0;                 // 0 = all events; e.g. 100000 for a quick test
  const Long64_t expected = 1000000;            // only used to flag samples with a different count

  // ===== EDIT: locations of the input flat-tree files =====
  const std::string D  = "/exp/uboone/data/users/bbogart/new_BuildEventGen/BuildEventGenerators/jobcards/samples/";
  const std::string DG = "/exp/uboone/data/users/bbogart/gibuu_p6/";

  // index: 0 SF, 1 LFG, 2 RFG, 3 NuWro, 4 NEUT, 5 GiBUU, 6 SF no FSI
  std::vector<Sample> S = {
    {D  + "14_1000180400_CC_v3_8_0_AR25_20m_01_002.flat.root",                  "GENIE AR25 SF",        kBlue + 1},
    {D  + "14_1000180400_CC_v3_8_0_AR25_20m_01_002_lfg_redo_patch.flat.root",   "GENIE AR25 LFG",       kAzure + 7},
    {D  + "14_1000180400_CC_v3_8_0_AR25_20m_01_002_rfg_redo_patch.flat.root",   "GENIE AR25 RFG",       kViolet + 1},
    {D  + "NuWro.flat_uboone.root",                                             "NuWro",                kRed + 1},
    {D  + "neut_6_2.flat_uboone.root",                                          "NEUT 6.2",             kOrange + 7},
    {DG + "GiBUU2025_numu_runfix_uboone_ens2000.root",                          "GiBUU 2025",           kGreen + 2},
    {D  + "14_1000180400_CC_v3_8_0_AR25_20m_01_002_nofsi.flat.root",            "GENIE AR25 SF no FSI", kBlack}
  };

  psiprime::CheckPsi(T);
  gStyle->SetOptStat(0);
  printf("Ecal = Emu + Tp + BE with BE = %.3f GeV; x range [%.1f, %.1f], %d bins (width %.3f)\n",
         BE, XLO, XHI, NBINS, (XHI - XLO) / NBINS);

  std::vector<TH1D*> H;
  for (size_t i = 0; i < S.size(); i++) H.push_back(FillPsi(S[i], (int)i, T, requireQE, maxEvents, expected));

  // one common y-axis maximum for all three plots
  double ymaxG = 0;
  int b0 = scaleAxisToEndBins ? 1 : 2, b1 = scaleAxisToEndBins ? NBINS : NBINS - 1;
  for (auto* h : H) if (h) for (int b = b0; b <= b1; b++) if (h->GetBinContent(b) > ymaxG) ymaxG = h->GetBinContent(b);
  const double yAxisMax = 1.6 * ymaxG;
  printf("common y-axis: 0 to %.3f   common x-axis: %.1f to %.1f\n", yAxisMax, XLO, XHI);

  // plot 1: GENIE SF, NuWro, NEUT, GiBUU (SF thin and drawn last, on top)
  DrawSet("psi_ecal_overlay_1_generators.pdf", H, S, {0, 3, 4, 5},
          {{S[0].color, 2, 1}, {S[3].color, 3, 1}, {S[4].color, 3, 1}, {S[5].color, 3, 1}},
          {1, 2, 3, 0}, yAxisMax);

  // plot 2: SF, LFG, RFG -- SF thin black on top, LFG red dashed, RFG blue thick underneath
  DrawSet("psi_ecal_overlay_2_genie_models.pdf", H, S, {0, 1, 2},
          {{kBlack, 2, 1}, {kRed + 1, 5, 2}, {kBlue + 1, 8, 1}},
          {2, 1, 0}, yAxisMax);

  // plot 3: SF, LFG, RFG, SF no FSI
  DrawSet("psi_ecal_overlay_3_genie_fsi.pdf", H, S, {0, 1, 2, 6},
          {{kBlack, 2, 1}, {kRed + 1, 5, 2}, {kBlue + 1, 8, 1}, {kGreen + 2, 4, 4}},
          {2, 1, 3, 0}, yAxisMax);
}
