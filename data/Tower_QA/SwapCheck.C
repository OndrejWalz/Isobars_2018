// SwapCheck.C -- run-dependent search for swapped BEMC towers, from the track-tower matching maps filled by StPicoTowerTest
//   root -l -b -q 'SwapCheck.C+("merged.root")'   (the hadd-ed maker output, same file as for TowerQA2.C)
//
// Input (StPicoTowerTest): MapSwap_RunID_NAll_TowerID / MapSwap_RunID_NMatch_TowerID (x bin r+1 = run index r, y bin t = tower t):
//   tower-track pairs (tower E > 3 GeV, closest track pT > 6 GeV) and the matched ones (track on top of the tower);
//   Swap_D{Eta,Phi}[Off]_TowerID: Delta eta / Delta phi (track - tower) of all [not matched] pairs.
//
// 1. A correctly mapped tower sees its track on top of it: matched fraction f = NMatch / NAll is high (~0.97),
//    a swapped tower sees it next to it: f ~ 0.
// 2. Every tower is followed run by run with a two-state fit (good / swapped), Viterbi algorithm:
//      per run, log-likelihood of the pairs:  NMatch log p + (NAll - NMatch) log(1 - p),
//      p = pGood (median f of the tower's |eta| ring) or pSwapped;
//      every change of state costs switchPenalty (log-likelihood units).
//    -> swapped periods with single-run edges, any number per tower (swapped, swapped back, swapped again).
//    Runs without pairs keep the state; the edge of a period is then uncertain: from a run in [fromLo, fromHi]
//    to a run in [toLo, toHi]. Periods with fewer than minPeriodPairs pairs are dropped. Flagged = tower with a period.
// 3. Flagged towers: peak of Delta eta / Delta phi of the NOT matched pairs = offset to where the signal really is;
//    partner = tower at (eta + Delta eta, phi + Delta phi). Two flagged towers pointing at each other = swap pair.
// Output: <outTag>_swaps.txt (per tower), <outTag>_periods.txt (per swapped period),
//         <outTag>.pdf (f of all towers, run map of the flagged towers, one page per flagged tower)

#include <vector>
#include <cstdio>
#include <cmath>
#include <fstream>
#include <iostream>
#include <algorithm>
#include "TFile.h"
#include "TH1.h"
#include "TH2.h"
#include "TGraph.h"
#include "TLine.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TVector2.h"
#include "TowerMap.h"
using namespace std;

void SwapCheck(const char* inFile = "Swapped_towers_QA.root",
               const char* runListFile = "/gpfs/mnt/gpfs01/star/pwg/walz/Isobars2018/data/Isobars_2018.txt",
               const char* outTag = "SwapCheck",
               int    minEntries = 20,          // tower needs this many tower-track pairs (all runs) to be tested
               double pSwapped = 0.05,          // matched fraction of a swapped tower
               double switchPenalty = 10.,      // cost of a change of state (log-likelihood units): higher = fewer, longer periods
               double minPeriodPairs = 8,       // a swapped period needs this many pairs
               int    runGroup = 10)            // plots only: f is drawn in groups of runGroup runs
{
   gStyle->SetOptStat(0);
   TFile* f = TFile::Open(inFile);
   if (!f || f->IsZombie()) { cout << "Cannot open " << inFile << endl; return; }
   TH2D* hAll   = (TH2D*) f->Get("MapSwap_RunID_NAll_TowerID");
   TH2D* hMatch = (TH2D*) f->Get("MapSwap_RunID_NMatch_TowerID");
   TH2F* hDEta  = (TH2F*) f->Get("Swap_DEta_TowerID");
   TH2F* hDPhi  = (TH2F*) f->Get("Swap_DPhi_TowerID");
   TH2F* hDEtaO = (TH2F*) f->Get("Swap_DEtaOff_TowerID");
   TH2F* hDPhiO = (TH2F*) f->Get("Swap_DPhiOff_TowerID");
   if (!hAll || !hMatch || !hDEta || !hDPhi || !hDEtaO || !hDPhiO) { cout << "Missing MapSwap_* / Swap_* histograms in " << inFile << endl; return; }

   vector<unsigned int> runId(1, 0);
   { ifstream in(runListFile); unsigned int rn; while (in >> rn) runId.push_back(rn); }
   const int NT = hAll->GetNbinsY(), nRuns = hAll->GetNbinsX() - 1;
   cout << "Input: " << nRuns << " runs, " << NT << " towers" << endl;

   // ---------- 1. matched fraction per tower, all runs ----------
   vector<double> nA(NT + 1, 0.), nM(NT + 1, 0.), fr(NT + 1, -1.);
   TH1D* hF  = new TH1D("hMatchFrac", "matched fraction of the towers, all runs;f = NMatch / NAll;towers", 50, 0., 1.);
   TH1D* hFt = new TH1D("hMatchFracTower", "matched fraction per tower, all runs;tower ID;f = NMatch / NAll", NT, 0.5, NT + 0.5);
   for (int t = 1; t <= NT; ++t) {
      for (int r = 1; r <= nRuns; ++r) { nA[t] += hAll->GetBinContent(r + 1, t);  nM[t] += hMatch->GetBinContent(r + 1, t); }
      if (nA[t] < minEntries) continue;
      fr[t] = nM[t] / nA[t];
      hF->Fill(fr[t]);
      hFt->SetBinContent(t, fr[t]);
   }

   // pGood = median f of the tower's |eta| ring (20 rings of 0.05; robust against the few swapped towers)
   vector<double> pGood(NT + 1, 0.97);
   {
      vector<vector<double> > rf(20);
      vector<int> ring(NT + 1, 0);
      for (int t = 1; t <= NT; ++t) {
         ring[t] = min(19, (int)(fabs(TowerMap::Eta(t)) / 0.05));
         if (fr[t] >= 0.) rf[ring[t]].push_back(fr[t]);
      }
      for (int i = 0; i < 20; ++i) sort(rf[i].begin(), rf[i].end());
      for (int t = 1; t <= NT; ++t) {
         const vector<double>& v = rf[ring[t]];
         if (!v.empty()) pGood[t] = min(0.995, max(2. * pSwapped, v[v.size() / 2]));
      }
   }

   // ---------- 2. run by run: two-state fit (good / swapped) of every tested tower ----------
   vector<int> flagged;
   vector<vector<int> > pFromLo, pFromHi, pToLo, pToHi;
   vector<vector<double> > pPairs, pFin;
   vector<double> a(nRuns + 1), m(nRuns + 1);
   vector<char> b0(nRuns + 1), b1(nRuns + 1), st(nRuns + 1);
   for (int t = 1; t <= NT; ++t) {
      if (fr[t] < 0.) continue;
      for (int r = 1; r <= nRuns; ++r) { a[r] = hAll->GetBinContent(r + 1, t);  m[r] = hMatch->GetBinContent(r + 1, t); }
      const double lm[2] = {log(pGood[t]), log(pSwapped)}, lu[2] = {log(1. - pGood[t]), log(1. - pSwapped)};
      double v0 = 0., v1 = -switchPenalty;                       // start good; starting swapped costs one change
      for (int r = 1; r <= nRuns; ++r) {
         const double e0 = m[r] * lm[0] + (a[r] - m[r]) * lu[0], e1 = m[r] * lm[1] + (a[r] - m[r]) * lu[1];
         const double s00 = v0, s10 = v1 - switchPenalty, s11 = v1, s01 = v0 - switchPenalty;
         b0[r] = (s10 > s00);  b1[r] = !(s01 > s11);              // previous state (0 / 1) of the best path into state 0 / 1
         v0 = max(s00, s10) + e0;
         v1 = max(s11, s01) + e1;
      }
      st[nRuns] = (v1 > v0);
      for (int r = nRuns; r > 1; --r) st[r - 1] = st[r] ? b1[r] : b0[r];

      vector<int> fl, fh, tl, th;  vector<double> pp, pf;
      for (int r = 1; r <= nRuns; ) {
         if (!st[r]) { ++r; continue; }
         int e = r;
         while (e < nRuns && st[e + 1]) ++e;
         double sa = 0., sm = 0.;
         for (int k = r; k <= e; ++k) { sa += a[k];  sm += m[k]; }
         if (sa >= minPeriodPairs) {
            int fH = r, tL = e;                                    // first / last swapped run that has pairs
            while (fH < e && a[fH] == 0.) ++fH;
            while (tL > r && a[tL] == 0.) --tL;
            int fL = fH, tH = tL;                                  // extend over runs without pairs next to the edge
            while (fL > 1 && a[fL - 1] == 0.) --fL;
            while (tH < nRuns && a[tH + 1] == 0.) ++tH;
            fl.push_back(fL);  fh.push_back(fH);  tl.push_back(tL);  th.push_back(tH);  pp.push_back(sa);  pf.push_back(sm / sa);
         }
         r = e + 1;
      }
      if (fl.empty()) continue;
      flagged.push_back(t);
      pFromLo.push_back(fl);  pFromHi.push_back(fh);  pToLo.push_back(tl);  pToHi.push_back(th);  pPairs.push_back(pp);  pFin.push_back(pf);
   }
   const int nF = (int)flagged.size();
   cout << "Towers tested (>= " << minEntries << " pairs): " << hF->GetEntries() << " of " << NT << ",  mean f " << hF->GetMean()
        << ",  towers with a swapped period: " << nF << endl;

   // ---------- 3. offset and partner of the flagged towers ----------
   vector<double> offE(nF), offP(nF);
   vector<int> partner(nF, 0);
   for (int i = 0; i < nF; ++i) {
      const int t = flagged[i];
      TH1D* pe = hDEtaO->ProjectionY("pe_tmp", t, t);
      TH1D* pp = hDPhiO->ProjectionY("pp_tmp", t, t);
      offE[i] = pe->GetBinCenter(pe->GetMaximumBin());
      offP[i] = pp->GetBinCenter(pp->GetMaximumBin());
      delete pe;  delete pp;
      const double e0 = TowerMap::Eta(t) + offE[i], p0 = TowerMap::Phi(t) + offP[i];
      double best = 1e9;
      for (int u = 1; u <= NT; ++u) {                              // tower closest to where the signal is
         const double de = TowerMap::Eta(u) - e0, dp = TVector2::Phi_mpi_pi(TowerMap::Phi(u) - p0);
         if (de * de + dp * dp < best) { best = de * de + dp * dp;  partner[i] = u; }
      }
   }

   // ---------- output ----------
   FILE* fo = fopen(Form("%s_swaps.txt", outTag), "w");
   FILE* fp = fopen(Form("%s_periods.txt", outTag), "w");
   fprintf(fo, "# towers with a swapped period (pSwapped %.2f, switchPenalty %.1f, minPeriodPairs %.0f; mean f of all towers %.3f)\n",
           pSwapped, switchPenalty, minPeriodPairs, hF->GetMean());
   fprintf(fo, "# towerID f nPairs dEta dPhi partner pair nPeriods  periods [from - to] (run index; (>=x) / (<=x): edge uncertain up to x)\n");
   fprintf(fp, "# one line per swapped period: swapped from a run in [fromLo, fromHi] until a run in [toLo, toHi]\n");
   fprintf(fp, "# (Lo and Hi differ only where the runs next to the edge have no tower-track pairs)\n");
   fprintf(fp, "# towerID partner pair fromRunLo fromRunHi toRunLo toRunHi   fromIdxLo fromIdxHi toIdxLo toIdxHi  fInside nPairsInside\n");
   cout << "towerID      f  nPairs   dEta   dPhi  partner  pair  swapped periods (run index)" << endl;
   for (int i = 0; i < nF; ++i) {
      const int t = flagged[i];
      int j = -1;
      for (int k = 0; k < nF; ++k) if (flagged[k] == partner[i]) j = k;
      const bool mutual = (j >= 0 && partner[j] == t);
      const char* pairTxt = mutual ? "SWAP" : (j >= 0 ? "partner-not-mutual" : "no-flagged-partner");
      TString per;
      for (size_t p = 0; p < pFromLo[i].size(); ++p) {
         const int ix[4] = {pFromLo[i][p], pFromHi[i][p], pToLo[i][p], pToHi[i][p]};
         unsigned int rn[4];
         for (int k = 0; k < 4; ++k) rn[k] = (ix[k] < (int)runId.size()) ? runId[ix[k]] : 0u;
         per += Form(" [%d%s - %d%s]", ix[1], ix[0] != ix[1] ? Form("(>=%d)", ix[0]) : "", ix[2], ix[3] != ix[2] ? Form("(<=%d)", ix[3]) : "");
         fprintf(fp, "%d %d %s %u %u %u %u   %d %d %d %d  %.3f %.0f\n", t, partner[i], pairTxt, rn[0], rn[1], rn[2], rn[3],
                 ix[0], ix[1], ix[2], ix[3], pFin[i][p], pPairs[i][p]);
      }
      fprintf(fo, "%d %.3f %.0f %.3f %.3f %d %s %d %s\n", t, fr[t], nA[t], offE[i], offP[i], partner[i], pairTxt, (int)pFromLo[i].size(), per.Data());
      cout << Form("%7d  %5.3f  %6.0f  %5.2f  %5.2f  %7d  %s %s", t, fr[t], nA[t], offE[i], offP[i], partner[i], pairTxt, per.Data()) << endl;
   }
   fclose(fo);  fclose(fp);
   cout << "Wrote " << outTag << "_swaps.txt, " << outTag << "_periods.txt" << endl;

   const TString pdf = Form("%s.pdf", outTag);
   TCanvas* c = new TCanvas("cSwap", "swap check", 1200, 800);
   c->Divide(1, 2);
   c->cd(1);  gPad->SetLogy(1);  gPad->SetGrid(1, 1);  hF->Draw("hist");
   c->cd(2);  gPad->SetGrid(1, 1);  hFt->SetMarkerStyle(20);  hFt->SetMarkerSize(0.4);  hFt->Draw("P");
   c->Print(pdf + (nF ? "(" : ""));
   if (nF) {                                                       // run map: 1 = swapped, 0.5 = good, white = run without pairs
      TH2D* hMap = new TH2D("hSwapMap", "swapped (dark) / good (light) per run, white = no pairs;run index;tower",
                            nRuns, 0.5, nRuns + 0.5, nF, 0.5, nF + 0.5);
      for (int i = 0; i < nF; ++i) {
         hMap->GetYaxis()->SetBinLabel(i + 1, Form("%d", flagged[i]));
         for (int r = 1; r <= nRuns; ++r) if (hAll->GetBinContent(r + 1, flagged[i]) > 0.) hMap->SetBinContent(r, i + 1, 0.5);
         for (size_t p = 0; p < pFromLo[i].size(); ++p)
            for (int r = pFromLo[i][p]; r <= pToHi[i][p]; ++r) if (hAll->GetBinContent(r + 1, flagged[i]) > 0.) hMap->SetBinContent(r, i + 1, 1.);
      }
      TCanvas* cm = new TCanvas("cSwapMap", "run map", 1200, 300 + 20 * nF);
      cm->SetLeftMargin(0.08);
      hMap->SetMinimum(0.);  hMap->SetMaximum(1.);
      hMap->Draw("COL");
      cm->Print(pdf);
   }
   for (int i = 0; i < nF; ++i) {
      const int t = flagged[i];
      TCanvas* ct = new TCanvas(Form("cTower%d", t), "", 1500, 500);
      ct->Divide(3, 1);
      TH1D* pe = hDEta->ProjectionY(Form("dEta_%d", t), t, t);
      TH1D* pp = hDPhi->ProjectionY(Form("dPhi_%d", t), t, t);
      pe->SetTitle(Form("tower %d (partner %d): #Delta#eta, all runs;#Delta#eta (track - tower);pairs", t, partner[i]));
      pp->SetTitle(Form("tower %d (partner %d): #Delta#phi, all runs;#Delta#phi (track - tower);pairs", t, partner[i]));
      ct->cd(1);  gPad->SetGrid(1, 1);  pe->Draw("hist");
      ct->cd(2);  gPad->SetGrid(1, 1);  pp->Draw("hist");
      ct->cd(3);  gPad->SetGrid(1, 1);
      TH1F* fr3 = gPad->DrawFrame(0.5, 0., nRuns + 0.5, 1.05);
      fr3->SetTitle(Form("tower %d: f per %d runs, blue = swapped period;run index;f", t, runGroup));
      TGraph* g = new TGraph();
      for (int r0 = 1; r0 <= nRuns; r0 += runGroup) {
         double ga = 0., gm = 0.;
         for (int r = r0; r < r0 + runGroup && r <= nRuns; ++r) { ga += hAll->GetBinContent(r + 1, t);  gm += hMatch->GetBinContent(r + 1, t); }
         if (ga > 0.) g->SetPoint(g->GetN(), r0 + 0.5 * (runGroup - 1), gm / ga);
      }
      g->SetMarkerStyle(20);  g->SetMarkerSize(0.6);  g->Draw("P");
      for (size_t p = 0; p < pFromLo[i].size(); ++p) {
         const double xe[2] = {pFromHi[i][p] - 0.5, pToLo[i][p] + 0.5};
         for (int k = 0; k < 2; ++k) { TLine* lp = new TLine(xe[k], 0., xe[k], 1.05);  lp->SetLineColor(kBlue);  lp->SetLineWidth(2);  lp->Draw(); }
      }
      ct->Print(pdf + (i == nF - 1 ? ")" : ""));
      delete ct;
   }
   cout << "Wrote " << pdf << endl;
}