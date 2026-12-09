// CalibQA.C -- calibration stability of the BEMC towers: <E_T> = sum(E_T) / NHits of every tower vs run index
//   root -l -b -q 'CalibQA.C+("Isobars_full.root")'
//
// Input: the same file as TowerQA2.C (MapTower_RunID_NHits_TowerID, MapTower_RunID_Energy_TowerID, MapTower_RunID_NEvents;
//        run index r in x bin r+1, tower ID = y bin), the same run list and TowerMap.h next to this macro.
//        Optional: <outTag>_final_badruns.txt of TowerQA2 -> those runs are skipped.
//
// A tower-run is used if the run has events and the tower is neither dead nor hot (<nHits> = NHits / NEvents
// between deadCut and hotCut, edge towers scaled by 1/edgeFactor as in TowerQA2) and has at least minHits hits.
//
// Calibration check:
//   absolute : <E_T>(tower, run)
//   relative : ratio = <E_T>(tower, run) / median of <E_T> of all used towers of the same |eta| ring in the same run
//              -> 1 for a well calibrated tower; the ring median removes changes common to the whole detector / ring
//   per tower: mean of the ratio over the runs (offset) and its RMS over the runs (stability)
//              offset  : |mean ratio - 1| > devCut     -> tower energy scale is off
//              unstable: RMS of the ratio > spreadCut  -> tower energy scale changes with time
//
// Output:
//   <outTag>.pdf, pages:
//     1. <E_T> map: run index x tower ID
//     2. ratio map: run index x tower ID (ratio to the ring median)
//     3. per tower: mean ratio over the runs, error bar = RMS over the runs
//     4. distribution of the per-tower mean ratio (one entry per tower), with the devCut window
//     5. per run: median <E_T> of all towers, of the central ring and of the edge ring -> global / ring drifts
//     6. the towers in showTowers and the worst flagged towers: <E_T> and ratio vs run index
//   <outTag>_towers.txt : per tower: eta, phi, runs used, overall <E_T> (sum E_T / sum NHits), mean ratio, ratio RMS, flags
//   <outTag>.root       : all histograms

#include <vector>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <iostream>
#include <algorithm>
#include <cmath>
#include "TFile.h"
#include "TH1.h"
#include "TH2.h"
#include "TGraph.h"
#include "TLine.h"
#include "TLegend.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TString.h"
#include "TowerMap.h"
using namespace std;

static double median(vector<double> v)              // copy on purpose: nth_element reorders
{
   if (v.empty()) return 0.;
   const size_t m = v.size() / 2;
   nth_element(v.begin(), v.begin() + m, v.end());
   return v[m];
}

void CalibQA(const char* inFile = "Isobars_full.root",
             const char* runListFile = "/gpfs/mnt/gpfs01/star/pwg/walz/Isobars2018/data/Isobars_2018.txt",
             const char* outTag = "CalibQA",
             const char* badRunsFile = "",     // e.g. "TowerQA2_final_badruns.txt": runs listed there are skipped; "" = use all runs
             int    minEvents = 0,             // runs with fewer events are skipped
             double minHits   = 100,           // tower-runs with fewer hits are skipped (statistics of <E_T>)
             double deadCut   = 0.02,          // as TowerQA2: <nHits> below -> dead, skipped
             double hotCut    = 0.40,          //              <nHits> above -> hot, skipped
             double edgeFactor = 0.67,         // as TowerQA2: edge towers' <nHits> scaled by 1/edgeFactor for the dead / hot check
             double devCut    = 0.10,          // tower flagged "offset" if |mean ratio - 1| > devCut
             double spreadCut = 0.10,          // tower flagged "unstable" if the RMS of its ratio over the runs > spreadCut
             double eMin = 0.2, double eMax = 0.8,     // colour range of the <E_T> map [GeV]
             double rMin = 0.5, double rMax = 1.5,     // colour range of the ratio map
             const char* showTowers = "3407",  // towers always drawn on the last page (comma or space separated)
             int    nWorst = 5)                // + this many of the worst flagged towers
{
   gStyle->SetOptStat(0);
   TFile* f = TFile::Open(inFile);
   if (!f || f->IsZombie()) { cout << "Cannot open " << inFile << endl; return; }
   TH2D* hN  = (TH2D*) f->Get("MapTower_RunID_NHits_TowerID");
   TH2D* hE  = (TH2D*) f->Get("MapTower_RunID_Energy_TowerID");
   TH1D* hEv = (TH1D*) f->Get("MapTower_RunID_NEvents");
   if (!hN || !hE || !hEv) { cout << "Missing MapTower_* histograms in " << inFile << endl; return; }
   const int NT = hN->GetNbinsY();
   const int nRuns = hN->GetNbinsX() - 1;

   vector<unsigned int> runId(1, 0);                          // run index = line number, starting at 1
   {
      ifstream in(runListFile);
      if (!in.is_open()) cout << "WARNING: cannot open run list " << runListFile << " - run numbers will be 0." << endl;
      unsigned int rn;
      while (in >> rn) runId.push_back(rn);
   }

   // runs to skip: TowerQA2 _final_badruns.txt (first column = runId)
   vector<char> skipRun(nRuns + 1, 0);
   int nSkipList = 0;
   if (badRunsFile && badRunsFile[0]) {
      ifstream in(badRunsFile);
      if (!in.is_open()) cout << "WARNING: cannot open " << badRunsFile << " - all runs used." << endl;
      string line;
      while (getline(in, line)) {
         if (line.empty() || line[0] == '#') continue;
         istringstream is(line);
         unsigned int rid = 0;  int ridx = 0;
         if (!(is >> rid >> ridx)) continue;
         if (ridx >= 1 && ridx <= nRuns) { skipRun[ridx] = 1; ++nSkipList; }
      }
      cout << "Skipping " << nSkipList << " runs listed in " << badRunsFile << endl;
   }

   // towers: eta, phi, ring (20 |eta| rings, ring 0 = smallest |eta|), edge scaling
   const int NRING = 20;
   double ringEta[NRING];
   for (int i = 0; i < NRING; ++i) ringEta[i] = fabs(TowerMap::Eta(i + 1));
   vector<double> tEta(NT + 1, 0.), tPhi(NT + 1, 0.), sc(NT + 1, 1.);
   vector<int> ringOf(NT + 1, -1);
   for (int t = 1; t <= NT; ++t) {
      double e = 0., p = 0.;
      if (!TowerMap::Get(t, e, p)) continue;
      tEta[t] = e;  tPhi[t] = p;
      for (int i = 0; i < NRING; ++i) if (fabs(fabs(e) - ringEta[i]) < 0.0005) ringOf[t] = i;
      if (fabs(fabs(e) - 0.967) < 0.0005 && edgeFactor > 0.) sc[t] = 1. / edgeFactor;
   }
   const int ringCentre = 0, ringEdge = NRING - 1;

   // ---------- per run: <E_T> of every used tower, ring medians, ratios ----------
   TH2F* hMapE = new TH2F("hET_map",    "<E_{T}> = #SigmaE_{T} / NHits;run index;tower ID", nRuns, 0.5, nRuns + 0.5, NT, 0.5, NT + 0.5);
   TH2F* hMapR = new TH2F("hRatio_map", "<E_{T}> / median of its #eta ring in the same run;run index;tower ID", nRuns, 0.5, nRuns + 0.5, NT, 0.5, NT + 0.5);
   hMapE->SetMinimum(eMin);  hMapE->SetMaximum(eMax);
   hMapR->SetMinimum(rMin);  hMapR->SetMaximum(rMax);

   vector<double> sumR(NT + 1, 0.), sumR2(NT + 1, 0.), sumE(NT + 1, 0.), sumN(NT + 1, 0.);
   vector<int> nUsed(NT + 1, 0);
   vector<double> gRun, gAll, gCen, gEdg;                    // per-run medians
   vector<double> et(NT + 1, 0.);
   vector<char> use(NT + 1, 0);
   int nRunsUsed = 0;
   for (int r = 1; r <= nRuns; ++r) {
      const double ev = hEv->GetBinContent(r + 1);
      if (ev < minEvents || ev <= 0 || skipRun[r]) continue;
      vector<vector<double> > ringVals(NRING);
      vector<double> allVals;
      for (int t = 1; t <= NT; ++t) {
         use[t] = 0;
         const double nh = hN->GetBinContent(r + 1, t);
         const double rate = nh / ev * sc[t];
         if (rate < deadCut || rate > hotCut || nh < minHits || ringOf[t] < 0) continue;
         et[t] = hE->GetBinContent(r + 1, t) / nh;
         use[t] = 1;
         ringVals[ringOf[t]].push_back(et[t]);
         allVals.push_back(et[t]);
      }
      if (allVals.empty()) continue;
      ++nRunsUsed;
      double ringMed[NRING];
      for (int i = 0; i < NRING; ++i) ringMed[i] = median(ringVals[i]);
      gRun.push_back(r);  gAll.push_back(median(allVals));  gCen.push_back(ringMed[ringCentre]);  gEdg.push_back(ringMed[ringEdge]);
      for (int t = 1; t <= NT; ++t) {
         if (!use[t] || ringMed[ringOf[t]] <= 0.) continue;
         const double ratio = et[t] / ringMed[ringOf[t]];
         hMapE->SetBinContent(r, t, et[t]);
         hMapR->SetBinContent(r, t, ratio);
         sumR[t] += ratio;  sumR2[t] += ratio * ratio;  ++nUsed[t];
         sumE[t] += hE->GetBinContent(r + 1, t);  sumN[t] += hN->GetBinContent(r + 1, t);
      }
   }
   cout << "Runs used: " << nRunsUsed << " of " << nRuns << endl;

   // ---------- per tower: offset and stability ----------
   TH1D* hTowR  = new TH1D("hTowerMeanRatio", "per tower: mean of <E_{T}> / ring median over the runs (error bar = RMS over the runs);tower ID;mean ratio", NT, 0.5, NT + 0.5);
   TH1D* hTowE  = new TH1D("hTowerET", "per tower: #SigmaE_{T} / #SigmaNHits over all used runs;tower ID;<E_{T}> [GeV]", NT, 0.5, NT + 0.5);
   TH1D* hDistR = new TH1D("hMeanRatioDist", "per-tower mean ratio (one entry per tower);mean of <E_{T}> / ring median;towers", 200, 0., 3.);
   TH1D* hDistS = new TH1D("hRatioRMSDist", "per-tower RMS of the ratio over the runs (one entry per tower);RMS;towers", 200, 0., 0.5);
   vector<double> mR(NT + 1, 0.), sR(NT + 1, 0.);
   vector<int> flagged;
   int nOff = 0, nUnst = 0, nWithData = 0;
   FILE* ft = fopen(Form("%s_towers.txt", outTag), "w");
   fprintf(ft, "# CalibQA: per tower, runs used = %d; ratio = <E_T> / median <E_T> of the same |eta| ring in the same run\n", nRunsUsed);
   fprintf(ft, "# flags: O = offset (|mean ratio - 1| > %.3f), U = unstable (ratio RMS over runs > %.3f), - = no data (dead / hot / < %.0f hits in all runs)\n", devCut, spreadCut, minHits);
   fprintf(ft, "# towerID eta phi nRuns ET[GeV] meanRatio ratioRMS flags\n");
   for (int t = 1; t <= NT; ++t) {
      if (nUsed[t] == 0) { fprintf(ft, "%d %.3f %.3f 0 0 0 0 -\n", t, tEta[t], tPhi[t]); continue; }
      ++nWithData;
      mR[t] = sumR[t] / nUsed[t];
      const double var = sumR2[t] / nUsed[t] - mR[t] * mR[t];
      sR[t] = var > 0. ? sqrt(var) : 0.;
      const double etAll = sumN[t] > 0. ? sumE[t] / sumN[t] : 0.;
      hTowR->SetBinContent(t, mR[t]);  hTowR->SetBinError(t, sR[t]);
      hTowE->SetBinContent(t, etAll);
      hDistR->Fill(mR[t]);  hDistS->Fill(sR[t]);
      const bool off = fabs(mR[t] - 1.) > devCut, unst = sR[t] > spreadCut;
      if (off) ++nOff;
      if (unst) ++nUnst;
      if (off || unst) flagged.push_back(t);
      fprintf(ft, "%d %.3f %.3f %d %.4f %.4f %.4f %s%s\n", t, tEta[t], tPhi[t], nUsed[t], etAll, mR[t], sR[t], off ? "O" : "", unst ? "U" : "");
   }
   fclose(ft);
   // sort the flagged towers by how far they are off (|mean ratio - 1| + RMS), worst first
   for (size_t i = 0; i < flagged.size(); ++i)
      for (size_t j = i + 1; j < flagged.size(); ++j)
         if (fabs(mR[flagged[j]] - 1.) + sR[flagged[j]] > fabs(mR[flagged[i]] - 1.) + sR[flagged[i]]) { const int tmp = flagged[i]; flagged[i] = flagged[j]; flagged[j] = tmp; }

   cout << "Towers with data: " << nWithData << " of " << NT << ";  offset (|mean ratio - 1| > " << devCut << "): " << nOff
        << ";  unstable (ratio RMS > " << spreadCut << "): " << nUnst << ";  flagged in total: " << flagged.size() << endl;
   cout << "Worst towers (towerID: mean ratio, ratio RMS, runs used, eta, phi):" << endl;
   for (size_t i = 0; i < flagged.size() && i < 20; ++i) {
      const int t = flagged[i];
      cout << Form("  %4d: %.3f  %.3f  %4d   eta %+.3f  phi %+.3f", t, mR[t], sR[t], nUsed[t], tEta[t], tPhi[t]) << endl;
   }
   cout << "Wrote " << outTag << "_towers.txt" << endl;

   // ---------- plots ----------
   const TString pdf = Form("%s.pdf", outTag);
   TCanvas* c1 = new TCanvas("cETmap", "<E_T> map", 1200, 800);
   c1->SetRightMargin(0.13);
   hMapE->Draw("COLZ");
   c1->Print(pdf + "(");

   TCanvas* c2 = new TCanvas("cRatioMap", "ratio map", 1200, 800);
   c2->SetRightMargin(0.13);
   hMapR->Draw("COLZ");
   c2->Print(pdf);

   TCanvas* c3 = new TCanvas("cTowerRatio", "per-tower mean ratio", 1200, 600);
   c3->SetGrid(1, 1);
   hTowR->SetMinimum(0.);  hTowR->SetMaximum(3.);
   hTowR->SetMarkerStyle(20);  hTowR->SetMarkerSize(0.3);  hTowR->SetMarkerColor(kBlue);  hTowR->SetLineColor(kBlue);
   hTowR->Draw("E1 P");
   TLine* l31 = new TLine(0.5, 1. - devCut, NT + 0.5, 1. - devCut);
   TLine* l32 = new TLine(0.5, 1. + devCut, NT + 0.5, 1. + devCut);
   l31->SetLineColor(kRed);  l32->SetLineColor(kRed);  l31->SetLineStyle(2);  l32->SetLineStyle(2);
   l31->Draw();  l32->Draw();
   c3->Print(pdf);

   TCanvas* c4 = new TCanvas("cRatioDist", "distribution of the per-tower mean ratio", 1200, 600);
   c4->Divide(2, 1);
   c4->cd(1);  gPad->SetLogy(1);  gPad->SetGrid(1, 1);
   hDistR->SetLineColor(kBlack);  hDistR->Draw("hist");
   const double yd = hDistR->GetMaximum();
   TLine* l41 = new TLine(1. - devCut, 0.5, 1. - devCut, yd);
   TLine* l42 = new TLine(1. + devCut, 0.5, 1. + devCut, yd);
   l41->SetLineColor(kRed);  l42->SetLineColor(kRed);  l41->SetLineStyle(2);  l42->SetLineStyle(2);
   l41->Draw();  l42->Draw();
   c4->cd(2);  gPad->SetLogy(1);  gPad->SetGrid(1, 1);
   hDistS->SetLineColor(kBlack);  hDistS->Draw("hist");
   TLine* l43 = new TLine(spreadCut, 0.5, spreadCut, hDistS->GetMaximum());
   l43->SetLineColor(kRed);  l43->SetLineStyle(2);  l43->Draw();
   c4->Print(pdf);

   TCanvas* c5 = new TCanvas("cRunMedians", "median <E_T> per run", 1200, 600);
   c5->SetGrid(1, 1);
   if (!gRun.empty()) {
      double ymn = 1e9, ymx = -1e9;
      for (size_t i = 0; i < gRun.size(); ++i) {
         ymn = min(ymn, min(gAll[i], min(gCen[i], gEdg[i])));  ymx = max(ymx, max(gAll[i], max(gCen[i], gEdg[i])));
      }
      TH1F* fr5 = gPad->DrawFrame(0.5, ymn - 0.05 * (ymx - ymn), nRuns + 0.5, ymx + 0.25 * (ymx - ymn));
      fr5->SetTitle("median <E_{T}> of the used towers per run;run index;median <E_{T}> [GeV]");
      TGraph* ga = new TGraph((int)gRun.size(), &gRun[0], &gAll[0]);
      TGraph* gc = new TGraph((int)gRun.size(), &gRun[0], &gCen[0]);
      TGraph* ge = new TGraph((int)gRun.size(), &gRun[0], &gEdg[0]);
      ga->SetMarkerStyle(20);  ga->SetMarkerSize(0.4);  ga->SetMarkerColor(kBlack);
      gc->SetMarkerStyle(20);  gc->SetMarkerSize(0.4);  gc->SetMarkerColor(kBlue);
      ge->SetMarkerStyle(20);  ge->SetMarkerSize(0.4);  ge->SetMarkerColor(kRed);
      ga->Draw("P same");  gc->Draw("P same");  ge->Draw("P same");
      TLegend* l5 = new TLegend(0.12, 0.75, 0.45, 0.89);
      l5->AddEntry(ga, "all towers", "p");
      l5->AddEntry(gc, Form("central ring |#eta| = %.3f", ringEta[ringCentre]), "p");
      l5->AddEntry(ge, Form("edge ring |#eta| = %.3f", ringEta[ringEdge]), "p");
      l5->Draw();
   }
   c5->Print(pdf);

   // towers to show: showTowers + the nWorst worst flagged ones
   vector<int> show;
   {
      TString lst(showTowers);
      lst.ReplaceAll(",", " ");
      istringstream is(lst.Data());
      int tx;
      while (is >> tx) if (tx >= 1 && tx <= NT) show.push_back(tx);
      for (size_t i = 0; i < flagged.size() && (int)i < nWorst; ++i)
         if (find(show.begin(), show.end(), flagged[i]) == show.end()) show.push_back(flagged[i]);
   }
   const int nShow = (int) show.size();
   TCanvas* c6 = new TCanvas("cTowersVsRun", "selected towers vs run", 1400, 280 * (nShow > 0 ? nShow : 1));
   if (nShow > 0) {
      c6->Divide(2, nShow);
      for (int k6 = 0; k6 < nShow; ++k6) {                      // (not "is": used for the istringstream above, confuses CINT)
         const int t = show[k6];
         TGraph* gE = new TGraph();  TGraph* gR = new TGraph();
         for (int r = 1; r <= nRuns; ++r) {
            const double v = hMapE->GetBinContent(r, t);
            if (v <= 0.) continue;                                   // run not used for this tower
            gE->SetPoint(gE->GetN(), r, v);
            gR->SetPoint(gR->GetN(), r, hMapR->GetBinContent(r, t));
         }
         c6->cd(2 * k6 + 1);  gPad->SetGrid(1, 1);
         if (gE->GetN() > 0) {
            gE->SetTitle(Form("tower %d (#eta %+.3f, #phi %+.3f): <E_{T}>;run index;<E_{T}> [GeV]", t, tEta[t], tPhi[t]));
            gE->SetMarkerStyle(20);  gE->SetMarkerSize(0.4);  gE->SetMarkerColor(kRed);
            gE->Draw("AP");
         }
         c6->cd(2 * k6 + 2);  gPad->SetGrid(1, 1);
         if (gR->GetN() > 0) {
            gR->SetTitle(Form("tower %d: <E_{T}> / ring median (mean %.3f, RMS %.3f);run index;ratio", t, mR[t], sR[t]));
            gR->SetMarkerStyle(20);  gR->SetMarkerSize(0.4);  gR->SetMarkerColor(kBlue);
            gR->Draw("AP");
            TLine* l1 = new TLine(gR->GetXaxis()->GetXmin(), 1., gR->GetXaxis()->GetXmax(), 1.);
            l1->SetLineStyle(2);  l1->Draw();
         }
      }
   }
   c6->Print(pdf + ")");
   cout << "Wrote " << pdf << endl;

   TFile* fo = new TFile(Form("%s.root", outTag), "RECREATE");
   hMapE->Write();  hMapR->Write();  hTowR->Write();  hTowE->Write();  hDistR->Write();  hDistS->Write();
   c3->Write();  c4->Write();  c5->Write();  c6->Write();
   fo->Close();
   cout << "Wrote " << outTag << ".root" << endl;
}