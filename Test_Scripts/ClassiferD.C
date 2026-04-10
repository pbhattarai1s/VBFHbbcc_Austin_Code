// PlotTMVA_BDTOutputPlusSignif.C
// Usage examples:
//   root -l -q 'PlotTMVA_BDTOutputPlusSignif.C("TMVA.root")'
//   root -l -q 'PlotTMVA_BDTOutputPlusSignif.C("TMVA.root","dataset/TestTree","BDT","weight",-0.9,0.9,80,true,true,4.0,"tmva_like")'
//
// Args:
//  inFile, treePath, bdtBranch, weightVar, xMin, xMax, nBins,
//  cutIsGreater, drawSignifPad, signifYMax(=0 -> auto), outBase

#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>

#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TPaveText.h"
#include "TLine.h"
#include "TGraph.h"
#include "TStyle.h"
#include "TString.h"

static void DrawATLASInternal(double x, double y, double textSize=0.05)
{
  TLatex lat;
  lat.SetNDC(true);
  lat.SetTextFont(72);
  lat.SetTextSize(textSize);
  lat.DrawLatex(x, y, "ATLAS");

  TLatex lat2;
  lat2.SetNDC(true);
  lat2.SetTextFont(42);
  lat2.SetTextSize(textSize);
  lat2.DrawLatex(x + 0.12, y, "Internal");
}

void ClassiferD(                  // Resolved77 vbf and 1b trigger samples
                                  //const char* inFile      = "trainings/trees/ResolvedVBF/Resolved77/Resolved77_AdaBoost_default_ptBB_G450.root",
                                  //const char* inFile      = "trainings/trees/ResolvedVBF/Resolved77/Resolved77_GradBoost_default_ptBB_G450.root",
                                  //const char* inFile      = "trainings/trees/ResolvedVBF/Resolved1b/Resolved1b_AdaBoost_default_ptBB_G450.root",
                                  //const char* inFile      = "trainings/trees/ResolvedVBF/Resolved1b/Resolved1b_GradBoost_default_ptBB_G450.root",

                                  //const char* inFile      = "trainings/trees/ResolvedVBF/Resolved77/Resolved77_AdaBoost_default_ptJJ_G450.root",
                                  //const char* inFile      = "trainings/trees/ResolvedVBF/Resolved1b/Resolved1b_AdaBoost_default_ptJJ_G450.root",

                                  //const char* inFile      = "trainings/trees/ResolvedVBF/Resolved77/Resolved77_AdaBoost_default_ptBB_250_450.root",
                                  const char* inFile      = "trainings/trees/ResolvedVBF/Resolved1b/Resolved1b_AdaBoost_default_ptBB_250_450.root",

                                  //const char* inFile      = "trainings/trees/ResolvedVBF/Resolved77/Resolved77_AdaBoost_default_ptJJ_250_450.root",
                                  //const char* inFile      = "trainings/trees/ResolvedVBF/Resolved1b/Resolved1b_AdaBoost_default_ptJJ_250_450.root",

                                  //Boosted0 samples
                                  //const char* inFile      = "trainings/trees/BoostedVBF/ptBB_G450/Boosted0_AdaBoost_default_events.root",
                                  //const char* inFile      = "trainings/trees/BoostedVBF/ptBB_250_450/Boosted0_AdaBoost_default_ptBB_250_450.root",
                                  //const char* inFile      = "trainings/trees/BoostedVBF/ptJJ_G450/Boosted0_AdaBoost_default_ptJJ_G450.root",
                                  //const char* inFile      = "trainings/trees/BoostedVBF/ptJJ_250_450/Boosted0_AdaBoost_default_ptJJ_250_450.root",
                                  //Boosted50 samples
                                  //const char* inFile      = "trainings/trees/BoostedVBF/ptBB_G450/Boosted50_AdaBoost_default_events.root",
                                  //const char* inFile      = "trainings/trees/BoostedVBF/ptBB_250_450/Boosted50_AdaBoost_default_ptBB_250_450.root",
                                  //const char* inFile      = "trainings/trees/BoostedVBF/ptJJ_G450/Boosted50_AdaBoost_default_ptJJ_G450.root",
                                  //const char* inFile      = "trainings/trees/BoostedVBF/ptJJ_250_450/Boosted50_AdaBoost_default_ptJJ_250_450.root",
                                  //Boosted60 samples
                                  //const char* inFile      = "trainings/trees/BoostedVBF/ptBB_G450/Boosted60_AdaBoost_default_events.root",
                                  //const char* inFile      = "trainings/trees/BoostedVBF/ptBB_250_450/Boosted60_AdaBoost_default_ptBB_250_450.root",
                                  //const char* inFile      = "trainings/trees/BoostedVBF/ptJJ_G450/Boosted60_AdaBoost_default_ptJJ_G450.root",
                                  //const char* inFile      = "trainings/trees/BoostedVBF/ptJJ_250_450/Boosted60_AdaBoost_default_ptJJ_250_450.root",
                                  //Boosted70 samples
                                  //const char* inFile      = "trainings/trees/BoostedVBF/ptBB_G450/Boosted70_AdaBoost_default_events.root",
                                  //const char* inFile      = "trainings/trees/BoostedVBF/ptBB_250_450/Boosted70_AdaBoost_default_ptBB_250_450.root",
                                  //const char* inFile      = "trainings/trees/BoostedVBF/ptJJ_G450/Boosted70_AdaBoost_default_ptJJ_G450.root",
                                  //const char* inFile      = "trainings/trees/BoostedVBF/ptJJ_250_450/Boosted70_AdaBoost_default_ptJJ_250_450.root",
                                  //Boosted80 samples
                                  //const char* inFile      = "trainings/trees/BoostedVBF/ptBB_G450/Boosted80_AdaBoost_default_events.root",
                                  //const char* inFile      = "trainings/trees/BoostedVBF/ptBB_250_450/Boosted80_AdaBoost_default_ptBB_250_450.root",
                                  //const char* inFile      = "trainings/trees/BoostedVBF/ptJJ_G450/Boosted80_AdaBoost_default_ptJJ_G450.root",
                                  //const char* inFile      = "trainings/trees/BoostedVBF/ptJJ_250_450/Boosted80_AdaBoost_default_ptJJ_250_450.root",
                                  const char* treePath    = "dataset/TestTree",
                                  const char* bdtBranch   = "BDT",
                                  const char* weightVar   = "weight",
                                  double xMin             = -0.9,
                                  double xMax             =  0.9,
                                  int nBins               = 80,
                                  bool cutIsGreater       = true,
                                  bool drawSignifPad      = false,
                                  double signifYMax       = 0.0,   // set 4.0 if you *really* want 0..4
                                  // Resolved77 vbf and 1b trigger samples
                                  //const char* outBase     = "classier_Resolved77_ABD_ptBB_G450") // output file name
                                  //const char* outBase     = "classier_Resolved77_GBD_ptBB_G450") // output file name
                                  //const char* outBase     = "classier_Resolved771b_ABD_ptBB_G450") // output file name
                                  //const char* outBase     = "classier_Resolved771b_GBD_ptBB_G450") // output file name

                                  //const char* outBase     = "classier_Resolved77_ABD_ptJJ_G450") // output file name
                                  //const char* outBase     = "classier_Resolved771b_ABD_ptJJ_G450") // output file name

                                  //const char* outBase     = "classier_Resolved77_ABD_ptBB_250_450") // output file name
                                  //const char* outBase     = "classier_Resolved771b_ABD_ptBB_250_450") // output file name

                                  //const char* outBase     = "classier_Resolved77_ABD_ptJJ_250_450") // output file name
                                  const char* outBase     = "classier_Resolved771b_ABD_ptJJ_250_450") // output file name
                                  // Boosted0 samples
                                  //const char* outBase     = "classier_Boosted0_ABD_ptBB_G450") // output file name
                                  //const char* outBase     = "classier_Boosted0_ABD_ptBB_250_450") // output file name
                                  //const char* outBase     = "classier_Boosted0_ABD_ptJJ_G450") // output file name
                                  //const char* outBase     = "classier_Boosted0_ABD_ptJJ_250_450") // output file name
                                  // Boosted50 samples
                                  //const char* outBase     = "classier_Boosted50_ABD_ptBB_G450") // output file name
                                  //const char* outBase     = "classier_Boosted50_ABD_ptBB_250_450") // output file name
                                  //const char* outBase     = "classier_Boosted50_ABD_ptJJ_G450") // output file name
                                  //const char* outBase     = "classier_Boosted50_ABD_ptJJ_250_450") // output file name
                                  // Boosted60 samples
                                  //const char* outBase     = "classier_Boosted60_ABD_ptBB_G450") // output file name
                                  //const char* outBase     = "classier_Boosted60_ABD_ptBB_250_450") // output file name
                                  //const char* outBase     = "classier_Boosted60_ABD_ptJJ_G450") // output file name
                                  //const char* outBase     = "classier_Boosted60_ABD_ptJJ_250_450") // output file name
                                  // Boosted70 samples
                                  //const char* outBase     = "classier_Boosted70_ABD_ptBB_G450") // output file name
                                  //const char* outBase     = "classier_Boosted70_ABD_ptBB_250_450") // output file name
                                  //const char* outBase     = "classier_Boosted70_ABD_ptJJ_G450") // output file name
                                  //const char* outBase     = "classier_Boosted70_ABD_ptJJ_250_450") // output file name
                                  // Boosted80 samples
                                  //const char* outBase     = "classier_Boosted80_ABD_ptBB_G450") // output file name
                                  //const char* outBase     = "classier_Boosted80_ABD_ptBB_250_450") // output file name
                                  //const char* outBase     = "classier_Boosted80_ABD_ptJJ_G450") // output file name
                                  //const char* outBase     = "classier_Boosted80_ABD_ptJJ_250_450") // output file name
{
  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(0);

  // -----------------------------
  // Open + get tree
  // -----------------------------
  TFile* f = TFile::Open(inFile, "READ");
  if (!f || f->IsZombie()) {
    std::cerr << "ERROR: cannot open file: " << inFile << std::endl;
    return;
  }

  TTree* t = (TTree*)f->Get(treePath);
  if (!t) {
    std::cerr << "ERROR: cannot find tree: " << treePath << " in " << inFile << std::endl;
    f->Close();
    return;
  }

  // -----------------------------
  // Fill weighted yield hists from tree (Signal: classID==0, Bkg: classID==1)
  // -----------------------------
  TString hSigName = "hBDT_sig_yield_tmp";
  TString hBkgName = "hBDT_bkg_yield_tmp";

  TString cutSig = Form("%s*(classID==0)", weightVar);
  TString cutBkg = Form("%s*(classID==1)", weightVar);

  t->Draw(Form("%s>>%s(%d,%f,%f)", bdtBranch, hSigName.Data(), nBins, xMin, xMax), cutSig.Data(), "goff");
  t->Draw(Form("%s>>%s(%d,%f,%f)", bdtBranch, hBkgName.Data(), nBins, xMin, xMax), cutBkg.Data(), "goff");

  TH1D* hS_y = (TH1D*)gDirectory->Get(hSigName);
  TH1D* hB_y = (TH1D*)gDirectory->Get(hBkgName);

  if (!hS_y || !hB_y) {
    std::cerr << "ERROR: failed to create histograms from tree.\n"
              << "Check branches exist: " << bdtBranch << ", " << weightVar << ", classID\n";
    f->Close();
    return;
  }

  // Detach
  hS_y = (TH1D*)hS_y->Clone("hS_yield");
  hB_y = (TH1D*)hB_y->Clone("hB_yield");
  hS_y->SetDirectory(0);
  hB_y->SetDirectory(0);
  f->Close();

  hS_y->Sumw2();
  hB_y->Sumw2();
  hS_y->SetStats(0);
  hB_y->SetStats(0);

  // -----------------------------
  // Make normalized clones for TMVA-like display
  // -----------------------------
  TH1D* hS = (TH1D*)hS_y->Clone("hS_norm");
  TH1D* hB = (TH1D*)hB_y->Clone("hB_norm");
  hS->SetDirectory(0);
  hB->SetDirectory(0);

  int nb = hS->GetNbinsX();
  double intS = hS->Integral(0, nBins+1, "width");
  double intB = hB->Integral(0, nBins+1, "width");
  if (intS > 0) hS->Scale(1.0 / intS);
  if (intB > 0) hB->Scale(1.0 / intB);

  // Style like TMVA
  hS->SetLineColor(kBlue+2);
  hS->SetLineWidth(2);
  hS->SetFillColor(kBlue-9);
  hS->SetFillStyle(1001);

  hB->SetLineColor(kRed+1);
  hB->SetLineWidth(2);
  hB->SetFillColor(kRed-9);
  hB->SetFillStyle(3354); // hatched

  // Determine y-max for normalized plot
  double yMax = 1.25 * std::max(hS->GetMaximum(), hB->GetMaximum());

  // -----------------------------
  // Canvas + pads
  // -----------------------------
  TCanvas* c = new TCanvas("c", "TMVA BDT output", 50, 50, 900, 700);

  TPad* pad1 = nullptr;
  TPad* pad2 = nullptr;

  if (drawSignifPad) {
    pad1 = new TPad("pad1","pad1",0,0.30,1,1.00);
    pad2 = new TPad("pad2","pad2",0,0.00,1,0.30);

    pad1->SetBottomMargin(0.02);
    pad1->SetLeftMargin(0.12);
    pad1->SetRightMargin(0.05);
    pad1->SetTopMargin(0.08);

    pad2->SetTopMargin(0.02);
    pad2->SetBottomMargin(0.35);
    pad2->SetLeftMargin(0.12);
    pad2->SetRightMargin(0.05);

    pad1->Draw();
    pad2->Draw();
    pad1->cd();
  } else {
    pad1 = (TPad*)c;
  }

  // -----------------------------
  // Top pad: TMVA-like normalized distributions
  // -----------------------------
  TH1D* frame = new TH1D("frame","",1,xMin,xMax);
  frame->SetStats(0);
  frame->SetMinimum(0.0);
  frame->SetMaximum(yMax);
  frame->GetYaxis()->SetTitle("Normalized");
  frame->GetXaxis()->SetTitle("BDT");
  frame->GetYaxis()->SetTitleSize(0.05);
  frame->GetYaxis()->SetTitleOffset(1.05);

  if (drawSignifPad) {
    frame->GetXaxis()->SetLabelSize(0.0); // hide x labels on top pad
    frame->GetXaxis()->SetTitleSize(0.0);
  } else {
    frame->GetXaxis()->SetTitleSize(0.05);
  }

  frame->Draw("AXIS");

  // Draw background first, then signal on top (TMVA look)
  hS->Draw("HIST SAME");
  hB->Draw("HIST SAME");

  // Legend like TMVA
  TLegend* leg = new TLegend(0.7, 0.75, 0.89, 0.88);
  leg->SetFillStyle(0);
  leg->SetBorderSize(1);
  leg->SetTextFont(42);
  leg->SetTextSize(0.035);
  leg->AddEntry(hS, "Signal", "f");
  leg->AddEntry(hB, "Background", "f");
  leg->Draw();

  DrawATLASInternal(0.14, 0.85, 0.05);

  TLatex latex2;
  latex2.SetNDC();
  latex2.SetTextFont(42);      
  latex2.SetTextSize(0.035);
  latex2.DrawLatex(0.14, 0.81, "S vs. B Classier Output Distribution");

  TLatex latex3;
  latex3.SetNDC();
  latex3.SetTextFont(42);      
  latex3.SetTextSize(0.035);
  //Resolved77 vbf and 1b triggers
  //latex3.DrawLatex(0.14, 0.77, "Resolved77 VBF Trigger AB (D) Model");
  //latex3.DrawLatex(0.14, 0.77, "Resolved77 VBF Trigger GB (D) Model");
  latex3.DrawLatex(0.14, 0.77, "Resolved77 1b Triggers AB (D) Model");
  //latex3.DrawLatex(0.14, 0.77, "Resolved77 1b Triggers GB (D) Model");
  //Boosted samples
  //latex3.DrawLatex(0.14, 0.77, "Boosted0 VBF Trigger AB (D) Model");
  //latex3.DrawLatex(0.14, 0.77, "Boosted50 VBF Trigger AB (D) Model");
  //latex3.DrawLatex(0.14, 0.77, "Boosted60 VBF Trigger AB (D) Model");
  //latex3.DrawLatex(0.14, 0.77, "Boosted70 VBF Trigger AB (D) Model");
  //latex3.DrawLatex(0.14, 0.77, "Boosted80 VBF Trigger AB (D) Model");

  TLatex latex4;
  latex4.SetNDC();
  latex4.SetTextFont(42);      
  latex4.SetTextSize(0.035);
  // Cuts
  //latex4.DrawLatex(0.14, 0.73, "ptBB > 450 GeV");
  //latex4.DrawLatex(0.14, 0.73, "250 GeV < ptBB < 450 GeV");
  //latex4.DrawLatex(0.14, 0.73, "ptJJ > 450 GeV");
  latex4.DrawLatex(0.14, 0.73, "250 GeV < ptJJ < 450 GeV");

  // -----------------------------
  // Bottom pad: S/sqrt(B) vs cut (from yield hists)
  // -----------------------------
  double bestCut = 0.0, bestZ = -1.0, bestS = 0.0, bestBv = 0.0;

  if (drawSignifPad) {
    pad2->cd();

    const int nX = hS_y->GetNbinsX();
    std::vector<double> vx, vZ;
    vx.reserve(nX);
    vZ.reserve(nX);

    for (int i = 1; i <= nX; ++i) {
      double cut = hS_y->GetXaxis()->GetBinCenter(i);
      double S = 0.0, Bv = 0.0;

      if (cutIsGreater) {
        S  = hS_y->Integral(i, nX+1);
        Bv = hB_y->Integral(i, nX+1);
      } else {
        S  = hS_y->Integral(0, i);
        Bv = hB_y->Integral(0, i);
      }

      double Z = (Bv > 0.0 ? S / std::sqrt(Bv) : 0.0);

      vx.push_back(cut);
      vZ.push_back(Z);

      if (Z > bestZ) {
        bestZ = Z; bestCut = cut; bestS = S; bestBv = Bv;
      }
    }

    TGraph* gZ = new TGraph((int)vx.size(), vx.data(), vZ.data());
    gZ->SetLineColor(kBlue+1);
    gZ->SetLineWidth(2);

    double yTop = signifYMax;
    if (yTop <= 0.0) {
      yTop = 1.25 * (*std::max_element(vZ.begin(), vZ.end()));
      if (yTop <= 0.0) yTop = 1.0;
    }

    TH1D* frame2 = new TH1D("frame2","",1,xMin,xMax);
    frame2->SetStats(0);
    frame2->SetMinimum(0.0);
    frame2->SetMaximum(yTop);
    frame2->GetXaxis()->SetTitle("BDT cut");
    frame2->GetYaxis()->SetTitle("S/#sqrt{B}");
    frame2->GetXaxis()->SetTitleSize(0.12);
    frame2->GetYaxis()->SetTitleSize(0.12);
    frame2->GetXaxis()->SetLabelSize(0.10);
    frame2->GetYaxis()->SetLabelSize(0.10);
    frame2->GetYaxis()->SetTitleOffset(0.55);
    frame2->Draw("AXIS");

    gZ->Draw("L SAME");

    TLine* line = new TLine(bestCut, 0.0, bestCut, yTop);
    line->SetLineStyle(2);
    line->SetLineWidth(2);
    line->Draw();

    TPaveText* box = new TPaveText(0.58, 0.45, 0.92, 0.92, "NDC");
    box->SetFillStyle(0);
    box->SetBorderSize(1);
    box->SetTextFont(42);
    box->SetTextSize(0.08);
    box->AddText(Form("Best BDT cut: %s %.3f", (cutIsGreater ? ">" : "<"), bestCut));
    box->AddText(Form("Best S/#sqrt{B}: %.4f", bestZ));
    box->AddText(Form("S = %.3f, B = %.3f", bestS, bestBv));
    box->Draw();
  }

  // Save
  TString outPng = Form("%s.png", outBase);
  c->SaveAs(outPng);

  std::cout << "[OK] Wrote: " << outPng << std::endl;
}