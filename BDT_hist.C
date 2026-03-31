// ------------------------------------------------------------
// TMVA mBB overlay: Signal vs Background
//  - Inclusive
//  - BDT > threshold (default 0.4)
//  - Optional normalization mode
//
// Assumes TMVA tree has:
//   classID (sig/bkg label), BDT response branch, mBB branch, optional weight.
//
// IMPORTANT:
//  - mBB often stored in MeV in TMVA trees. Set MBB_SCALE = 1000 to plot GeV.
//  - Check classID mapping in your file (sig=1,bkg=0 is common but not guaranteed).
// ------------------------------------------------------------

#include <iostream>
#include <cmath>
#include <algorithm>
#include <string>

#include "TFile.h"
#include "TTree.h"
#include "TString.h"
#include "TROOT.h"
#include "TStyle.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TH1F.h"
#include "TLine.h"
#include "TSystem.h"

static void safeDivide(TH1* ratio, const TH1* num, const TH1* den){
  if (!ratio || !num || !den) return;
  ratio->Reset("ICES");
  ratio->SetDirectory(0);

  const int nb = num->GetNbinsX();
  for (int i = 1; i <= nb; ++i){
    const double a  = num->GetBinContent(i);
    const double ea = num->GetBinError(i);
    const double b  = den->GetBinContent(i);
    const double eb = den->GetBinError(i);

    if (b <= 0.0 || !std::isfinite(b)){
      ratio->SetBinContent(i, 0.0);
      ratio->SetBinError(i, 0.0);
      continue;
    }

    const double r = a / b;
    double rel2 = 0.0;
    if (a > 0.0 && std::isfinite(a)) rel2 += (ea*ea)/(a*a);
    rel2 += (eb*eb)/(b*b);

    const double er = r * std::sqrt(rel2);
    ratio->SetBinContent(i, r);
    ratio->SetBinError(i, er);
  }
}

void BDT_hist(bool normalize = true){

  gStyle->SetOptStat(0);

  // Resolved pTBB > 450 GeV
  //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/ResolvedVBF/Resolved77/Resolved77_AdaBoost_default_ptBB_G450.root";
  //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/ResolvedVBF/Resolved77/Resolved77_GradBoost_default_ptBB_G450.root";
  //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/ResolvedVBF/Resolved1b/Resolved1b_AdaBoost_default_ptBB_G450.root";
  //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/ResolvedVBF/Resolved1b/Resolved1b_GradBoost_default_ptBB_G450.root";
  
  // Resolved pTJJ > 450 GeV
  //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/ResolvedVBF/Resolved77/Resolved77_AdaBoost_default_ptJJ_G450.root";
  //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/ResolvedVBF/Resolved1b/Resolved1b_AdaBoost_default_ptJJ_G450.root";
  
  // Resolved 250 < pTBB < 450 GeV (only for VBF trigger)
  //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/ResolvedVBF/Resolved77/Resolved77_AdaBoost_default_ptBB_250_450.root";
  
  // Resolved 250 < pTJJ < 450 GeV
  //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/ResolvedVBF/Resolved77/Resolved77_AdaBoost_default_ptJJ_250_450.root";
  //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/ResolvedVBF/Resolved1b/Resolved1b_AdaBoost_default_ptJJ_250_450.root";

  // Boosted pTBB > 450 GeV
  //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/BoostedVBF/ptBB_G450/Boosted0_AdaBoost_default_events.root";
  //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/BoostedVBF/ptBB_G450/Boosted50_AdaBoost_default_events.root";
  //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/BoostedVBF/ptBB_G450/Boosted60_AdaBoost_default_events.root";
  //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/BoostedVBF/ptBB_G450/Boosted70_AdaBoost_default_events.root";
  //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/BoostedVBF/ptBB_G450/Boosted80_AdaBoost_default_events.root";

  // Boosted pTJJ > 450 GeV
  //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/BoostedVBF/ptJJ_G450/Boosted0_AdaBoost_default_ptJJ_G450.root";
  //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/BoostedVBF/ptJJ_G450/Boosted50_AdaBoost_default_ptJJ_G450.root";
  //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/BoostedVBF/ptJJ_G450/Boosted60_AdaBoost_default_ptJJ_G450.root";
  //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/BoostedVBF/ptJJ_G450/Boosted70_AdaBoost_default_ptJJ_G450.root";
  //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/BoostedVBF/ptJJ_G450/Boosted80_AdaBoost_default_ptJJ_G450.root";

  // Boosted 250 < pTBB < 450 GeV
  //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/BoostedVBF/ptBB_250_450/Boosted0_AdaBoost_default_ptBB_250_450.root";
  //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/BoostedVBF/ptBB_250_450/Boosted50_AdaBoost_default_ptBB_250_450.root";
  //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/BoostedVBF/ptBB_250_450/Boosted60_AdaBoost_default_ptBB_250_450.root";
  //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/BoostedVBF/ptBB_250_450/Boosted70_AdaBoost_default_ptBB_250_450.root";
  //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/BoostedVBF/ptBB_250_450/Boosted80_AdaBoost_default_ptBB_250_450.root";

  // Boosted 250 < pTJJ > 450 GeV
  const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/BoostedVBF/ptJJ_250_450/Boosted0_AdaBoost_default_ptJJ_250_450.root";
  //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/BoostedVBF/ptJJ_250_450/Boosted50_AdaBoost_default_ptJJ_250_450.root";
  //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/BoostedVBF/ptJJ_250_450/Boosted60_AdaBoost_default_ptJJ_250_450.root";
  //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/BoostedVBF/ptJJ_250_450/Boosted70_AdaBoost_default_ptJJ_250_450.root";
  //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/BoostedVBF/ptJJ_250_450/Boosted80_AdaBoost_default_ptJJ_250_450.root";

  const char* TREE_PATH   = "dataset/TestTree";   // or dataset/TrainTree
  const char* OUTDIR      = "tmva_mBB_sigbkg_Boosted";

  const char* MBB_BRANCH  = "mBB";
  const char* BDT_BRANCH  = "BDT";                // BDT, BDTG, etc.
  const char* W_BRANCH    = "weight";             // set "" if absent

  const int SIG_ID = 0;                           // verify for your TMVA file
  const int BKG_ID = 1;                           // verify for your TMVA file
  
  //const double BDT_CUT = 0.232; // Resolved77 AB (D) ptBB > 450 GeV best BDT cut
  //const double BDT_CUT = 0.742; // Resolved77 GB (D) ptBB > 450 GeV best BDT cut
  //const double BDT_CUT = 0.333; // Resolved771b AB (D) ptBB > 450 GeV best BDT cut
  //const double BDT_CUT = 0.782; // Resolved771b GB (D) ptBB > 450 GeV best BDT cut

  //const double BDT_CUT = 0.192; // Resolved77 AB (D) ptJJ > 450 GeV best BDT cut
  //const double BDT_CUT = 0.273; // Resolved771b AB (D) ptJJ > 450 GeV best BDT cut

  //const double BDT_CUT = 0.273; // Resolved77 AB (D) 250 < ptBB < 450 GeV best BDT cut

  //const double BDT_CUT = 0.232; // Resolved77 AB (D) 250 < ptJJ < 450 GeV best BDT cut
  //const double BDT_CUT = 0.354; // Resolved771b AB (D) 250 < ptJJ < 450 GeV best BDT cut

  //const double BDT_CUT = 0.313; // Boosted0  ptBB > 450 GeV best BDT cut
  //const double BDT_CUT = 0.150;
  //const double BDT_CUT = 0.374; // Boosted50 ptBB > 450 GeV best BDT cut
  //const double BDT_CUT = 0.253; // Boosted60 ptBB > 450 GeV best BDT cut
  //const double BDT_CUT = 0.212; // Boosted70 ptBB > 450 GeV best BDT cut
  //const double BDT_CUT = 0.253; // Boosted80 ptBB > 450 GeV best BDT cut

  //const double BDT_CUT = 0.515; // Boosted0  ptJJ > 450 GeV best BDT cut
  //const double BDT_CUT = 0.313; // Boosted50 ptJJ > 450 GeV best BDT cut
  //const double BDT_CUT = 0.172; // Boosted60 ptJJ > 450 GeV best BDT cut
  //const double BDT_CUT = 0.212; // Boosted70 ptJJ > 450 GeV best BDT cut
  //const double BDT_CUT = 0.172; // Boosted80 ptJJ > 450 GeV best BDT cut

  //const double BDT_CUT = 0.273; // Boosted0  250 GeV < ptBB < 450 GeV best BDT cut
  //const double BDT_CUT = 0.152; // Boosted50 250 GeV < ptBB < 450 GeV best BDT cut
  //const double BDT_CUT = 0.172; // Boosted60 250 GeV < ptBB < 450 GeV best BDT cut
  //const double BDT_CUT = 0.253; // Boosted70 250 GeV < ptBB < 450 GeV best BDT cut
  //const double BDT_CUT = 0.172; // Boosted80 250 GeV < ptBB < 450 GeV best BDT cut

  const double BDT_CUT = 0.212; // Boosted0  250 GeV < ptJJ < 450 GeV best BDT cut
  //const double BDT_CUT = 0.051; // Boosted50 250 GeV < ptJJ < 450 GeV best BDT cut
  //const double BDT_CUT = 0.232; // Boosted60 250 GeV < ptJJ < 450 GeV best BDT cut
  //const double BDT_CUT = 0.091; // Boosted70 250 GeV < ptJJ < 450 GeV best BDT cut
  //const double BDT_CUT = 0.091; // Boosted80 250 GeV < ptJJ < 450 GeV best BDT cut

  // mBB binning (in displayed units)
  const int NBINS = 40;
  const double XMIN = 60.0;
  const double XMAX = 210.0;

  // If mBB stored in MeV and you want GeV:
  const double MBB_SCALE = 1000.0;                // use 1.0 if already in GeV

  const bool USE_WEIGHT = true;                   // false -> unweighted entries

  // Ratio range
  const double RATIO_YMIN = 0;
  const double RATIO_YMAX = 2.2;
  // ------------------------------------------------

  gSystem->mkdir(OUTDIR, kTRUE);

  TFile* f = TFile::Open(TMVA_FILE);
  if (!f || f->IsZombie()){
    std::cerr << "[ERROR] Cannot open " << TMVA_FILE << "\n";
    return;
  }

  TTree* t = dynamic_cast<TTree*>(f->Get(TREE_PATH));
  if (!t){
    std::cerr << "[ERROR] Cannot find tree: " << TREE_PATH << "\n";
    f->Close();
    return;
  }

  std::cout << "[INFO] Using tree: " << TREE_PATH << "\n";
  std::cout << "[INFO] Histogram mode:"
            << (normalize ? "UNIT_AREA normalized" : "RAW yields") << "\n";

  // Common expression (unit conversion included)
  TString exprBase = (MBB_SCALE != 1.0)
    ? Form("(%s/%g)", MBB_BRANCH, MBB_SCALE)
    : Form("%s", MBB_BRANCH);

  // 4 histograms:
  // inclusive sig/bkg, cut sig/bkg
  TH1F* hSigInc = new TH1F("hSigInc","",NBINS,XMIN,XMAX);
  TH1F* hBkgInc = new TH1F("hBkgInc","",NBINS,XMIN,XMAX);
  TH1F* hSigCut = new TH1F("hSigCut","",NBINS,XMIN,XMAX);
  TH1F* hBkgCut = new TH1F("hBkgCut","",NBINS,XMIN,XMAX);

  hSigInc->Sumw2(); hBkgInc->Sumw2(); hSigCut->Sumw2(); hBkgCut->Sumw2();

  auto makeSel = [&](int classID, bool withBDT)->TString{
    TString cls = Form("(classID==%d)", classID);
    TString bdt = withBDT ? Form("(%s>%g)", BDT_BRANCH, BDT_CUT) : "1";
    TString cut = Form("(%s)&&(%s)", cls.Data(), bdt.Data());

    if (USE_WEIGHT && std::string(W_BRANCH).size()>0){
      return Form("(%s)*(%s)", W_BRANCH, cut.Data());
    }
    return cut;
  };

  TString drawSigInc = Form("%s>>hSigInc", exprBase.Data());
  TString drawBkgInc = Form("%s>>hBkgInc", exprBase.Data());
  TString drawSigCut = Form("%s>>hSigCut", exprBase.Data());
  TString drawBkgCut = Form("%s>>hBkgCut", exprBase.Data());

  t->Draw(drawSigInc, makeSel(SIG_ID,false), "goff");
  t->Draw(drawBkgInc, makeSel(BKG_ID,false), "goff");
  t->Draw(drawSigCut, makeSel(SIG_ID,true),  "goff");
  t->Draw(drawBkgCut, makeSel(BKG_ID,true),  "goff");

  // Optional normalization (shape-only)
  if (normalize){
    for (auto h : {hSigInc,hBkgInc,hSigCut,hBkgCut}){
      const double I = h->Integral(0, h->GetNbinsX()+1);
      if (I > 0.0 && std::isfinite(I)) h->Scale(1.0/I);
    }
  }

  // Style
  for (auto h : {hSigInc,hSigCut}){
    h->SetLineColor(kRed-9);
    h->SetLineWidth(3);
    //h->SetFillColor(kRed-9);
    h->SetFillStyle(0);
  }
  for (auto h : {hBkgInc,hBkgCut}){
    h->SetLineColor(kBlue-9);
    h->SetLineWidth(3);
    //h->SetFillColor(kBlue-9);
    h->SetFillStyle(0);
  }

  // ---- helper to draw one panel (top+ratio) ----
  auto drawPanel = [&](TH1F* hSig, TH1F* hBkg, const char* panelTitle, const char* outName){

    TCanvas* c = new TCanvas(Form("c_%s",outName),"",800,800);
    TPad* p1 = new TPad("p1","p1",0.0,0.30,1.0,1.0);
    TPad* p2 = new TPad("p2","p2",0.0,0.00,1.0,0.30);

    p1->SetBottomMargin(0.02);
    p1->SetLeftMargin(0.16);
    p1->SetRightMargin(0.05);
    p1->Draw();

    p2->SetTopMargin(0.02);
    p2->SetBottomMargin(0.35);
    p2->SetLeftMargin(0.16);
    p2->SetRightMargin(0.05);
    p2->Draw();

    // top
    p1->cd();
    hSig->SetTitle("");
    hSig->GetXaxis()->SetLabelSize(0.0);
    hSig->GetYaxis()->SetTitleOffset(1.65);
    hSig->GetYaxis()->SetTitleSize(0.045);
    hSig->GetYaxis()->SetLabelSize(0.040);
    hSig->GetYaxis()->SetTitle( normalize ? "Normalized Entries" : "Weighted Entries" );

    const double ymax = 1.2 * std::max(hSig->GetMaximum(), hBkg->GetMaximum());
    hSig->SetMaximum(ymax>0 ? ymax : 1.0);
    hSig->SetMinimum(0.0);

    hSig->Draw("hist");
    hBkg->Draw("hist same");

    TLegend* leg = new TLegend(0.70, 0.78, 0.89, 0.89);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.040);
    leg->AddEntry(hSig, "Signal", "l");
    leg->AddEntry(hBkg, "Background", "l");
    leg->Draw();

    TLatex latex;
    latex.SetNDC();
    latex.SetTextFont(72);
    latex.SetTextSize(0.055);
    latex.DrawLatex(0.2,0.85,"#bf{#it{ATLAS}} Internal");
    latex.SetTextFont(42);
    latex.SetTextSize(0.04);
    latex.DrawLatex(0.2,0.8,panelTitle);

    TLatex latex2;
    latex2.SetNDC();
    latex2.SetTextFont(42);      
    latex2.SetTextSize(0.03);
    //latex2.DrawLatex(0.2, 0.76, "Resolved77 VBF Trigger AB (D) Model");
    //latex2.DrawLatex(0.2, 0.76, "Resolved77 VBF Trigger GB (D) Model");
    //latex2.DrawLatex(0.2, 0.76, "Resolved77 1b Triggers AB (D) Model");
    //latex2.DrawLatex(0.2, 0.76, "Resolved77 1b Triggers GB (D) Model");
    latex2.DrawLatex(0.2, 0.76, "Boosted0 VBF Trigger AB (D) Model");
    //latex2.DrawLatex(0.2, 0.76, "Boosted50 VBF Trigger AB (D) Model");
    //latex2.DrawLatex(0.2, 0.76, "Boosted60 VBF Trigger AB (D) Model");
    //latex2.DrawLatex(0.2, 0.76, "Boosted70 VBF Trigger AB (D) Model");
    //latex2.DrawLatex(0.2, 0.76, "Boosted80 VBF Trigger AB (D) Model");

    TLatex latex3;
    latex3.SetNDC();
    latex3.SetTextFont(42);      
    latex3.SetTextSize(0.03);
    // Cuts
    //latex3.DrawLatex(0.2, 0.72, "ptBB > 450 GeV");
    //latex3.DrawLatex(0.2, 0.72, "ptJJ > 450 GeV");
    //latex3.DrawLatex(0.2, 0.72, "250 GeV < ptBB < 450 GeV");
    latex3.DrawLatex(0.2, 0.72, "250 GeV < ptJJ < 450 GeV");

    // ratio = Sig/Bkg
    p2->cd();
    TH1F* hRatio = dynamic_cast<TH1F*>(hSig->Clone(Form("hRatio_%s", outName)));
    hRatio->SetDirectory(0);
    safeDivide(hRatio, hSig, hBkg);

    hRatio->SetTitle("");
    hRatio->GetYaxis()->SetTitle("S/B");
    hRatio->GetXaxis()->SetTitle("m_{BB} [GeV]");

    hRatio->GetYaxis()->SetNdivisions(505);
    hRatio->GetYaxis()->SetTitleSize(0.11);
    hRatio->GetYaxis()->SetLabelSize(0.10);
    hRatio->GetYaxis()->SetTitleOffset(0.55);

    hRatio->GetXaxis()->SetTitleSize(0.12);
    hRatio->GetXaxis()->SetLabelSize(0.11);
    hRatio->GetXaxis()->SetTitleOffset(1.05);

    hRatio->SetMarkerStyle(20);
    hRatio->SetMarkerSize(0.9);
    hRatio->SetLineColor(kBlack);

    hRatio->GetYaxis()->SetRangeUser(RATIO_YMIN, RATIO_YMAX);
    hRatio->Draw("E1");

    TLine* line = new TLine(XMIN, 1.0, XMAX, 1.0);
    line->SetLineStyle(2);
    line->Draw("same");

    c->SaveAs(Form("%s/%s_%s.png", OUTDIR, outName, normalize ? "norm" : "raw"));
    //c->SaveAs(Form("%s/%s.pdf", OUTDIR, outName));

    delete line;
    delete hRatio;
    delete leg;
    delete p1;
    delete p2;
    delete c;
  };

  drawPanel(hSigInc, hBkgInc, "Inclusive", "mBB_inclusive");
  drawPanel(hSigCut, hBkgCut, Form("BDT > %.2f", BDT_CUT), "mBB_BDTcut");

  delete hSigInc; delete hBkgInc; delete hSigCut; delete hBkgCut;
  f->Close();

  std::cout << "[INFO] Done. Output dir: " << OUTDIR << "\n";
}
