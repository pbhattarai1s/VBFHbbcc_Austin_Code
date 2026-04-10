// Classifier_yaml.C
// Usage:
//   Run all configs in YAML:
//     root -l -q 'Classifier_yaml.C("Rxx_ABD_class.yaml")'
//
//   Run one config only:
//     root -l -q 'Classifier_yaml.C("Rxx_ABD_class.yaml","Resolved77_ABD_ptJJ_250_450")'

#ifdef __CLING__
R__LOAD_LIBRARY(libyaml-cpp)
#endif

#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>
#include <string>
#include <stdexcept>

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
#include "TDirectory.h"
#include "TSystem.h"

#include <yaml-cpp/yaml.h>

static void DrawATLASInternal(double x, double y, double textSize = 0.05)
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

struct PlotConfig {
  std::string inFile     = "";
  std::string bdtBranch  = "BDT";
  std::string weightVar  = "weight";
  double      xMin       = -0.9;
  double      xMax       =  0.9;
  std::string outBase    = "Classifier";
  std::string modelLabel = "Model";
  std::string trainLabel = "Train";
  std::string testLabel  = "Test";
};

template <typename T>
static void AssignIfPresent(const YAML::Node& node, const char* key, T& target)
{
  if (node[key]) target = node[key].as<T>();
}

static TString SanitizeName(const std::string& s)
{
  TString out = s.c_str();
  out.ReplaceAll("/", "_");
  out.ReplaceAll("\\", "_");
  out.ReplaceAll(" ", "_");
  out.ReplaceAll(".", "_");
  out.ReplaceAll("-", "_");
  out.ReplaceAll(":", "_");
  out.ReplaceAll("(", "_");
  out.ReplaceAll(")", "_");
  out.ReplaceAll("{", "_");
  out.ReplaceAll("}", "_");
  out.ReplaceAll(",", "_");
  return out;
}

static PlotConfig BuildConfigFromNode(const YAML::Node& cfgNode)
{
  PlotConfig cfg;
  AssignIfPresent(cfgNode, "inFile",     cfg.inFile);
  AssignIfPresent(cfgNode, "bdtBranch",  cfg.bdtBranch);
  AssignIfPresent(cfgNode, "weightVar",  cfg.weightVar);
  AssignIfPresent(cfgNode, "xMin",       cfg.xMin);
  AssignIfPresent(cfgNode, "xMax",       cfg.xMax);
  AssignIfPresent(cfgNode, "outBase",    cfg.outBase);
  AssignIfPresent(cfgNode, "modelLabel", cfg.modelLabel);
  AssignIfPresent(cfgNode, "trainLabel", cfg.trainLabel);
  AssignIfPresent(cfgNode, "testLabel",  cfg.testLabel);
  return cfg;
}

static PlotConfig LoadConfig(const char* yamlFile, const char* configName)
{
  YAML::Node root = YAML::LoadFile(yamlFile);

  if (root["configs"]) {
    if (!root["configs"][configName]) {
      throw std::runtime_error(
        std::string("Config '") + configName + "' not found in YAML file " + yamlFile
      );
    }
    return BuildConfigFromNode(root["configs"][configName]);
  }

  return BuildConfigFromNode(root);
}

static void NormalizeHist(TH1D* h)
{
  if (!h) return;
  double integral = h->Integral(0, h->GetNbinsX() + 1, "width");
  if (integral > 0.0) h->Scale(1.0 / integral);
}

static void EnsureOutputDir(const std::string& outBase)
{
  TString outPng = Form("%s.png", outBase.c_str());
  TString outDir = gSystem->DirName(outPng);
  if (outDir.Length() > 0 && outDir != ".") {
    gSystem->mkdir(outDir, kTRUE);
  }
}

static void RunOneClassifier(const PlotConfig& cfg)
{
  // --------------------------------------------------
  // Kept in code
  // --------------------------------------------------
  const char* testTreePath   = "dataset/TestTree";
  const char* trainTreePath  = "dataset/TrainTree";
  const int   nBins          = 100;
  const bool  cutIsGreater   = true;
  const bool  drawSignifPad  = false;
  const double signifYMax    = 0.0;
  // --------------------------------------------------

  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(0);

  if (cfg.inFile.empty()) {
    std::cerr << "ERROR: empty input file path in config." << std::endl;
    return;
  }

  TFile* f = TFile::Open(cfg.inFile.c_str(), "READ");
  if (!f || f->IsZombie()) {
    std::cerr << "ERROR: cannot open file: " << cfg.inFile << std::endl;
    return;
  }

  TTree* tTest  = (TTree*)f->Get(testTreePath);
  TTree* tTrain = (TTree*)f->Get(trainTreePath);

  if (!tTest) {
    std::cerr << "ERROR: cannot find tree: " << testTreePath
              << " in " << cfg.inFile << std::endl;
    f->Close();
    return;
  }

  if (!tTrain) {
    std::cerr << "ERROR: cannot find tree: " << trainTreePath
              << " in " << cfg.inFile << std::endl;
    f->Close();
    return;
  }

  TString safeName = SanitizeName(cfg.outBase);

  // -----------------------------
  // Test/Train x Sig/Bkg hists
  // -----------------------------
  TString hTestSigName  = "hBDT_test_sig_tmp_"  + safeName;
  TString hTestBkgName  = "hBDT_test_bkg_tmp_"  + safeName;
  TString hTrainSigName = "hBDT_train_sig_tmp_" + safeName;
  TString hTrainBkgName = "hBDT_train_bkg_tmp_" + safeName;

  TString cutSig = Form("%s*(classID==0)", cfg.weightVar.c_str());
  TString cutBkg = Form("%s*(classID==1)", cfg.weightVar.c_str());

  tTest->Draw(Form("%s>>%s(%d,%f,%f)",
                   cfg.bdtBranch.c_str(), hTestSigName.Data(), nBins, cfg.xMin, cfg.xMax),
              cutSig.Data(), "goff");

  tTest->Draw(Form("%s>>%s(%d,%f,%f)",
                   cfg.bdtBranch.c_str(), hTestBkgName.Data(), nBins, cfg.xMin, cfg.xMax),
              cutBkg.Data(), "goff");

  tTrain->Draw(Form("%s>>%s(%d,%f,%f)",
                    cfg.bdtBranch.c_str(), hTrainSigName.Data(), nBins, cfg.xMin, cfg.xMax),
               cutSig.Data(), "goff");

  tTrain->Draw(Form("%s>>%s(%d,%f,%f)",
                    cfg.bdtBranch.c_str(), hTrainBkgName.Data(), nBins, cfg.xMin, cfg.xMax),
               cutBkg.Data(), "goff");

  TH1D* hTestSig  = (TH1D*)gDirectory->Get(hTestSigName);
  TH1D* hTestBkg  = (TH1D*)gDirectory->Get(hTestBkgName);
  TH1D* hTrainSig = (TH1D*)gDirectory->Get(hTrainSigName);
  TH1D* hTrainBkg = (TH1D*)gDirectory->Get(hTrainBkgName);

  if (!hTestSig || !hTestBkg || !hTrainSig || !hTrainBkg) {
    std::cerr << "ERROR: failed to create Test/Train Sig/Bkg histograms.\n"
              << "Check branches exist: " << cfg.bdtBranch
              << ", " << cfg.weightVar << ", classID" << std::endl;
    f->Close();
    return;
  }

  hTestSig  = (TH1D*)hTestSig ->Clone(("hTestSig_"  + std::string(hTestSigName.Data())).c_str());
  hTestBkg  = (TH1D*)hTestBkg ->Clone(("hTestBkg_"  + std::string(hTestBkgName.Data())).c_str());
  hTrainSig = (TH1D*)hTrainSig->Clone(("hTrainSig_" + std::string(hTrainSigName.Data())).c_str());
  hTrainBkg = (TH1D*)hTrainBkg->Clone(("hTrainBkg_" + std::string(hTrainBkgName.Data())).c_str());

  hTestSig->SetDirectory(0);
  hTestBkg->SetDirectory(0);
  hTrainSig->SetDirectory(0);
  hTrainBkg->SetDirectory(0);

  if (hTestSig->GetSumw2N()  == 0) hTestSig->Sumw2();
  if (hTestBkg->GetSumw2N()  == 0) hTestBkg->Sumw2();
  if (hTrainSig->GetSumw2N() == 0) hTrainSig->Sumw2();
  if (hTrainBkg->GetSumw2N() == 0) hTrainBkg->Sumw2();

  hTestSig->SetStats(0);
  hTestBkg->SetStats(0);
  hTrainSig->SetStats(0);
  hTrainBkg->SetStats(0);

  NormalizeHist(hTestSig);
  NormalizeHist(hTestBkg);
  NormalizeHist(hTrainSig);
  NormalizeHist(hTrainBkg);

  // Test styles: filled like TMVA-style plot
  hTestSig->SetLineColor(kBlue+2);
  hTestSig->SetLineWidth(2);
  hTestSig->SetFillColor(kBlue-9);
  hTestSig->SetFillStyle(1001);

  hTestBkg->SetLineColor(kRed+1);
  hTestBkg->SetLineWidth(2);
  hTestBkg->SetFillColor(kRed-9);
  hTestBkg->SetFillStyle(3354);

  // Train styles: dotted, no fill
  hTrainSig->SetLineColor(kOrange+1);
  hTrainSig->SetLineWidth(2);
  hTrainSig->SetLineStyle(3);
  hTrainSig->SetFillStyle(0);

  hTrainBkg->SetLineColor(kBlack);
  hTrainBkg->SetLineWidth(2);
  hTrainBkg->SetLineStyle(3);
  hTrainBkg->SetFillStyle(0);

  double yMax = 1.25 * std::max(
    std::max(hTestSig->GetMaximum(), hTestBkg->GetMaximum()),
    std::max(hTrainSig->GetMaximum(), hTrainBkg->GetMaximum())
  );

  // -----------------------------
  // Significance hists from TEST tree
  // -----------------------------
  TString hSigName = "hBDT_sig_yield_tmp_" + safeName;
  TString hBkgName = "hBDT_bkg_yield_tmp_" + safeName;

  tTest->Draw(Form("%s>>%s(%d,%f,%f)",
                   cfg.bdtBranch.c_str(), hSigName.Data(), nBins, cfg.xMin, cfg.xMax),
              cutSig.Data(), "goff");

  tTest->Draw(Form("%s>>%s(%d,%f,%f)",
                   cfg.bdtBranch.c_str(), hBkgName.Data(), nBins, cfg.xMin, cfg.xMax),
              cutBkg.Data(), "goff");

  TH1D* hS_y = (TH1D*)gDirectory->Get(hSigName);
  TH1D* hB_y = (TH1D*)gDirectory->Get(hBkgName);

  if (!hS_y || !hB_y) {
    std::cerr << "ERROR: failed to create significance histograms from TestTree.\n"
              << "Check branches exist: " << cfg.bdtBranch
              << ", " << cfg.weightVar << ", classID\n";
    f->Close();
    return;
  }

  hS_y = (TH1D*)hS_y->Clone(("hS_yield_" + std::string(hSigName.Data())).c_str());
  hB_y = (TH1D*)hB_y->Clone(("hB_yield_" + std::string(hBkgName.Data())).c_str());
  hS_y->SetDirectory(0);
  hB_y->SetDirectory(0);

  if (hS_y->GetSumw2N() == 0) hS_y->Sumw2();
  if (hB_y->GetSumw2N() == 0) hB_y->Sumw2();

  hS_y->SetStats(0);
  hB_y->SetStats(0);

  f->Close();

  // -----------------------------
  // Canvas + pads
  // -----------------------------
  TCanvas* c = new TCanvas(Form("c_%s", safeName.Data()), "Classifier", 50, 50, 1100, 850);

  TPad* pad1 = nullptr;
  TPad* pad2 = nullptr;

  if (drawSignifPad) {
    pad1 = new TPad(Form("pad1_%s", safeName.Data()), "", 0, 0.30, 1, 0.94);
    pad2 = new TPad(Form("pad2_%s", safeName.Data()), "", 0, 0.00, 1, 0.30);

    pad1->SetBottomMargin(0.02);
    pad1->SetLeftMargin(0.12);
    pad1->SetRightMargin(0.05);
    pad1->SetTopMargin(0.05);

    pad2->SetTopMargin(0.02);
    pad2->SetBottomMargin(0.35);
    pad2->SetLeftMargin(0.12);
    pad2->SetRightMargin(0.05);

    pad1->Draw();
    pad2->Draw();
    pad1->cd();
  } else {
    pad1 = new TPad(Form("pad1_%s", safeName.Data()), "", 0, 0.00, 1, 0.94);
    pad1->SetBottomMargin(0.12);
    pad1->SetLeftMargin(0.12);
    pad1->SetRightMargin(0.05);
    pad1->SetTopMargin(0.05);
    pad1->Draw();
    pad1->cd();
  }

  // -----------------------------
  // Top pad
  // -----------------------------
  TH1D* frame = new TH1D(Form("frame_%s", safeName.Data()), "", 1, cfg.xMin, cfg.xMax);
  frame->SetStats(0);
  frame->SetMinimum(0.0);
  frame->SetMaximum(yMax);
  frame->GetYaxis()->SetTitle("Normalized");
  frame->GetXaxis()->SetTitle("BDT");
  frame->GetYaxis()->SetTitleSize(0.05);
  frame->GetYaxis()->SetTitleOffset(1.05);

  if (drawSignifPad) {
    frame->GetXaxis()->SetLabelSize(0.0);
    frame->GetXaxis()->SetTitleSize(0.0);
  } else {
    frame->GetXaxis()->SetTitleSize(0.05);
  }

  frame->Draw();

  // Draw order: filled test first, train overlays on top
  // Filled test hists
  hTestBkg->Draw("HIST SAME");
  hTestSig->Draw("HIST SAME");
  
  // Final outline pass
  hTestSig->Draw("HIST SAME");
  hTestBkg->Draw("HIST SAME");

    // Train overlays
  hTrainSig->Draw("HIST SAME");
  hTrainBkg->Draw("HIST SAME");

  const std::string testSigLabel  = cfg.testLabel  + std::string(" Sig");
  const std::string testBkgLabel  = cfg.testLabel  + std::string(" Bkg");
  const std::string trainSigLabel = cfg.trainLabel + std::string(" Sig");
  const std::string trainBkgLabel = cfg.trainLabel + std::string(" Bkg");

  TLegend* leg = new TLegend(0.15, 0.68, 0.35, 0.84);
  leg->SetFillStyle(0);
  leg->SetBorderSize(1);
  leg->SetTextFont(42);
  leg->SetTextSize(0.032);
  leg->AddEntry(hTestSig,  testSigLabel.c_str(),  "lf");
  leg->AddEntry(hTestBkg,  testBkgLabel.c_str(),  "lf");
  leg->AddEntry(hTrainSig, trainSigLabel.c_str(), "l");
  leg->AddEntry(hTrainBkg, trainBkgLabel.c_str(), "l");
  leg->Draw();

  DrawATLASInternal(0.15, 0.87, 0.05);

  // Canvas title above plotting area
  c->cd();
  TLatex canvasTitle;
  canvasTitle.SetNDC();
  canvasTitle.SetTextFont(42);
  canvasTitle.SetTextSize(0.040);
  canvasTitle.SetTextAlign(22);
  canvasTitle.DrawLatex(0.50, 0.94, cfg.modelLabel.c_str());

  pad1->cd();

  // -----------------------------
  // Bottom pad: S/sqrt(B) vs cut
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
        bestZ = Z;
        bestCut = cut;
        bestS = S;
        bestBv = Bv;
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

    TH1D* frame2 = new TH1D(Form("frame2_%s", safeName.Data()), "", 1, cfg.xMin, cfg.xMax);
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
    frame2->Draw();

    gZ->Draw("L SAME");

    TLine* line = new TLine(bestCut, 0.0, bestCut, yTop);
    line->SetLineStyle(2);
    line->SetLineWidth(2);
    line->Draw();

    TPaveText* box = new TPaveText(0.58, 0.45, 0.88, 0.92, "NDC");
    box->SetFillStyle(0);
    box->SetBorderSize(1);
    box->SetTextFont(42);
    box->SetTextSize(0.08);
    box->AddText(Form("Best BDT cut: %s %.3f", (cutIsGreater ? ">" : "<"), bestCut));
    box->AddText(Form("Best S/#sqrt{B}: %.4f", bestZ));
    box->AddText(Form("S = %.3f, B = %.3f", bestS, bestBv));
    box->Draw();
  }

  EnsureOutputDir(cfg.outBase);

  TString outPng = Form("%s.png", cfg.outBase.c_str());
  c->SaveAs(outPng);

  std::cout << "[OK] Wrote: " << outPng << std::endl;
}

void classifierHist(const char* yamlFile = "classifier_config.yaml",
                     const char* configName = "")
{
  YAML::Node root;
  try {
    root = YAML::LoadFile(yamlFile);
  } catch (const std::exception& e) {
    std::cerr << "ERROR loading YAML file: " << e.what() << std::endl;
    return;
  }

  const std::string configNameStr = (configName ? std::string(configName) : "");

  // Run a single config if requested
  if (!configNameStr.empty()) {
    try {
      PlotConfig cfg = LoadConfig(yamlFile, configNameStr.c_str());
      RunOneClassifier(cfg);
    } catch (const std::exception& e) {
      std::cerr << "ERROR loading config '" << configNameStr << "': "
                << e.what() << std::endl;
    }
    return;
  }

  // Otherwise, run all configs in the YAML
  if (!root["configs"]) {
    try {
      PlotConfig cfg = BuildConfigFromNode(root);
      RunOneClassifier(cfg);
    } catch (const std::exception& e) {
      std::cerr << "ERROR loading top-level config: " << e.what() << std::endl;
    }
    return;
  }

  for (YAML::const_iterator it = root["configs"].begin(); it != root["configs"].end(); ++it) {
    std::string key = it->first.as<std::string>();
    if (key == "default") continue;

    try {
      PlotConfig cfg = LoadConfig(yamlFile, key.c_str());
      std::cout << "Running config: " << key << std::endl;
      RunOneClassifier(cfg);
    } catch (const std::exception& e) {
      std::cerr << "ERROR in config '" << key << "': " << e.what() << std::endl;
    }
  }
}