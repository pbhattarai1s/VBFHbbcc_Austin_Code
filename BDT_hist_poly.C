#ifdef __CLING__
R__LOAD_LIBRARY(libyaml-cpp)
#endif

#include <iostream>
#include <vector>
#include <string>
#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <cctype>
#include <TMath.h>

#include "yaml-cpp/yaml.h"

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
#include "TF1.h"
#include "TBox.h"
#include "TLine.h"
#include "TSystem.h"

struct SampleConfig {
  std::string inFile;
  std::string title;
  double bdtCut = -999.0;
};

struct SelectionConfig {
  std::string label;
  std::vector<std::string> sampleOrder;
  std::vector<std::pair<std::string, SampleConfig>> samples;
};

static std::string sanitizeName(const std::string& s)
{
  std::string out = s;
  for (char& c : out) {
    if (!(std::isalnum(static_cast<unsigned char>(c)) || c == '_' || c == '-')) {
      c = '_';
    }
  }
  return out;
}

static void safeDivide(TH1* ratio, const TH1* num, const TH1* den)
{
  if (!ratio || !num || !den) return;

  ratio->Reset("ICES");
  ratio->SetDirectory(0);

  const int nb = num->GetNbinsX();
  for (int i = 1; i <= nb; ++i) {
    const double a  = num->GetBinContent(i);
    const double ea = num->GetBinError(i);
    const double b  = den->GetBinContent(i);
    const double eb = den->GetBinError(i);

    if (b <= 0.0 || !std::isfinite(b)) {
      ratio->SetBinContent(i, 0.0);
      ratio->SetBinError(i, 0.0);
      continue;
    }

    const double r = a / b;
    double rel2 = 0.0;
    if (a > 0.0 && std::isfinite(a)) rel2 += (ea * ea) / (a * a);
    rel2 += (eb * eb) / (b * b);

    const double er = r * std::sqrt(rel2);
    ratio->SetBinContent(i, r);
    ratio->SetBinError(i, er);
  }
}

static std::vector<std::string> getSampleOrder(const YAML::Node& node)
{
  std::vector<std::string> order;
  if (!node || !node.IsSequence()) return order;

  for (std::size_t i = 0; i < node.size(); ++i) {
    order.push_back(node[i].as<std::string>());
  }
  return order;
}

static SelectionConfig loadSelectionConfig(const YAML::Node& root, const std::string& selectionKey)
{
  if (!root["selections"]) {
    throw std::runtime_error("YAML is missing top-level 'selections' node.");
  }

  const YAML::Node selNode = root["selections"][selectionKey];
  if (!selNode) {
    throw std::runtime_error("Selection key not found in YAML: " + selectionKey);
  }

  SelectionConfig cfg;
  cfg.label = selNode["label"] ? selNode["label"].as<std::string>() : selectionKey;
  cfg.sampleOrder = getSampleOrder(root["sampleOrder"]);

  if (!selNode["samples"]) {
    throw std::runtime_error("Selection '" + selectionKey + "' is missing 'samples'.");
  }

  const YAML::Node samplesNode = selNode["samples"];
  for (YAML::const_iterator it = samplesNode.begin(); it != samplesNode.end(); ++it) {
    const std::string sampleKey = it->first.as<std::string>();
    const YAML::Node s = it->second;

    SampleConfig sc;
    sc.inFile = s["inFile"].as<std::string>();
    sc.title  = s["title"].as<std::string>();
    sc.bdtCut = s["bdtCut"].as<double>();

    cfg.samples.push_back({sampleKey, sc});
  }

  if (!cfg.sampleOrder.empty()) {
    std::stable_sort(
      cfg.samples.begin(),
      cfg.samples.end(),
      [&](const auto& a, const auto& b) {
        auto ia = std::find(cfg.sampleOrder.begin(), cfg.sampleOrder.end(), a.first);
        auto ib = std::find(cfg.sampleOrder.begin(), cfg.sampleOrder.end(), b.first);

        const bool aFound = (ia != cfg.sampleOrder.end());
        const bool bFound = (ib != cfg.sampleOrder.end());

        if (aFound && bFound) return ia < ib;
        if (aFound) return true;
        if (bFound) return false;
        return a.first < b.first;
      }
    );
  }

  return cfg;
}

static std::vector<std::string> getSelectionKeys(const YAML::Node& root)
{
  std::vector<std::string> keys;
  if (!root["selections"]) return keys;

  const YAML::Node sels = root["selections"];
  for (YAML::const_iterator it = sels.begin(); it != sels.end(); ++it) {
    keys.push_back(it->first.as<std::string>());
  }
  return keys;
}


static TF1* fitBackgroundPol(TH1F* hBkg,
                              const std::string& name,
                              const std::string& polyOrder,
                              double fitLow,
                              double fitHigh,
                              double srLow,
                              double srHigh)
{
  if (!hBkg) return nullptr;

  TF1* pol = new TF1(name.c_str(), polyOrder.c_str(), fitLow, fitHigh);
  pol->SetTitle(polyOrder.c_str());

  int binLo = hBkg->FindBin(srLow  + 1e-6);
  int binHi = hBkg->FindBin(srHigh - 1e-6);

  if (binLo < 1) binLo = 1;
  if (binHi > hBkg->GetNbinsX()) binHi = hBkg->GetNbinsX();

  std::vector<double> savedErr;
  savedErr.reserve(binHi - binLo + 1);

  // Blind the Higgs window by giving those bins enormous uncertainty.
  // This makes the fit effectively ignore 100--140 GeV while still fitting
  // one continuous polynomial over the full mass range.
  for (int ib = binLo; ib <= binHi; ++ib) {
    savedErr.push_back(hBkg->GetBinError(ib));
    hBkg->SetBinError(ib, 1.0e30);
  }

  hBkg->Fit(pol, "RSQ0", "", fitLow, fitHigh);

  // Restore the real histogram bin errors after fitting
  for (int ib = binLo; ib <= binHi; ++ib) {
    hBkg->SetBinError(ib, savedErr[ib - binLo]);
  }

  pol->SetLineColor(kBlue + 2);
  pol->SetLineStyle(2);
  pol->SetLineWidth(4);

  return pol;
}

static void drawOnePanel(
  TH1F* hSig,
  TH1F* hBkg,
  TF1*  polFit,
  const std::string& mainTitle,
  const std::string& subTitle,
  const std::string& outPath,
  bool normalize,
  double xMin,
  double xMax,
  double srLow,
  double srHigh,
  double ratioYMin,
  double ratioYMax,
  bool bkgOnly = false
)
{
  TCanvas* c = new TCanvas(("c_" + sanitizeName(mainTitle) + "_" + sanitizeName(subTitle)).c_str(), "", 800, 800);

  TPad* p1 = nullptr;
  TPad* p2 = nullptr;

  if (bkgOnly){
    p1 = new TPad("p1", "p1", 0.0, 0.0, 1.0, 1.0);
    p1->SetBottomMargin(0.14);
  }
  else{
    p1 = new TPad("p1", "p1", 0.0, 0.30, 1.0, 1.0);
    p2 = new TPad("p2", "p2", 0.0, 0.00, 1.0, 0.30);

    p1->SetBottomMargin(0.02);

    p2->SetTopMargin(0.02);
    p2->SetBottomMargin(0.35);
    p2->SetLeftMargin(0.16);
    p2->SetRightMargin(0.05);
    p2->Draw();
  }

  p1->SetTopMargin(0.11);
  p1->SetLeftMargin(0.16);
  p1->SetRightMargin(0.05);
  p1->Draw();
  p1->cd();

  hSig->SetTitle("");
  hSig->GetXaxis()->SetLabelSize(0.0);
  hSig->GetYaxis()->SetTitle(normalize ? "Normalized Entries" : "Weighted Entries");
  hSig->GetYaxis()->SetTitleOffset(1.65);
  hSig->GetYaxis()->SetTitleSize(0.045);
  hSig->GetYaxis()->SetLabelSize(0.040);

// Calculating ymax for bkg only case and sig inclusion case
  double ymax = 0.0;
  
  if (bkgOnly){

    ymax = 1.75 * std::max(hBkg->GetMaximum(), polFit ? polFit->GetMaximum(xMin, xMax) : 0.0);

    hBkg->SetMaximum(ymax > 0.0 ? ymax : 1.0);
    hBkg->SetMinimum(0.0);

    hBkg->SetTitle("");
    hBkg->GetXaxis()->SetTitle("m_{BB} [GeV]");
    hBkg->GetXaxis()->SetTitleSize(0.045);
    hBkg->GetXaxis()->SetLabelSize(0.040);
    hBkg->GetXaxis()->SetTitleOffset(1.2);
    hBkg->GetYaxis()->SetTitle(normalize ? "Normalized Entries" : "Weighted Entries");
    hBkg->GetYaxis()->SetTitleOffset(1.7);
    hBkg->GetYaxis()->SetTitleSize(0.045);
    hBkg->GetYaxis()->SetLabelSize(0.040);
    hBkg->Draw("hist");
  }

  else{
    ymax = 1.20 * std::max(hSig->GetMaximum(), hBkg->GetMaximum());

    hSig->SetMaximum(ymax > 0.0 ? ymax : 1.0);
    hSig->SetMinimum(0.0);

    hSig->Draw("hist");
    hBkg->Draw("hist same");
  }

  // Blinded Higgs window
  //TBox* blindBox = new TBox(srLow, 0.0, srHigh, hSig->GetMaximum());
  //blindBox->SetFillColor(kGray);
  //blindBox->SetFillStyle(3004);
  //blindBox->SetLineColor(kGray + 2);
  //blindBox->Draw("same");

  if (!bkgOnly)
    hSig->Draw("hist same");

  hBkg->Draw("hist same");

  if (polFit) {
    polFit->Draw("same");
  }

  TLegend* leg = new TLegend(0.60, 0.72, 0.89, 0.86);
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextSize(0.040);
  if (!bkgOnly) leg->AddEntry(hSig, "Signal", "l");
  leg->AddEntry(hBkg, "Background", "l");
  if (polFit) leg->AddEntry(polFit,Form("%s bkg fit", polFit->GetTitle()),"l");
  leg->Draw();

  TLatex latex;
  latex.SetNDC();

  latex.SetTextFont(42);
  latex.SetTextSize(0.045);
  latex.SetTextAlign(22);
  latex.DrawLatex(0.50, 0.94, mainTitle.c_str());

  latex.SetTextAlign(13);
  latex.SetTextFont(72);
  latex.SetTextSize(0.055);
  latex.DrawLatex(0.20, 0.84, "#bf{#it{ATLAS}} Internal");

  latex.SetTextFont(42);
  latex.SetTextSize(0.035);
  latex.DrawLatex(0.20, 0.77, subTitle.c_str());

  // chi2/NDF calculation for bkg only
  if (bkgOnly && polFit){

    double chi2 = 0.0;
    int nBinsUsed = 0;

    int nPar = polFit->GetNpar();

    for (int ibin = 1; ibin <= hBkg->GetNbinsX(); ++ibin){

      double x = hBkg->GetBinCenter(ibin);

      if (x >= 100.0 && x <= 140.0) continue;

      double y    = hBkg->GetBinContent(ibin);
      double err  = hBkg->GetBinError(ibin);
      double yfit = polFit->Eval(x);

      if (err <= 0.0) continue;

      chi2 += std::pow((y-yfit)/ err, 2);
      nBinsUsed++;
    }

    int ndf = nBinsUsed - nPar;

    latex.SetTextFont(42);
    latex.SetTextSize(0.035);
    latex.SetTextAlign(13);

    if (ndf >0){
      double pval = TMath::Prob(chi2, ndf);
      latex.DrawLatex(0.62, 0.71, Form("#chi^{2}/ndf = %.2f", chi2/ndf));

      latex.DrawLatex(0.62, 0.66, Form("p-val = %.3f", pval));
    }
  }

  // Turn off ratio pannel if bkgOnly
  if (bkgOnly) {

  c->SaveAs(outPath.c_str());

  //delete blindBox;
  delete leg;
  delete p1;
  delete c;

  return;
  }

  p2->cd();

  TH1F* hRatio = dynamic_cast<TH1F*>(hSig->Clone(("hRatio_" + sanitizeName(mainTitle) + "_" + sanitizeName(subTitle)).c_str()));
  hRatio->SetDirectory(0);
  safeDivide(hRatio, hSig, hBkg);

  hRatio->SetTitle("");
  hRatio->GetYaxis()->SetTitle("S/B");
  hRatio->GetXaxis()->SetTitle("m_{CC} [GeV]");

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
  hRatio->GetYaxis()->SetRangeUser(ratioYMin, ratioYMax);
  hRatio->Draw("E1");

  TLine* line = new TLine(xMin, 1.0, xMax, 1.0);
  line->SetLineStyle(2);
  line->SetLineColor(kBlack);
  line->Draw("same");

  c->SaveAs(outPath.c_str());

  delete line;
  //delete blindBox;
  delete hRatio;
  delete leg;
  delete p1;
  delete p2;
  delete c;
}

static void runOneSample(
  const std::string& selectionKey,
  const std::string& selectionLabel,
  const std::string& sampleKey,
  const SampleConfig& cfg,
  bool normalize,
  const char* outdir,
  const std::string& polyOrder,
  bool bkgOnly = false
)
{
  const char* TREE_PATH  = "dataset/TestTree";
  const char* MBB_BRANCH = "mBB";
  const char* BDT_BRANCH = "BDT";
  const char* W_BRANCH   = "weight";

  const int SIG_ID = 0;
  const int BKG_ID = 1;

  const int NBINS = 26;//34;//26;
  const double XMIN = 70.0;
  const double XMAX = 200.0;
  const double SR_LOW = 100.0;
  const double SR_HIGH = 140.0;
  const double MBB_SCALE = 1000.0;

  const bool USE_WEIGHT = true;

  const double RATIO_YMIN = 0.0;
  const double RATIO_YMAX = 2.2;

  if (cfg.bdtCut <= -900.0) {
    std::cout << "[WARN] Skipping " << selectionKey << " / " << sampleKey
              << " because bdtCut is a placeholder: " << cfg.bdtCut << "\n";
    return;
  }

  TFile* f = TFile::Open(cfg.inFile.c_str());
  if (!f || f->IsZombie()) {
    std::cerr << "[ERROR] Cannot open " << cfg.inFile << "\n";
    if (f) f->Close();
    return;
  }

  TTree* t = dynamic_cast<TTree*>(f->Get(TREE_PATH));
  if (!t) {
    std::cerr << "[ERROR] Cannot find tree: " << TREE_PATH
              << " in " << cfg.inFile << "\n";
    f->Close();
    return;
  }

  std::cout << "[INFO] Running selection = " << selectionKey
            << ", sample = " << sampleKey << "\n";
  std::cout << "[INFO] File: " << cfg.inFile << "\n";
  std::cout << "[INFO] BDT cut: " << cfg.bdtCut << "\n";

  TString exprBase = (MBB_SCALE != 1.0)
    ? Form("(%s/%g)", MBB_BRANCH, MBB_SCALE)
    : Form("%s", MBB_BRANCH);

  const std::string hSigIncName = "hSigInc_" + sanitizeName(selectionKey) + "_" + sanitizeName(sampleKey);
  const std::string hBkgIncName = "hBkgInc_" + sanitizeName(selectionKey) + "_" + sanitizeName(sampleKey);
  const std::string hSigCutName = "hSigCut_" + sanitizeName(selectionKey) + "_" + sanitizeName(sampleKey);
  const std::string hBkgCutName = "hBkgCut_" + sanitizeName(selectionKey) + "_" + sanitizeName(sampleKey);

  TH1F* hSigInc = new TH1F(hSigIncName.c_str(), "", NBINS, XMIN, XMAX);
  TH1F* hBkgInc = new TH1F(hBkgIncName.c_str(), "", NBINS, XMIN, XMAX);
  TH1F* hSigCut = new TH1F(hSigCutName.c_str(), "", NBINS, XMIN, XMAX);
  TH1F* hBkgCut = new TH1F(hBkgCutName.c_str(), "", NBINS, XMIN, XMAX);

  hSigInc->Sumw2();
  hBkgInc->Sumw2();
  hSigCut->Sumw2();
  hBkgCut->Sumw2();

  auto makeSel = [&](int classID, bool withBDT) -> TString {
    TString cls = Form("(classID==%d)", classID);
    TString bdt = withBDT ? Form("(%s>%g)", BDT_BRANCH, cfg.bdtCut) : "1";
    TString cut = Form("(%s)&&(%s)", cls.Data(), bdt.Data());

    if (USE_WEIGHT && std::string(W_BRANCH).size() > 0) {
      return Form("(%s)*(%s)", W_BRANCH, cut.Data());
    }
    return cut;
  };

  t->Draw(Form("%s>>%s", exprBase.Data(), hSigIncName.c_str()), makeSel(SIG_ID, false), "goff");
  t->Draw(Form("%s>>%s", exprBase.Data(), hBkgIncName.c_str()), makeSel(BKG_ID, false), "goff");
  t->Draw(Form("%s>>%s", exprBase.Data(), hSigCutName.c_str()), makeSel(SIG_ID, true),  "goff");
  t->Draw(Form("%s>>%s", exprBase.Data(), hBkgCutName.c_str()), makeSel(BKG_ID, true),  "goff");

  hSigInc->SetDirectory(0);
  hBkgInc->SetDirectory(0);
  hSigCut->SetDirectory(0);
  hBkgCut->SetDirectory(0);

  double bkgIncIntegral = hBkgInc->Integral(0, hBkgInc->GetNbinsX()+1);
  double bkgCutIntegral = hBkgCut->Integral(0, hBkgCut->GetNbinsX()+1);

  TF1* fitInc = fitBackgroundPol(
    hBkgInc,
    "pol_inc_" + sanitizeName(selectionKey) + "_" + sanitizeName(sampleKey),
    polyOrder,
    XMIN,
    XMAX,
    SR_LOW,
    SR_HIGH
  );

  TF1* fitCut = fitBackgroundPol(
    hBkgCut,
    "pol_cut_" + sanitizeName(selectionKey) + "_" + sanitizeName(sampleKey),
    polyOrder,
    XMIN,
    XMAX,
    SR_LOW,
    SR_HIGH
  );

if (normalize) {

  // normalize histograms
  for (TH1F* h : {hSigInc, hBkgInc, hSigCut, hBkgCut}) {

    double I = h->Integral(0, h->GetNbinsX()+1);

    if (I > 0.0 && std::isfinite(I))
      h->Scale(1.0/I);
  }

  // scale polynomial coefficients
  if (bkgIncIntegral > 0.0) {

    for (int ip = 0; ip < fitInc->GetNpar(); ++ip) {

      fitInc->SetParameter(ip,fitInc->GetParameter(ip)/bkgIncIntegral);
    }
  }

  if (bkgCutIntegral > 0.0) {

    for (int ip = 0; ip < fitCut->GetNpar(); ++ip) {

      fitCut->SetParameter(ip, fitCut->GetParameter(ip)/bkgCutIntegral);
    }
  }
}

  for (TH1F* h : {hSigInc, hSigCut}) {
    h->SetLineColor(kRed - 9);
    h->SetLineWidth(3);
    h->SetFillStyle(0);
  }
  for (TH1F* h : {hBkgInc, hBkgCut}) {
    h->SetLineColor(kBlue - 9);
    h->SetLineWidth(3);
    h->SetFillStyle(0);
  }

  const std::string baseOut =
    std::string(outdir) + "/" +
    sanitizeName(sampleKey) + "_" +
    sanitizeName(selectionKey);

  drawOnePanel(
    hSigInc,
    hBkgInc,
    // nullptr if you don't want to include the pol fit curve
    nullptr,
    // fitInc if you want to include the pol fit curve
    //fitInc,
    cfg.title,
    "Inclusive",
    baseOut + "_inclusive_" + (normalize ? "norm" : "raw") + ".png",
    normalize,
    XMIN,
    XMAX,
    SR_LOW,
    SR_HIGH,
    RATIO_YMIN,
    RATIO_YMAX,
    bkgOnly
  );

  std::string postCutLabel = Form("BDT > %.3f", cfg.bdtCut);

  drawOnePanel(
    hSigCut,
    hBkgCut,
    // nullptr if you don't want to include the pol fit curve
    nullptr,
    // fitInc if you want to include the pol fit curve
    //fitCut,
    cfg.title,
    postCutLabel,
    baseOut + "_postBDT_" + (normalize ? "norm" : "raw") + ".png",
    normalize,
    XMIN,
    XMAX,
    SR_LOW,
    SR_HIGH,
    RATIO_YMIN,
    RATIO_YMAX,
    bkgOnly
  );

  delete fitInc;
  delete fitCut;

  delete hSigInc;
  delete hBkgInc;
  delete hSigCut;
  delete hBkgCut;

  f->Close();
}

void BDT_hist_poly(const char* yamlFile,
                   const char* selection = "",
                   const char* sample = "",
                   const char* polyOrder = "pol4",
                   bool normalize = true,
                   bool bkgOnly = false,
                   const char* outdir = "")
{
  gROOT->SetBatch(kTRUE);
  gStyle->SetOptStat(0);

  gSystem->mkdir(outdir, kTRUE);

  YAML::Node root;
  try {
    root = YAML::LoadFile(yamlFile);
  } catch (const std::exception& e) {
    std::cerr << "[ERROR] Failed to read YAML file: " << yamlFile << "\n"
              << "        " << e.what() << "\n";
    return;
  }

  const std::string selectionStr = selection ? selection : "";
  const std::string sampleStr    = sample ? sample : "";

  std::vector<std::string> allSelections = getSelectionKeys(root);
  if (allSelections.empty()) {
    std::cerr << "[ERROR] No selections found to run.\n";
    return;
  }

  std::vector<std::string> selectionsToRun;
  if (!selectionStr.empty()) {
    selectionsToRun.push_back(selectionStr);
  } else {
    selectionsToRun = allSelections;
  }

  std::vector<std::string> sampleOrder = getSampleOrder(root["sampleOrder"]);
  if (sampleOrder.empty()) {
    sampleOrder = {"Boosted50", "Boosted60", "Boosted70", "Boosted80", "Boosted0"};
  }

  std::vector<std::string> samplesToRun;
  if (!sampleStr.empty()) {
    samplesToRun.push_back(sampleStr);
  } else {
    samplesToRun = sampleOrder;
  }

  for (const std::string& sampName : samplesToRun) {
    for (const std::string& selKey : selectionsToRun) {
      SelectionConfig selCfg;
      try {
        selCfg = loadSelectionConfig(root, selKey);
      } catch (const std::exception& e) {
        std::cerr << "[ERROR] " << e.what() << "\n";
        continue;
      }

      bool foundSample = false;

      for (const auto& entry : selCfg.samples) {
        const std::string& sampleKey = entry.first;
        const SampleConfig& scfg = entry.second;

        if (sampleKey != sampName) continue;

        runOneSample(selKey, selCfg.label, sampleKey, scfg, normalize, outdir, polyOrder, bkgOnly);
        foundSample = true;
        break;
      }

      if (!foundSample) {
        std::cerr << "[WARN] Sample '" << sampName
                  << "' not found in selection '" << selKey << "'.\n";
      }
    }
  }

  std::cout << "[INFO] Done. Output dir: " << outdir << "\n";
}
