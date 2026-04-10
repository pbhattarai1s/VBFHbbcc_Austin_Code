#ifdef __CLING__
R__LOAD_LIBRARY(libyaml-cpp)
#endif

#include "/afs/cern.ch/user/a/amullins/PHYSICS/styles/AtlasUtils.C"
#include "/afs/cern.ch/user/a/amullins/PHYSICS/styles/AtlasStyle.C"
#include "/afs/cern.ch/user/a/amullins/PHYSICS/styles/AtlasLabels.C"

#include <TCanvas.h>
#include <TDirectory.h>
#include <TFile.h>
#include <TTree.h>
#include <TGraph.h>
#include <TLegend.h>
#include <TPad.h>
#include <TROOT.h>
#include <TH1D.h>
#include <TH1F.h>
#include <TString.h>
#include <TPaveText.h>
#include <TLine.h>
#include<TLatex.h>

#include <yaml-cpp/yaml.h>

#include <cmath>
#include <vector>
#include <string>
#include <stdexcept>
#include <iostream>
#include <algorithm>

struct ModelConfig{
  TString path;
  TString titleLabel;
  TString legendLabel;
  TString histName;
  TString outputPlot;
  int color = -1;
};

struct ApplyConfig{
  std::vector<ModelConfig> models;
};

struct CurveData {
  TH1D* hSig = nullptr;
  TH1D* hBkg = nullptr;
  TGraph* graph = nullptr;
  double rejectionArea = -1.0;
  double rocAUC = -1.0;
};

double integrateCurve(const std::vector<double>& x, const std::vector<double>& y) {
 if (x.size() < 2 || y.size() < 2 || x.size() != y.size()) return 0.0;

 double area = 0.0;
 for (size_t i = 1; i < x.size(); ++i) {
   area += 0.5 * (y[i] + y[i-1]) * std::fabs(x[i] - x[i-1]);
 }
 return area;
}

TString getRequiredString(const YAML::Node& node, const char* key){
  if (!node[key]){
    throw std::runtime_error(std::string("Missing required YAML key: ") +key);
  }
  return TString(node[key].as<std::string>());
}

ApplyConfig loadConfig(const char* yamlFile){
  YAML::Node cfg = YAML::LoadFile(yamlFile);

  ApplyConfig out;

  if (!cfg["models"] || !cfg["models"].IsSequence() || cfg["models"].size() == 0){
    throw std::runtime_error("YAML must contain non-empty 'models' list.");
  }

  for (const auto& m: cfg["models"]){
    ModelConfig model;
    model.path = getRequiredString(m, "path");
    model.titleLabel = getRequiredString(m, "title_label");
    model.legendLabel = getRequiredString(m, "legend_label");
    model.histName = getRequiredString(m, "hist_name");
    model.outputPlot = getRequiredString(m, "output_plot");
    model.color = m["color"] ? m["color"].as<int>() : -1;
    out.models.push_back(model);
  }
  return out;
}

TString buildWeightedCut(const TString& weightBranch, int classID){
    return Form("%s*(classID==%d)", weightBranch.Data(), classID);
}

TH1D* makeHist(TTree* tree, const TString& histName, const TString& branch, int nBins, double xMin, double xMax, const TString& cut){
  TObject* old = gROOT->FindObject(histName);
  if (old) delete old;

  tree->Draw(Form("%s>>%s(%d, %f, %f)", branch.Data(), histName.Data(), nBins, xMin, xMax), cut.Data(), "goff");

  TH1D* h = (TH1D*)gDirectory->Get(histName.Data());
  if (!h) {
    std::cerr << "ERROR: histogram " << histName << std::endl;
    return nullptr;
  }
  TH1D* hClone = (TH1D*)h->Clone(Form("%s_clone", histName.Data()));
  hClone->SetDirectory(nullptr);
  return hClone;
}

CurveData buildCurve(TH1D* hSig, TH1D* hBkg, int color, int lineStyle, double minSigEff, double minBkgEff){
  CurveData out;
  out.hSig = hSig;
  out.hBkg = hBkg;

  if (!hSig || !hBkg) return out;

  const int nX = hSig-> GetNbinsX();

  std::vector<double> sigCum(nX + 2, 0.0);
  std::vector<double> bkgCum(nX + 2, 0.0);

  double runningSig = 0.0;
  double runningBkg = 0.0;

  for (int i = nX +1; i >= 0; --i){
    runningSig += hSig->GetBinContent(i);
    runningBkg += hBkg->GetBinContent(i);
    sigCum[i] = runningSig;
    bkgCum[i] = runningBkg;
  }

  const double sigTot = sigCum[0];
  const double bkgTot = bkgCum[0];

  //std::cout << "sigTot = " << sigTot << ", bkgTot = " << bkgTot << std::endl;

  if (sigTot <= 0.0 || bkgTot <= 0.0) return out;

  std::vector<double> xRej, yRej;
  std::vector<double> xROC, yROC;

  xRej.reserve(nX + 3);
  yRej.reserve(nX + 3);
  xROC.reserve(nX + 3);
  yROC.reserve(nX + 3);

  xRej.push_back(1.0);
  yRej.push_back(1.0);

  xROC.push_back(1.0);
  yROC.push_back(1.0);

  for (int i = 1; i <= nX + 1; ++i){
    const double sigEff = sigCum[i] / sigTot;
    const double bkgEff = bkgCum[i] / bkgTot;

    if (sigEff < minSigEff) break;

    xROC.push_back(bkgEff);
    yROC.push_back(sigEff);

    if (bkgEff < minBkgEff) continue;

    xRej.push_back(sigEff);
    yRej.push_back(1.0 / bkgEff);
  }

  xROC.push_back(0.0);
  yROC.push_back(0.0);

  out.rejectionArea = integrateCurve(xRej, yRej);
  out.rocAUC = integrateCurve(xROC, yROC);

  out.graph = new TGraph((int)xRej.size(), xRej.data(), yRej.data());
  out.graph->SetLineColor(color);
  out.graph->SetLineWidth(2);
  out.graph->SetLineStyle(lineStyle);

  return out;
}

TH1F* sampleGraph(const TGraph* g, const TString& name, int nBins = 100){
  TH1F* h = new TH1F(name, "", nBins, 0.0, 1.0);
  h->SetDirectory(nullptr);

  for (int i = 1; i <= nBins; ++i){
    const double x = h->GetXaxis()->GetBinCenter(i);
    h->SetBinContent(i, g->Eval(x));
  }
  
  return h;
}

void drawSingleModel(const ModelConfig& model, const TString& bdtBranch, const TString& weightBranch, int sigClassID, int bkgClassID, int nBinsROC, 
                     double xMin, double xMax, double topYMin, double topYMax, double ratioYMin, double ratioYMax, const TString& ATLASlabel,
                     const TString& regionLabel, const std::vector<TString>& treePaths, const std::vector<TString>& treeTags,
                     double minSigEff, double minBkgEff, int defaultColor){
                      
  const int nTreeTypes = (int)treePaths.size();
  const int color = (model.color < 0 ? defaultColor : model.color);

  TFile* file = TFile::Open(model.path, "READ");
  if (!file || file->IsZombie()) {
    std::cerr << "ERROR: cannot open file: " << model.path << std::endl;
    if (file){
      file->Close();
      delete file;
    }
    return;
  }

  std::vector<TTree*> trees(nTreeTypes, nullptr);
  std::vector<CurveData> curves(nTreeTypes);

  for (int t = 0; t < nTreeTypes; ++t){
    trees[t] = dynamic_cast<TTree*>(file->Get(treePaths[t].Data()));
    if (!trees[t]) {
      std::cerr << "ERROR: cannot find " << treePaths[t] << " in " << model.path << std::endl;
      continue;
  }

    const TString cutSig = buildWeightedCut(weightBranch, sigClassID);
    const TString cutBkg = buildWeightedCut(weightBranch, bkgClassID);

    //std::cout << "\n=== DEBUG: " << model.legendLabel << " [" << treeTags[t] << "] ===" << std::endl;
    //std::cout << "File: " << model.path << std::endl;
    //std::cout << "Tree path: " << treePaths[t] << std::endl;
    //std::cout << "Entries total      = " << trees[t]->GetEntries() << std::endl;
    //std::cout << "Entries classID==0 = " << trees[t]->GetEntries("classID==0") << std::endl;
    //std::cout << "Entries classID==1 = " << trees[t]->GetEntries("classID==1") << std::endl;
    //std::cout << "classID min/max    = " << trees[t]->GetMinimum("classID") << " / " << trees[t]->GetMaximum("classID") << std::endl;
    //std::cout << "cutSig = " << cutSig << std::endl;
    //std::cout << "cutBkg = " << cutBkg << std::endl;

    const TString hSigName = Form("%s_sig_%s", model.histName.Data(), treeTags[t].Data());
    const TString hBkgName = Form("%s_bkg_%s", model.histName.Data(), treeTags[t].Data());

    TH1D* hSig = makeHist(trees[t], hSigName, bdtBranch, nBinsROC, xMin, xMax, cutSig);
    TH1D* hBkg = makeHist(trees[t], hBkgName, bdtBranch, nBinsROC, xMin, xMax, cutBkg);
    if (!hSig || !hBkg) {
    std::cerr << "ERROR: missing histogram(s) for "
              << model.legendLabel << " [" << treeTags[t] << "]" << std::endl;
    delete hSig;
    delete hBkg;
    continue;
    }

    //std::cout << "hSig integral = " << hSig->Integral(0, hSig->GetNbinsX()+1) << std::endl;
    //std::cout << "hBkg integral = " << hBkg->Integral(0, hBkg->GetNbinsX()+1) << std::endl;

    curves[t] = buildCurve(hSig, hBkg, color, (t == 0 ? 1 : 2), minSigEff, minBkgEff);

    if (!curves[t].graph) {
    std::cerr << "WARNING: failed to build curve for "
              << model.legendLabel << " [" << treeTags[t] << "]" << std::endl;
      continue;
    }
  }

  TString canvasName = Form("c_%s", model.histName.Data());
  TString pad1Name   = Form("pad1_%s", model.histName.Data());
  TString pad2Name   = Form("pad2_%s", model.histName.Data());
  TString axName     = Form("ax_%s", model.histName.Data());
  TString frameName  = Form("ratioFrame_%s", model.histName.Data());

  TCanvas* c = new TCanvas(canvasName.Data(), "ROC comparison", 50, 50, 700, 750);
  TPad *pad1 = new TPad(pad1Name.Data(), pad1Name.Data(), 0, 0.29, 1, 1.00);
  pad1->SetBottomMargin(0.02);
  pad1->SetLogy();
  pad1->SetGridx();
  pad1->SetGridy();
  pad1->Draw();
  pad1->cd();

  TH1D *ax = new TH1D(axName.Data(), "ax", 100, 0., 1.0);
  ax->SetDirectory(nullptr);
  ax->SetMinimum(topYMin);
  ax->SetMaximum(topYMax);
  ax->GetYaxis()->SetTitle("Background rejection");
  ax->GetXaxis()->SetTitle("Signal efficiency");
  ax->GetXaxis()->SetNdivisions(505);
  ax->GetXaxis()->SetLabelSize(0);
  ax->Draw();

  for (int t = 0; t < nTreeTypes; ++t) {
    if (!curves[t].graph) continue;
    curves[t].graph->Draw("L SAME");
  }

  pad1->SetTopMargin(0.12);
  TLatex sampleTitle;
  sampleTitle.SetNDC();
  sampleTitle.SetTextFont(42);
  sampleTitle.SetTextSize(0.045);
  sampleTitle.SetTextAlign(22); // centered
  sampleTitle.DrawLatex(0.55, 0.93, model.titleLabel.Data());

  TLegend *leg = new TLegend(0.48, 0.55, 0.83, 0.78);
  leg->SetFillColor(0);
  leg->SetShadowColor(0);
  leg->SetBorderSize(0);
  leg->SetTextSize(0.032);
  leg->SetFillStyle(0);
  leg->SetTextFont(42);
  leg->AddEntry(curves[0].graph, Form("[Test] TMVA ROC AUC  = %.3f", curves[0].rocAUC), "l");
  leg->AddEntry(curves[1].graph, Form("[Train] TMVA ROC AUC = %.3f", curves[1].rocAUC), "l");

  //TPaveText* stats = new TPaveText(0.41, 0.48, 0.88, 0.60, "NDC");
  //stats->SetFillColor(0);
  //stats->SetFillStyle(0);
  //stats->SetBorderSize(0);
  //stats->SetTextAlign(12);
  //stats->SetTextFont(42);
  //stats->SetTextSize(0.030);

  //stats->AddText(Form("[Test] TMVA ROC AUC  = %.3f", curves[0].rocAUC));
  //stats->AddText(Form("[Train] TMVA ROC AUC = %.3f", curves[1].rocAUC));
  //stats->AddText(Form("Test S_{w} = %.1f", curves[0].hSig ? curves[0].hSig->Integral(0, curves[0].hSig->GetNbinsX()+1) : 0.0));
  //stats->AddText(Form("Test B_{w} = %.1f", curves[0].hBkg ? curves[0].hBkg->Integral(0, curves[0].hBkg->GetNbinsX()+1) : 0.0));
  //stats->Draw();

  //leg->AddEntry(curves[t].graph, Form("%s [%s]", model.legendLabel.Data(), treeTags[t].Data()), "l");
  leg->Draw();

  ATLASLabel(0.20,0.80,ATLASlabel.Data());
  myText(0.20,0.75,1,regionLabel.Data());

  c->cd();

  TPad *pad2 = new TPad(pad2Name.Data(), pad2Name.Data(), 0, 0.00, 1, 0.28);
  pad2->SetTopMargin(0.03);
  pad2->SetBottomMargin(0.30);
  pad2->SetGridx();
  pad2->SetGridy();
  pad2->Draw();
  pad2->cd();

  TH1F* hTest  = nullptr;
  TH1F* hTrain = nullptr;
  TH1F* hRatio = nullptr;

  double ratioMax = ratioYMax;
  double ratioMin = ratioYMin;

  if (nTreeTypes >= 2 && curves[0].graph && curves[1].graph) {
    hTest  = sampleGraph(curves[0].graph,  Form("hTest_%s",  model.histName.Data()));
    hTrain = sampleGraph(curves[1].graph, Form("hTrain_%s", model.histName.Data()));
    hRatio = (TH1F*)hTrain->Clone(Form("hRatio_%s", model.histName.Data()));
    hRatio->SetDirectory(nullptr); 
    hRatio->Divide(hTest);

    double ymaxRatio = 1.0;
    double yminRatio = 1.0;

    for (int i = 1; i <= hRatio->GetNbinsX(); ++i){
      double y = hRatio->GetBinContent(i);
      if (y <= 0.0) continue;
      if (y > ymaxRatio) ymaxRatio = y;
      if (y < yminRatio) yminRatio = y;
    }

    double maxDev = std::max(ymaxRatio - 1.0, 1.0 - yminRatio);
    ratioMax = 1.0 + 1.2 * maxDev;
    ratioMin = std::max(0.5, 1.0 - 1.2 * maxDev);
  }

  else{
    std::cerr << "WARNING: Train/Test ratio could not be drawn for " << model.legendLabel << std::endl;
  }

  TH1F *frame = new TH1F(frameName.Data(), "", 100, 0.0, 1.0);
  frame->SetDirectory(nullptr);
  frame->SetMaximum(ratioMax);
  frame->SetMinimum(ratioMin);
  frame->GetYaxis()->SetLabelSize(0.10);
  frame->GetXaxis()->SetLabelSize(0.10);
  frame->GetXaxis()->SetTitleSize(0.10);
  frame->GetYaxis()->SetTitleSize(0.10);
  frame->GetYaxis()->SetTitleOffset(0.7);
  frame->GetYaxis()->SetNdivisions(505);
  frame->GetXaxis()->SetLabelOffset(0.005);
  frame->GetXaxis()->SetTitle("Signal efficiency");
  frame->GetYaxis()->SetTitle("Train/Test");
  frame->Draw("hist");

  TLine *line1 = new TLine(0.0, 1.0, 1.0, 1.0);
  line1->SetLineColor(kBlack);
  line1->SetLineStyle(2);
  line1->SetLineWidth(2);
  line1->Draw("SAME");

  hRatio->SetLineColor(color);
  hRatio->SetLineWidth(2);
  hRatio->Draw("hist SAME");

  c->SaveAs(model.outputPlot.Data());

  delete hTest;
  delete hTrain;
  delete hRatio;
  delete line1;
  delete frame;

  for (int t = 0; t < nTreeTypes; ++t){
    delete curves[t].graph;
    delete curves[t].hSig;
    delete curves[t].hBkg;
  }

  file->Close();
  delete file;
  delete c;
}

void multiROCdrawer(const char* yamlFile){
  SetAtlasStyle();

  if (!yamlFile || std::string(yamlFile).empty()) {
    std::cerr << "ERROR: please provide a YAML config file path.\n";
    return;
  }

  const TString bdtBranch = "BDT";
  const TString weightBranch = "eventWeight";

  const int sigClassID = 0;
  const int bkgClassID = 1;

  const int nBinsROC = 100;
  const double xMin = -1.0;
  const double xMax =  1.0;

  const double topYMin = 1.0;
  const double topYMax = 1e4;
  const double ratioYMin = 0.0;
  const double ratioYMax = 2.0;

  const TString ATLASlabel = "Internal";
  const TString regionLabel = "BB";

  const std::vector<TString> treePaths = {"dataset/TestTree", "dataset/TrainTree"};
  const std::vector<TString> treeTags  = {"Test", "Train"};

  const double minSigEff = 1e-6;
  const double minBkgEff = 1e-6;

  const std::vector<int> defaultColors = {
    kBlue + 1, kRed + 1, kGreen + 2, kMagenta + 1,
    kOrange + 7, kCyan + 2, kViolet + 1, kBlack
    };

  ApplyConfig cfg;
  try {
    cfg = loadConfig(yamlFile);
  } 
  catch (const std::exception& e) {
    std::cerr << "ERROR loading YAML config: " << e.what() << std::endl;
    return;
  }

  for (size_t k = 0; k < cfg.models.size(); ++k) {
    drawSingleModel(cfg.models[k],
                    bdtBranch,
                    weightBranch,
                    sigClassID,
                    bkgClassID,
                    nBinsROC,
                    xMin,
                    xMax,
                    topYMin,
                    topYMax,
                    ratioYMin,
                    ratioYMax,
                    ATLASlabel,
                    regionLabel,
                    treePaths,
                    treeTags,
                    minSigEff,
                    minBkgEff,
                    defaultColors[k % defaultColors.size()]);
  }
}