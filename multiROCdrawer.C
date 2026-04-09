#ifdef _CLING_
R_LOAD_LIBRARY(libyaml-cpp)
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

#include <yaml-cpp/yaml.h>

#include <cmath>
#include <vector>
#include <string>
#include <stdexcept>
#include <iostream>

struct ModelConfig{
  TString path;
  TString selection;
  TString legendLabel;
  TString histName;
  TString outputPlot;
  int color = -1;
}

struct ApplyConfig{
  std::vector<ModelConfig> models;
}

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
    model.selection = m["selection"] ? TString(m["selection"].as<std>::string()) : "1";
    model.legendLabel = getRequiredString(m, "legend_label");
    model.histName = getRequiredString(m, "hist_name");
    model.outputPlot = getRequiredString(m, "output_plot");
    model.color = m["color"] ? m["color"].as<int>() : -1;
    out.models.push_back(model);
  }
  return out;
}

TString buildWeightCut(const TString& weightBranch, int classID, const TString& extraCut){
  if (extraCut.IsNull() || extraCut == "" || extraCut == "1"){
    return Form("%s*(classID==%d)", weightBranch.Data(), classID);
  }
  
  return Form("%s((classID==%d) && (%s))", weightBranch.Data(), classID, extraCut.Data());
}

TH1D* makeHist(TTree* tree, const TString& histName, const TString& branch, int nBins, double xMin, double xMax, const TString& selection){
  TObjet* old = gROOT->FindObject(histName);
  if (old) delete old;

  TH1D* h = new TH1D(histName, "", nBins, xMin, xMax);
  h->Sumw2();
  h->SetDirectory(nullptr);

  tree->Draw(Form("%s>>%s", branch.Data(), histName.Data()), selection.Data(), "goff");
  return h;
}

CurveData buildCurve(TH1D* hSig, TH1D* hBkg, int color, int lineStyle, double minSigEff, double minBkgEff){
  CurveData out;
  out.hSig = hSig;
  out.hBkg = hBkg;

  if (!hSig || !hBkg) return out;

  const int nX = hSig-> GetNBinsX();

  std::vector<double> sigCum(nx + 2, 0.0);
  std::vector<double> bkgCum(nx + 2, 0.0);

  double runningSig = 0.0;
  double runningBkg = 0.0;

  for (int i = nX +1; i >= 0; --i){
    runningSig += hSig->GetBinContent(i);
    runningBkg += hBkg->GetBinContent(i);
    sigCum[i] = runningSig;
    bkgCum[i] = runningBkg;
  }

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

  for (int i = 1, i <= nX + 1; ++i){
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
  out.rocAUC = integrate(xROC, yROC);

  out.graph = new TGraph((int)xRej.size(), xRej.Data(, yRej.Data()));
  out.graph->SetLineColor(color);
  out.graph->SetLineWidth(2);
  out.graph->SetLineStyle(lineStyle);

  return out;
}

TH1F* sampleGraph(const TGraph* g, const TString& name, int nBins = 100){
  TH1F* h = new TH1F(name, "", nBins, 0.0, 1.0);
  h->SetDirectory(nullptr);

  for (int i = 1; i <= nBins, ++i){
    const double x = h->GetXaxis()->GetBinCenter(i);
    h->SetBinContent(i, g->Eval(x));
  }
  
  return h;
}

void multiROCdrawer() {
 SetAtlasStyle();


 const int nBinsROC = 100;
 const double xMin = -1.0;
 const double xMax =  1.0;


 TString cutBkg = "weight*(classID==1)";
 TString cutSig = "weight*(classID==0)";


 const int nCases = samples.size();
 if (nCases != 8) {
   std::cout << "Warning: configured " << nCases << " cases (expected 8)." << std::endl;
 }


 const int nTreeTypes = 2;
 std::vector<TString> treePaths = {"dataset/TestTree", "dataset/TrainTree"};
 std::vector<TString> treeTags = {"Test", "Train"};


 std::vector<TFile*>files(nCases, nullptr);
 std::vector<std::vector<TTree*>>trees(nCases, std::vector<TTree*>(nTreeTypes, nullptr));
 std::vector<std::vector<TH1D*>>hSig(nCases, std::vector<TH1D*>(nTreeTypes, nullptr));
 std::vector<std::vector<TH1D*>>hBkg(nCases, std::vector<TH1D*>(nTreeTypes, nullptr));
 std::vector<std::vector<TGraph*>>graphs(nCases, std::vector<TGraph*>(nTreeTypes, nullptr));
 std::vector<std::vector<double>>aucDisplayed(nCases, std::vector<double>(nTreeTypes, -1.0));
 std::vector<std::vector<double>>aucStandard(nCases, std::vector<double>(nTreeTypes, -1.0));


 // -----------------------------
 // Build ROC curves
 // -----------------------------
 for (int k = 0; k < nCases; ++k) {
   files[k] = TFile::Open(samples[k], "READ");
   if (!files[k] || files[k]->IsZombie()) {
     std::cerr << "ERROR: cannot open file: " << samples[k] << std::endl;
     continue;
   }


   for(int t=0; t<nTreeTypes; ++t){
     trees[k][t] = (TTree*)files[k]->Get(treePaths[t]);


     if (!trees[k][t]) {
       std::cerr << "ERROR: cannot find " << treePaths[t] << " in " << samples[k] << std::endl;
       continue;
   }


   TString hSigName = Form("MVA_CUT_sig_%d_%d", k, t);
   TString hBkgName = Form("MVA_CUT_bkg_%d_%d", k, t);


   trees[k][t]->Draw(Form("BDT>>%s(%d,%f,%f)", hSigName.Data(), nBinsROC, xMin, xMax), cutSig.Data(), "goff");
   trees[k][t]->Draw(Form("BDT>>%s(%d,%f,%f)", hBkgName.Data(), nBinsROC, xMin, xMax), cutBkg.Data(), "goff");


   hSig[k][t] = (TH1D*)gDirectory->Get(hSigName);
   hBkg[k][t] = (TH1D*)gDirectory->Get(hBkgName);
   if (!hSig[k][t] || !hBkg[k][t]) {
     std::cerr << "ERROR: missing histograms for case " << k << ", tree " << treeTags[t] << std::endl;
     continue;
   }


   const int nX = hSig[k][t]->GetNbinsX();
   double sigTot = hSig[k][t]->Integral(0, nX+1);
   double bkgTot = hBkg[k][t]->Integral(0, nX+1);


   if (sigTot <= 0 || bkgTot <= 0) {
     std::cerr << "WARNING: zero integral for case " << k << ", tree " << treeTags[t] << std::endl;
     continue;
   }


   std::vector<double> vx, vy;
   vx.reserve(nX + 2);
   vy.reserve(nX + 2);


   // Explicit endpoints for a cleaner numerical integral
   vx.push_back(1.0);
   vy.push_back(1.0);


   const double minSigEff = 1e-6;   // tune if needed
   const double minBkgEff = 1e-6;   // avoid huge rejection spikes
   for (int i = 1; i <= nX; ++i) {
     double sigEff = hSig[k][t]->Integral(i, nX+1) / sigTot;
     double bkgEff = hBkg[k][t]->Integral(i, nX+1) / bkgTot;
     double bkgRej = (bkgEff > 0.0) ? 1 / bkgEff : 1e6;
     // Once sigEff gets this small, stop adding points entirely
     if (sigEff < minSigEff) break;


     // Skip pathological zero-background points
     if (bkgEff < minBkgEff) continue;


     vx.push_back(sigEff);   // current plot: x = signal efficiency
     vy.push_back(bkgRej);   // current plot: y = background efficiency
   }


   // Area under the curve as currently drawn
   aucDisplayed[k][t] = integrateCurve(vx, vy);


   // For swapped-axis ROC curves, standard ROC AUC is ~ 1 - displayed area
   aucStandard[k][t] = 1.0 - aucDisplayed[k][t];


   std::cout << labels[k] << " [" << treeTags[t] << "]" << std::endl;
   std::cout << "  Displayed AUC  (x = sig eff, y = bkg eff): " << aucDisplayed[k][t] << std::endl;
   std::cout << "  Standard ROC AUC (TPR vs FPR):             " << aucStandard[k][t] << std::endl;


   graphs[k][t] = new TGraph((int)vx.size(), vx.data(), vy.data());
   graphs[k][t]->SetLineColor(colors[k % colors.size()]);
   graphs[k][t]->SetLineWidth(2);


   // Test = solid, Tree = dashed
   if (t == 0) graphs[k][t]->SetLineStyle(1);
   if (t == 1) graphs[k][t]->SetLineStyle(2);
   }
 }


 // -----------------------------
 // Canvas + top pad (ROC)
 // -----------------------------
 TCanvas* c = new TCanvas("c","ROC comparison",50,50,700,750);


 TPad *pad1 = new TPad("pad1","pad1",0,0.29,1,1.00);
 pad1->SetBottomMargin(0.02);
 pad1->SetLogy();
 pad1->SetGridx();
 pad1->SetGridy();
 pad1->Draw();
 pad1->cd();


 TH1D *ax = new TH1D("ax","ax",100,0.,1.0);
 ax->SetMinimum(1);
 ax->SetMaximum(1e4);
 ax->GetYaxis()->SetTitle("Background rejection");
 ax->GetXaxis()->SetTitle("Signal efficiency");
 ax->GetXaxis()->SetNdivisions(505);
 ax->GetXaxis()->SetLabelSize(0);
 ax->Draw();




 // Model legend
 TLegend *leg = new TLegend(0.30, 0.6, 0.88, 0.85);
 leg->SetFillColor(0);
 leg->SetShadowColor(0);
 leg->SetBorderSize(0);
 leg->SetTextSize(0.032);
 leg->SetFillStyle(0);
 leg->SetTextFont(42);


 for (int k = 0; k < nCases; ++k) {
   for (int t=0; t < nTreeTypes; ++t){
     if (!graphs[k][t]) continue;
     graphs[k][t]->Draw("L SAME");
     leg->AddEntry(graphs[k][t], Form("%s [%s]", labels[k].Data(), treeTags[t].Data()), "l");
   }
 }
 leg->Draw();


 ATLASLabel(0.20,0.89,"Internal");
 myText(0.20,0.84,1,"BB");


 // -----------------------------
 // Bottom pad (ratio to default)
 // ratio = case / default
 // -----------------------------
 c->cd();
 TPad *pad2 = new TPad("pad2","pad2",0,0.00,1,0.28);
 pad2->SetTopMargin(0.03);
 pad2->SetBottomMargin(0.30);
 pad2->SetGridx();
 pad2->SetGridy();
 pad2->Draw();
 pad2->cd();


 const int nRatioBins = 2000;
 TH1F *hBase = new TH1F("hBase","",nRatioBins,0,1);


 // baseline curve sampled onto histogram
 if (!graphs[0][0]) {
   std::cerr << "ERROR: baseline graph (case 0, Test) is null; cannot make ratio pad." << std::endl;
 } else {
   for (int i = 1; i <= hBase->GetNbinsX(); ++i) {
     double x = hBase->GetXaxis()->GetBinCenter(i);
     hBase->SetBinContent(i, graphs[0][0]->Eval(x));
   }


   TH1F *frame = (TH1F*)hBase->Clone("ratioFrame");
   frame->Reset();
   frame->SetMaximum(2);
   frame->SetMinimum(0);
   frame->GetYaxis()->SetLabelSize(0.10);
   frame->GetXaxis()->SetLabelSize(0.10);
   frame->GetXaxis()->SetTitleSize(0.10);
   frame->GetYaxis()->SetTitleSize(0.10);
   frame->GetYaxis()->SetTitleOffset(0.7);
   frame->GetYaxis()->SetNdivisions(505);
   frame->GetXaxis()->SetLabelOffset(0.005);
   frame->GetXaxis()->SetTitle("Signal efficiency");
   //frame->GetYaxis()->SetTitle("Grad/Ada");
   //frame->GetYaxis()->SetTitle("cuts/1b pTBBG450");
   frame->GetYaxis()->SetTitle("Train/Test");
   frame->Draw("hist");


   // Draw ratio for each case
   for (int k=0; k < nCases; ++k){
     for (int t = 0; t < nTreeTypes; ++t) {
       if (!graphs[k][t]) continue;


       TH1F *hCase = (TH1F*)hBase->Clone(Form("hCase_%d_%d",k, t));
       hCase->Reset();


       for (int i = 1; i <= hCase->GetNbinsX(); ++i) {
         double x = hCase->GetXaxis()->GetBinCenter(i);
         hCase->SetBinContent(i, graphs[k][t]->Eval(x));
       }


       hCase->Divide(hBase); // case/default
       hCase->SetLineColor(colors[k % colors.size()]);
       hCase->SetLineWidth(2);
       if (t == 0) hCase->SetLineStyle(1);
       if (t == 1) hCase->SetLineStyle(2);
       hCase->Draw("hist SAME");
     }
   }
 }

 // cleanup files
 for (int k = 0; k < nCases; ++k) {
   if (files[k]) {
     files[k]->Close();
     delete files[k];
   }
 }
}
