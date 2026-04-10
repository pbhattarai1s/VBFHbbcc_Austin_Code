// SigScan_yaml.C
// Usage:
//   Run all configs in YAML:
//     root -l -q 'SigScan_yaml.C("sigscan_config.yaml")'
//
//   Run one config only:
//     root -l -q 'SigScan_yaml.C("sigscan_config.yaml","Resolved77_ABD_ptJJ_250_450")'

#ifdef __CLING__
R__LOAD_LIBRARY(libyaml-cpp)
#endif

#include <TFile.h>
#include <TTree.h>
#include <TMath.h>
#include <TGraph.h>
#include <TCanvas.h>
#include <TPaveText.h>
#include <TString.h>
#include <TLatex.h>
#include <TSystem.h>
#include <TAxis.h>
#include <TPad.h>
#include <TStyle.h>

#include <yaml-cpp/yaml.h>

#include <iostream>
#include <cmath>
#include <string>
#include <stdexcept>

double getWeightedYield(TTree* t, const std::string& expr)
{
    t->Draw("1", expr.c_str(), "goff");
    Long64_t n = t->GetSelectedRows();
    Double_t* w = t->GetW();

    double sumW = 0.0;
    for (Long64_t i = 0; i < n; ++i) sumW += w[i];
    return sumW;
}

struct SigScanConfig {
    std::string inFile     = "";
    std::string treePath   = "dataset/TestTree";
    std::string mBBBranch  = "mBB";
    std::string bdtBranch  = "BDT";
    std::string weightVar  = "eventWeight";

    double yieldCorr = 2.0;
    int    sigID     = 0;
    int    bkgID     = 1;

    double lowBin    = 100000.0;
    double midBin    = 140000.0;
    double highBin   = 200000.0;

    int    nSteps    = 100;
    double bdtMin    = -1.0;
    double bdtMax    =  1.0;

    std::string modelLabel = "Model";
    std::string outBase    = "sig_vs_bdt";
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

static void EnsureOutputDir(const std::string& outBase)
{
    TString outPng = Form("%s.png", outBase.c_str());
    TString outDir = gSystem->DirName(outPng);
    if (outDir.Length() > 0 && outDir != ".") {
        gSystem->mkdir(outDir, kTRUE);
    }
}

static SigScanConfig BuildConfigFromNode(const YAML::Node& cfgNode)
{
    SigScanConfig cfg;
    AssignIfPresent(cfgNode, "inFile",     cfg.inFile);
    AssignIfPresent(cfgNode, "treePath",   cfg.treePath);
    AssignIfPresent(cfgNode, "mBBBranch",  cfg.mBBBranch);
    AssignIfPresent(cfgNode, "bdtBranch",  cfg.bdtBranch);
    AssignIfPresent(cfgNode, "weightVar",  cfg.weightVar);
    AssignIfPresent(cfgNode, "yieldCorr",  cfg.yieldCorr);
    AssignIfPresent(cfgNode, "sigID",      cfg.sigID);
    AssignIfPresent(cfgNode, "bkgID",      cfg.bkgID);
    AssignIfPresent(cfgNode, "lowBin",     cfg.lowBin);
    AssignIfPresent(cfgNode, "midBin",     cfg.midBin);
    AssignIfPresent(cfgNode, "highBin",    cfg.highBin);
    AssignIfPresent(cfgNode, "nSteps",     cfg.nSteps);
    AssignIfPresent(cfgNode, "bdtMin",     cfg.bdtMin);
    AssignIfPresent(cfgNode, "bdtMax",     cfg.bdtMax);
    AssignIfPresent(cfgNode, "modelLabel", cfg.modelLabel);
    AssignIfPresent(cfgNode, "outBase",    cfg.outBase);
    return cfg;
}

static SigScanConfig LoadConfig(const char* yamlFile, const char* configName)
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

static void DrawATLASInternal(double x, double y, double textSize = 0.045)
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
    lat2.DrawLatex(x + 0.13, y, "Internal");
}

static void RunOneSigScan(const SigScanConfig& cfg)
{
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);

    if (cfg.inFile.empty()) {
        std::cerr << "[ERROR] Empty inFile in config.\n";
        return;
    }

    TFile* f = TFile::Open(cfg.inFile.c_str());
    if (!f || f->IsZombie()) {
        std::cerr << "[ERROR] Cannot find file: " << cfg.inFile << "\n";
        return;
    } else {
        std::cout << "[INFO] Successfully found input file, opening: " << cfg.inFile << "\n";
    }

    TTree* t = dynamic_cast<TTree*>(f->Get(cfg.treePath.c_str()));
    if (!t) {
        std::cerr << "[ERROR] Tree not found: " << cfg.treePath << "\n";
        f->Close();
        return;
    } else {
        std::cout << "[INFO] Successfully found tree " << cfg.treePath << "\n";
    }

    const double step = (cfg.bdtMax - cfg.bdtMin) / (cfg.nSteps - 1);

    TString safeName = SanitizeName(cfg.outBase);
    TGraph* gSigVsBDT = new TGraph();
    gSigVsBDT->SetName(Form("gSigVsBDT_%s", safeName.Data()));

    double bestZ   = -1.0;
    double bestCut = -999.0;
    double bestS   = 0.0;
    double bestB   = 0.0;

    for (int i = 0; i < cfg.nSteps; ++i) {
        double cut = cfg.bdtMin + i * step;

        std::string signal_BDT_scan =
            "(" + cfg.mBBBranch + ">=" + std::to_string(cfg.lowBin) +
            " && " + cfg.mBBBranch + "<=" + std::to_string(cfg.midBin) +
            " && " + cfg.bdtBranch + ">" + std::to_string(cut) +
            ")";

        std::string bkg_BDT_scan =
            "(" + cfg.mBBBranch + ">=" + std::to_string(cfg.midBin) +
            " && " + cfg.mBBBranch + "<=" + std::to_string(cfg.highBin) +
            " && " + cfg.bdtBranch + ">" + std::to_string(cut) +
            ")";

        std::string sigExp_BDT_scan =
            std::to_string(cfg.yieldCorr) + "*" + cfg.weightVar + "*(" +
            signal_BDT_scan + " && classID==" + std::to_string(cfg.sigID) + ")";

        std::string bkgExp_BDT_scan =
            std::to_string(cfg.yieldCorr) + "*" + cfg.weightVar + "*(" +
            bkg_BDT_scan + " && classID==" + std::to_string(cfg.bkgID) + ")";

        double S_scan = getWeightedYield(t, sigExp_BDT_scan);
        double B_scan = getWeightedYield(t, bkgExp_BDT_scan);

        double Z_scan = 0.0;
        if (B_scan > 0.0) Z_scan = S_scan / std::sqrt(B_scan);

        gSigVsBDT->SetPoint(i, cut, Z_scan);

        if (Z_scan > bestZ) {
            bestZ   = Z_scan;
            bestCut = cut;
            bestS   = S_scan;
            bestB   = B_scan;
        }
    }

    std::cout << "\n========== BDT SCAN RESULT ==========\n";
    std::cout << "Best cut: BDT > " << bestCut << "\n";
    std::cout << "S at best cut = " << bestS << "\n";
    std::cout << "B at best cut = " << bestB << "\n";
    std::cout << "Best S/sqrt(B) = " << bestZ << "\n";
    std::cout << "=====================================\n";

    TCanvas* c_scan = new TCanvas(Form("c_scan_%s", safeName.Data()),
                                  "S/sqrt(B) vs BDT cut", 1000, 800);

    gSigVsBDT->SetTitle(";BDT cut;S/#sqrt{B}");
    gSigVsBDT->SetLineColor(kBlue);
    gSigVsBDT->SetLineWidth(2);
    gSigVsBDT->SetMaximum(bestZ > 0.0 ? bestZ * 1.2 : 1.0);
    gSigVsBDT->Draw("AL");
    gPad->Update();
    gSigVsBDT->GetXaxis()->SetLimits(cfg.bdtMin, cfg.bdtMax);

    DrawATLASInternal(0.14, 0.85, 0.045);

    c_scan->cd();

    TPaveText* titleBox = new TPaveText(0.18, 0.92, 0.82, 0.97, "NDC");
    titleBox->SetFillStyle(0);
    titleBox->SetBorderSize(0);
    titleBox->SetTextAlign(22);
    titleBox->SetTextFont(42);
    titleBox->SetTextSize(0.040);
    titleBox->AddText(cfg.modelLabel.c_str());
    titleBox->Draw();

    gPad->cd();

    TPaveText* statsBox = new TPaveText(0.14, 0.7, 0.45, 0.82, "NDC");
    statsBox->SetFillColor(0);
    statsBox->SetFillStyle(1001);
    statsBox->SetBorderSize(1);
    statsBox->SetTextAlign(12);
    statsBox->SetTextSize(0.03);

    statsBox->AddText(Form("Best BDT cut: > %.3f", bestCut));
    statsBox->AddText(Form("Best S/#sqrt{B}: %.4f", bestZ));
    statsBox->AddText(Form("S = %.3f, B = %.3f", bestS, bestB));
    statsBox->Draw();

    EnsureOutputDir(cfg.outBase);
    TString outPng = Form("%s.png", cfg.outBase.c_str());
    c_scan->SaveAs(outPng);

    std::cout << "[OK] Wrote: " << outPng << "\n";

    f->Close();
}

void sigCalc(const char* yamlFile = "sigscan_config.yaml",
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

    if (!configNameStr.empty()) {
        try {
            SigScanConfig cfg = LoadConfig(yamlFile, configNameStr.c_str());
            RunOneSigScan(cfg);
        } catch (const std::exception& e) {
            std::cerr << "ERROR loading config '" << configNameStr << "': "
                      << e.what() << std::endl;
        }
        return;
    }

    if (!root["configs"]) {
        try {
            SigScanConfig cfg = BuildConfigFromNode(root);
            RunOneSigScan(cfg);
        } catch (const std::exception& e) {
            std::cerr << "ERROR loading top-level config: " << e.what() << std::endl;
        }
        return;
    }

    for (YAML::const_iterator it = root["configs"].begin(); it != root["configs"].end(); ++it) {
        std::string key = it->first.as<std::string>();
        if (key == "default") continue;

        try {
            SigScanConfig cfg = LoadConfig(yamlFile, key.c_str());
            std::cout << "Running config: " << key << std::endl;
            RunOneSigScan(cfg);
        } catch (const std::exception& e) {
            std::cerr << "ERROR in config '" << key << "': " << e.what() << std::endl;
        }
    }
}