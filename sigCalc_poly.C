
#ifdef __CLING__
R__LOAD_LIBRARY(libyaml-cpp)
#endif

#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TF1.h>
#include <TGraph.h>
#include <TCanvas.h>
#include <TPaveText.h>
#include <TString.h>
#include <TLatex.h>
#include <TSystem.h>
#include <TStyle.h>
#include <TError.h>
#include <TFitResult.h>

#include <yaml-cpp/yaml.h>

#include <iostream>
#include <fstream>
#include <cmath>
#include <string>
#include <vector>
#include <set>
#include <limits>
#include <stdexcept>

#include <sstream>
#include <algorithm>

// =============================================================
// Config
// =============================================================

struct SigScanConfig {
    std::string inFile    = "";
    std::string treePath  = "dataset/TestTree";
    std::string mBBBranch = "mBB";
    std::string bdtBranch = "BDT";
    std::string weightVar = "eventWeight";

    double yieldCorr = 2.0;
    int    sigID     = 0;
    int    bkgID     = 1;

    // Fit range (both sidebands + SR)
    double fitLow  =  70000.0;
    double fitHigh = 200000.0;

    // Signal region
    double srLow  = 100000.0;
    double srHigh = 140000.0;

    // BDT scan
    int    nSteps  = 100;
    double bdtMin  = -1.0;
    double bdtMax  =  1.0;

    // Polynomial order
    int polyOrder = 4;

    // Number of histogram bins over [fitLow, fitHigh]
    int nBins = 26;

    std::string modelLabel = "Model";
    std::string outBase    = "sig_vs_bdt";
};

struct SigScanResult {
    double S_pre   = 0.0;
    double B_pre   = 0.0;
    double Z_pre   = 0.0;
    double S_post  = 0.0;
    double B_post  = 0.0;
    double Z_post  = 0.0;
    double bestCut = -999.0;
    bool   ok      = false;
};

// =============================================================
// YAML helpers
// =============================================================

template <typename T>
static void AssignIfPresent(const YAML::Node& node, const char* key, T& target)
{
    if (node && node[key]) target = node[key].as<T>();
}

static void ApplyNodeToConfig(const YAML::Node& node, SigScanConfig& cfg)
{
    if (!node) return;
    AssignIfPresent(node, "inFile",     cfg.inFile);
    AssignIfPresent(node, "treePath",   cfg.treePath);
    AssignIfPresent(node, "mBBBranch",  cfg.mBBBranch);
    AssignIfPresent(node, "bdtBranch",  cfg.bdtBranch);
    AssignIfPresent(node, "weightVar",  cfg.weightVar);
    AssignIfPresent(node, "yieldCorr",  cfg.yieldCorr);
    AssignIfPresent(node, "sigID",      cfg.sigID);
    AssignIfPresent(node, "bkgID",      cfg.bkgID);
    AssignIfPresent(node, "fitLow",     cfg.fitLow);
    AssignIfPresent(node, "fitHigh",    cfg.fitHigh);
    AssignIfPresent(node, "srLow",      cfg.srLow);
    AssignIfPresent(node, "srHigh",     cfg.srHigh);
    AssignIfPresent(node, "nSteps",     cfg.nSteps);
    AssignIfPresent(node, "bdtMin",     cfg.bdtMin);
    AssignIfPresent(node, "bdtMax",     cfg.bdtMax);
    AssignIfPresent(node, "polyOrder",  cfg.polyOrder);
    AssignIfPresent(node, "nBins",      cfg.nBins);
    AssignIfPresent(node, "modelLabel", cfg.modelLabel);
    AssignIfPresent(node, "outBase",    cfg.outBase);
}

static SigScanConfig BuildMergedConfig(const YAML::Node& defaultNode,
                                        const YAML::Node& cfgNode)
{
    SigScanConfig cfg;
    ApplyNodeToConfig(defaultNode, cfg);
    ApplyNodeToConfig(cfgNode, cfg);
    return cfg;
}

static SigScanConfig LoadConfig(const char* yamlFile, const char* configName)
{
    YAML::Node root = YAML::LoadFile(yamlFile);

    if (!root["configs"])
    {
        SigScanConfig cfg;
        ApplyNodeToConfig(root, cfg);
        return cfg;
    }

    YAML::Node configs     = root["configs"];
    YAML::Node defaultNode = configs["default"];

    std::string cfgName = (configName ? std::string(configName) : "");

    if (cfgName.empty() || cfgName == "default")
    {
        if (!defaultNode)
            throw std::runtime_error("No configName provided and no default config found.");
        SigScanConfig cfg;
        ApplyNodeToConfig(defaultNode, cfg);
        return cfg;
    }

    if (!configs[cfgName])
        throw std::runtime_error("Config '" + cfgName + "' not found in " + yamlFile);

    return BuildMergedConfig(defaultNode, configs[cfgName]);
}

// =============================================================
// Misc helpers
// =============================================================

static TString SanitizeName(const std::string& s)
{
    TString out = s.c_str();
    for (const char* ch : {"/","\\","."," ","-",":","(",")","[","]","{","}",","})
        out.ReplaceAll(ch, "_");
    return out;
}

static void EnsureDir(const std::string& path)
{
    TString dir = gSystem->DirName(path.c_str());
    if (dir.Length() > 0 && dir != ".")
        gSystem->mkdir(dir, kTRUE);
}

static void DrawATLASInternal(double x, double y, double size = 0.045)
{
    TLatex l1; l1.SetNDC(); l1.SetTextFont(72); l1.SetTextSize(size);
    l1.DrawLatex(x, y, "ATLAS");
    TLatex l2; l2.SetNDC(); l2.SetTextFont(42); l2.SetTextSize(size);
    l2.DrawLatex(x + 0.13, y, "Internal");
}

static void WriteVector(std::ostream& os,
                        const std::string& name,
                        const std::vector<double>& v)
{
    os << name << " = {";
    for (size_t i = 0; i < v.size(); ++i) {
        os << v[i];
        if (i + 1 < v.size()) os << ", ";
    }
    os << "};\n";
}

static bool EndsWith(const std::string& s, const std::string& suffix)
{
    return s.size() >= suffix.size() &&
           s.compare(s.size() - suffix.size(), suffix.size(), suffix) == 0;
}

static std::string StripRegionSuffix(const std::string& key)
{
    static const std::vector<std::string> regionSuffixes = {
        "_ptJJ_L200", "_ptJJ_L250",
        "_ptBB_G200", "_ptBB_G250", "_ptBB_G300", "_ptBB_G450",
        "_ptBB_200_450", "_ptBB_250_450",
        "_ptJJ_G200", "_ptJJ_G250", "_ptJJ_G300", "_ptJJ_G450",
        "_ptJJ_200_450", "_ptJJ_250_450"
    };
    for (const auto& suf : regionSuffixes)
        if (EndsWith(key, suf))
            return key.substr(0, key.size() - suf.size());
    return "";
}

// =============================================================
// Core: fill histograms, fit sidebands, compute Z bin-by-bin
// =============================================================

static void FillHistos(TTree* t,
                       TH1D* hSig, TH1D* hBkg,
                       const SigScanConfig& cfg,
                       const std::string& extraCut = "")
{
    hSig->Reset(); hBkg->Reset();

    auto makeCut = [&](int classID) {
        std::string cut = cfg.weightVar +
                          " * (classID==" + std::to_string(classID);
        if (!extraCut.empty()) cut += " && " + extraCut;
        cut += ")";
        return cut;
    };

    int oldLevel = gErrorIgnoreLevel;
    gErrorIgnoreLevel = kError;

    t->Draw(Form("%s>>hSig", cfg.mBBBranch.c_str()),
            makeCut(cfg.sigID).c_str(), "goff");
    t->Draw(Form("%s>>hBkg", cfg.mBBBranch.c_str()),
            makeCut(cfg.bkgID).c_str(), "goff");

    gErrorIgnoreLevel = oldLevel;

    hSig->Scale(cfg.yieldCorr);
    hBkg->Scale(cfg.yieldCorr);
}

static int CountUsableSidebandBins(TH1D* h, const SigScanConfig& cfg)
{
    int n = 0;

    for (int ib = 1; ib <= h->GetNbinsX(); ++ib) {
        double x = h->GetBinCenter(ib);

        if (x >= cfg.srLow && x <= cfg.srHigh)
            continue;

        double y   = h->GetBinContent(ib);
        double err = h->GetBinError(ib);

        if (y > 0.0 && err > 0.0 && std::isfinite(y) && std::isfinite(err))
            n++;
    }

    return n;
}

// Fit pol<order> to both sidebands simultaneously by blinding the SR
static TF1* FitSidebands(TH1D* hBkg, const SigScanConfig& cfg,
                          const std::string& name = "polyBkg")
{
    TF1* poly = new TF1(name.c_str(),
                        Form("pol%d", cfg.polyOrder),
                        cfg.fitLow, cfg.fitHigh);

    int binLo = hBkg->FindBin(cfg.srLow  + 1e-6);
    int binHi = hBkg->FindBin(cfg.srHigh - 1e-6);

    // Blind SR: inflate errors so those bins are ignored in chi2
    std::vector<double> savedErr(binHi - binLo + 1);
    for (int ib = binLo; ib <= binHi; ++ib) {
        savedErr[ib - binLo] = hBkg->GetBinError(ib);
        hBkg->SetBinError(ib, 1e06);
    }

    hBkg->Fit(poly, "RSQ0", "", cfg.fitLow, cfg.fitHigh);

    // Restore
    for (int ib = binLo; ib <= binHi; ++ib)
        hBkg->SetBinError(ib, savedErr[ib - binLo]);

    return poly;
}

// B_i is taken from the polynomial integral over each bin.
static double CalcZBinByBin(TH1D* hSig, TH1D* hBkg, TF1* poly,
                              const SigScanConfig& cfg,
                              double& S_tot, double& B_tot)
{
    S_tot = 0.0; B_tot = 0.0;
    double Z_sq = 0.0;

    int binLo = hSig->FindBin(cfg.srLow  + 1e-6);
    int binHi = hSig->FindBin(cfg.srHigh - 1e-6);

    for (int ib = binLo; ib <= binHi; ++ib) {
        double S_i = hSig->GetBinContent(ib);
        double B_i = poly->Integral(hBkg->GetBinLowEdge(ib),
                                    hBkg->GetBinLowEdge(ib + 1))/(hBkg->GetBinWidth(ib));
        if (B_i <= 0.0) continue;

        double Z_i = std::sqrt(2 * ((S_i + B_i) * std::log(1 + S_i / B_i) - S_i));
        Z_sq  += Z_i * Z_i;
        S_tot += S_i;
        B_tot += B_i;
    }
    double Z_total = std::sqrt(Z_sq);
    return Z_total;
}

// =============================================================
// Main scan
// =============================================================

static SigScanResult RunSigScan(const SigScanConfig& cfg, bool makePlot = true)
{
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);

    SigScanResult result;

    if (cfg.inFile.empty()) {
        std::cerr << "[ERROR] Empty inFile.\n";
        return result;
    }

    TFile* f = TFile::Open(cfg.inFile.c_str());
    if (!f || f->IsZombie()) {
        std::cerr << "[ERROR] Cannot open: " << cfg.inFile << "\n";
        return result;
    }

    TTree* t = dynamic_cast<TTree*>(f->Get(cfg.treePath.c_str()));
    if (!t) {
        std::cerr << "[ERROR] Tree not found: " << cfg.treePath << "\n";
        f->Close();
        return result;
    }

    std::cout << "[INFO] Opened " << cfg.inFile
              << "  tree=" << cfg.treePath << "\n";

    TH1D* hSig = new TH1D("hSig", ";m_{BB};Events",
                           cfg.nBins, cfg.fitLow, cfg.fitHigh);
    TH1D* hBkg = new TH1D("hBkg", ";m_{BB};Events",
                           cfg.nBins, cfg.fitLow, cfg.fitHigh);
    hSig->Sumw2();
    hBkg->Sumw2();

    // ----------------------------------------------------------
    // Pre-BDT
    // ----------------------------------------------------------
    FillHistos(t, hSig, hBkg, cfg);
    TF1* polyPre = FitSidebands(hBkg, cfg, "polyPre");

    double S_pre, B_pre;
    double Z_pre = CalcZBinByBin(hSig, hBkg, polyPre, cfg, S_pre, B_pre);

    result.S_pre = S_pre;
    result.B_pre = B_pre;
    result.Z_pre = Z_pre;

    std::cout << "\n===== PRE-BDT =====\n"
              << "  S        = " << S_pre << "\n"
              << "  B (fit)  = " << B_pre << "\n"
              << "  Z (quad) = " << Z_pre << "\n"
              << "==================\n";

    delete polyPre;

    // ----------------------------------------------------------
    // BDT scan
    // ----------------------------------------------------------
    int    nPoints = std::max(cfg.nSteps, 1);
    double step    = (nPoints > 1) ? (cfg.bdtMax - cfg.bdtMin) / (nPoints - 1)
                                   : 0.0;

    TString safeName = SanitizeName(cfg.outBase);
    TGraph* gZ = new TGraph();
    gZ->SetName(Form("gZ_%s", safeName.Data()));

    double bestZ   = -1.0;
    double bestCut = cfg.bdtMin;
    double bestS   = 0.0;
    double bestB   = 0.0;

    for (int i = 0; i < nPoints; ++i)
    {
        double cut = cfg.bdtMin + i * step;
        std::string bdtCut = cfg.bdtBranch + ">" + std::to_string(cut);

        FillHistos(t, hSig, hBkg, cfg, bdtCut);

        int nUsableSB = CountUsableSidebandBins(hBkg, cfg);

        if (nUsableSB < 2* (cfg.polyOrder + 1)) {
            std::cerr << "[WARN] Skipping cut "
                      << cut
                      << ": only "
                      << nUsableSB
                      << " usable sideband bins for pol"
                      << cfg.polyOrder
                      << "\n";

            gZ->SetPoint(i, cut, 0.0);
            continue;
        }

        TF1* poly = FitSidebands(hBkg, cfg,
                                  Form("poly_step%d", i));

        double S_i, B_i;
        double Z_i = CalcZBinByBin(hSig, hBkg, poly, cfg, S_i, B_i);

        gZ->SetPoint(i, cut, Z_i);

        if (S_i >= 1.0 && Z_i > bestZ) {
            bestZ   = Z_i;
            bestCut = cut;
            bestS   = S_i;
            bestB   = B_i;
        }

        delete poly;
    }

    if (bestZ < 0.0) bestZ = 0.0;

    result.S_post  = bestS;
    result.B_post  = bestB;
    result.Z_post  = bestZ;
    result.bestCut = bestCut;
    result.ok      = true;

    std::cout << "\n===== POST-BDT =====\n"
              << "  Best cut = " << bestCut << "\n"
              << "  S        = " << bestS   << "\n"
              << "  B (fit)  = " << bestB   << "\n"
              << "  Z (quad) = " << bestZ   << "\n"
              << "===================\n";

    // ----------------------------------------------------------
    // Plot Z vs BDT cut
    // ----------------------------------------------------------
    if (makePlot)
    {
        TCanvas* c = new TCanvas(Form("c_%s", safeName.Data()),
                                  "Z vs BDT cut", 1000, 800);

        c->SetLeftMargin(0.15);
        gZ->SetTitle(";BDT cut;Z = #sqrt{#sum 2((S_{i}+B_{i})ln(1+S_{i}/B_{i})-S_{i})}");
        gZ->SetLineColor(kBlue);
        gZ->SetLineWidth(2);
        gZ->SetMaximum(bestZ > 0.0 ? bestZ * 1.2 : 1.0);
        gZ->Draw("AL");
        gPad->Update();
        gZ->GetXaxis()->SetLimits(cfg.bdtMin, cfg.bdtMax);
        gZ->GetYaxis()->SetTitleOffset(1.8);
        gZ->GetYaxis()->SetTitleSize(0.035);
        gZ->GetYaxis()->SetLabelSize(0.04);

        DrawATLASInternal(0.2, 0.85);

        TPaveText* title = new TPaveText(0.18, 0.92, 0.82, 0.97, "NDC");
        title->SetFillStyle(0); title->SetBorderSize(0);
        title->SetTextAlign(22); title->SetTextFont(42);
        title->SetTextSize(0.040);
        title->AddText(cfg.modelLabel.c_str());
        title->Draw();

        TLatex polLeg;
        polLeg.SetNDC();
        polLeg.SetTextFont(42);
        polLeg.SetTextSize(0.03);
        polLeg.SetTextAlign(12);
        polLeg.DrawLatex(0.2, 0.82, Form("Bkg Estimation: pol%d", cfg.polyOrder));

        TPaveText* stats = new TPaveText(0.2, 0.68, 0.41, 0.78, "NDC");
        stats->SetFillColor(0); stats->SetFillStyle(1001);
        stats->SetBorderSize(1); stats->SetTextAlign(12);
        stats->SetTextSize(0.025);
        stats->AddText(Form("Best BDT cut: > %.3f", bestCut));
        stats->AddText(Form("Best Z: %.4f",          bestZ));
        stats->AddText(Form("S = %.3f,  B = %.0f",   bestS, bestB));
        stats->Draw();

        std::string outPng = cfg.outBase + ".png";
        EnsureDir(outPng);
        c->SaveAs(outPng.c_str());
        std::cout << "[OK] Wrote: " << outPng << "\n";
    }

    delete hSig; delete hBkg; delete gZ;
    f->Close();
    return result;
}

// =============================================================
// Yield list writers
// =============================================================

static const std::vector<std::string> kRegions = {
    "ptJJ_L200", "ptJJ_L250",
    "ptBB_G200", "ptBB_G250", "ptBB_G300", "ptBB_G450",
    "ptBB_200_450", "ptBB_250_450",
    "ptJJ_G200", "ptJJ_G250", "ptJJ_G300", "ptJJ_G450",
    "ptJJ_200_450", "ptJJ_250_450"
};

static std::vector<std::string> ParseRegions(const char* regions)
{
    if (!regions || std::string(regions).empty())
        return kRegions;
    std::vector<std::string> out;
    std::stringstream ss(regions);
    std::string item;
    while (std::getline(ss, item, ',')) {
        item.erase(remove_if(item.begin(), item.end(), ::isspace), item.end());
        if (!item.empty()) out.push_back(item);
    }
return out;
}

void sigCalcLists(const char* yamlFile     = "configs/Rxx_sigcalc.yaml",
                  const char* samplePrefix = "Resolved77_ABD",
                  bool        makePlots    = false,
                  const char* outTxt       = "",
                  const char* regions      = "",
                  int polyOrder = -1)
{
    std::vector<double> sigPre, sigPost, bkgPre, bkgPost;
    std::vector<std::string> regionsToRun = ParseRegions(regions);

    for (const auto& region : regionsToRun)
    {
        std::string cfgName = std::string(samplePrefix) + "_" + region;
        std::cout << "\n[Running] " << cfgName << "\n";

        try {
            SigScanConfig  cfg = LoadConfig(yamlFile, cfgName.c_str());
            if (polyOrder >= 0) cfg.polyOrder = polyOrder;

            SigScanResult  res = RunSigScan(cfg, makePlots);

            if (!res.ok) throw std::runtime_error("scan returned not-ok");

            sigPre .push_back(res.S_pre);
            sigPost.push_back(res.S_post);
            bkgPre .push_back(res.B_pre);
            bkgPost.push_back(res.B_post);

        } catch (const std::exception& e) {
            std::cerr << "[WARN] " << cfgName << ": " << e.what() << "\n";
            const double nan = std::numeric_limits<double>::quiet_NaN();
            sigPre .push_back(nan); sigPost.push_back(nan);
            bkgPre .push_back(nan); bkgPost.push_back(nan);
        }
    }

    int outPolyOrder = (polyOrder >= 0) ? polyOrder : 4;

    std::string outputFile = (outTxt && std::string(outTxt).size() > 0)
        ? std::string(outTxt)
        : "yields/" + std::string(samplePrefix) + Form("_yield_lists_pol%d.txt", outPolyOrder);

    EnsureDir(outputFile);
    std::ofstream fout(outputFile);
    if (!fout.is_open()) {
        std::cerr << "[ERROR] Cannot open: " << outputFile << "\n";
        return;
    }

    fout << "Sample: " << samplePrefix << "\n\n";
    fout << "Region order:\n";
    for (size_t i = 0; i < regionsToRun.size(); ++i)
        fout << "  " << i << " -> " << regionsToRun[i] << "\n";
    fout << "Polynomial order: " << outPolyOrder << "\n";
    fout << "\n";

    WriteVector(fout, "signal_pre",  sigPre);
    WriteVector(fout, "signal_post", sigPost);
    WriteVector(fout, "bkg_pre",     bkgPre);
    WriteVector(fout, "bkg_post",    bkgPost);

    fout.close();
    std::cout << "\n[OK] Wrote: " << outputFile << "\n";
}

void sigCalcListsAll(const char* yamlFile  = "configs/Rxx_sigcalc.yaml",
                     bool        makePlots = false,
                     const char* outDir    = "",
                     const char* regions = "",
                     int polyOrder = -1)
{
    YAML::Node root;
    try { root = YAML::LoadFile(yamlFile); }
    catch (const std::exception& e) {
        std::cerr << "[ERROR] " << e.what() << "\n"; return;
    }

    if (!root["configs"]) {
        std::cerr << "[ERROR] No 'configs' block in " << yamlFile << "\n";
        return;
    }

    std::set<std::string> prefixes;
    for (YAML::const_iterator it = root["configs"].begin();
         it != root["configs"].end(); ++it)
    {
        std::string key = it->first.as<std::string>();
        if (key == "default") continue;
        std::string prefix = StripRegionSuffix(key);
        if (!prefix.empty()) prefixes.insert(prefix);
    }

    if (prefixes.empty()) {
        std::cerr << "[ERROR] No matching sample prefixes found.\n"; return;
    }

    std::cout << "\nFound " << prefixes.size() << " sample(s):\n";
    for (const auto& p : prefixes) std::cout << "  " << p << "\n";
    std::cout << "\n";

    std::string dir = (outDir && std::string(outDir).size() > 0)
                      ? std::string(outDir) : "";
    if (!dir.empty() && dir.back() != '/') dir += "/";

    for (const auto& prefix : prefixes)
    {
        std::string outFile = dir.empty() ? "" : dir + prefix + Form("_yield_lists_pol%d.txt", polyOrder >= 0 ? polyOrder : 4);

        std::cout << "\n===== " << prefix << " =====\n";
        sigCalcLists(yamlFile, prefix.c_str(), makePlots,
                     outFile.empty() ? "" : outFile.c_str(),
                     regions, polyOrder);
    }
}

// =============================================================
// Top-level entry point (run all or one config, make plots)
// =============================================================

void sigCalc_poly(const char* yamlFile    = "configs/Rxx_sigcalc.yaml",
                  const char* configName  = "",
                  int polyOrder = -1)
{
    YAML::Node root;
    try { root = YAML::LoadFile(yamlFile); }
    catch (const std::exception& e) {
        std::cerr << "[ERROR] " << e.what() << "\n"; return;
    }

    std::string cfgName = (configName ? std::string(configName) : "");

    // Single named config
    if (!cfgName.empty())
    {
        try {
            SigScanConfig cfg = LoadConfig(yamlFile, cfgName.c_str());
            if (polyOrder >= 0) cfg.polyOrder = polyOrder;
            std::cout << "[INFO] Using pol" << cfg.polyOrder << "\n";
            cfg.outBase += Form("_pol%d", cfg.polyOrder);
            RunSigScan(cfg, true);
        } catch (const std::exception& e) {
            std::cerr << "[ERROR] " << e.what() << "\n";
        }
        return;
    }

    // No 'configs' block — treat whole file as one config
    if (!root["configs"])
    {
        try {
            SigScanConfig cfg;
            ApplyNodeToConfig(root, cfg);
            if (polyOrder >= 0) cfg.polyOrder = polyOrder;
            std::cout << "[INFO] Using pol" << cfg.polyOrder << "\n";
            cfg.outBase += Form("_pol%d", cfg.polyOrder);
            RunSigScan(cfg, true);
        } catch (const std::exception& e) {
            std::cerr << "[ERROR] " << e.what() << "\n";
        }
        return;
    }

    // Run all configs in the file
    for (YAML::const_iterator it = root["configs"].begin();
         it != root["configs"].end(); ++it)
    {
        std::string key = it->first.as<std::string>();
        if (key == "default") continue;

        try {
            SigScanConfig cfg = LoadConfig(yamlFile, key.c_str());
            if (polyOrder >= 0) cfg.polyOrder = polyOrder;
            std::cout << "\n[Running] " << key << " (pol" << cfg.polyOrder << ")\n";
            cfg.outBase += Form("_pol%d", cfg.polyOrder);
            RunSigScan(cfg, true);
        } catch (const std::exception& e) {
            std::cerr << "[ERROR] config '" << key << "': " << e.what() << "\n";
        }
    }
}