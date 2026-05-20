// sigCalc.C
//
// Examples:
//
// 1) Run all configs in YAML and make plots
//    root -l -q 'sigCalc.C("configs/Rxx_sigcalc.yaml")'
//
// 2) Run one config only and make one plot
//    root -l -q 'sigCalc.C("configs/Rxx_sigcalc.yaml","Resolved77_ABD_pTJJ_200_450")'
//
// 3) Build 4 yield lists for one sample and write them to a .txt file
//    root -l
//    .L sigCalc.C+
//    sigCalcLists("configs/Rxx_sigcalc.yaml","Resolved77_ABD",false)
//
// 4) Build 4 yield lists for all samples found in the YAML
//    root -l
//    .L sigCalc.C+
//    sigCalcListsAll("configs/Rxx_sigcalc.yaml",false)
//
// 5) Same as above, but save all txt files into one directory
//    root -l
//    .L sigCalc.C+
//    sigCalcListsAll("configs/Rxx_sigcalc.yaml",false,"YieldLists")
//
// Notes:
// - "pre"  = no BDT cut applied
// - "post" = yield after the BEST BDT cut found by the scan
// - If your YAML has a `default:` block, this code inherits from it
//   and then applies the specific config overrides.
// - Works for both Resolved and Boosted configs as long as the YAML keys
//   follow the pattern:
//       <samplePrefix>_<region>
//   where <region> is one of the 12 region suffixes below.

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
#include <TError.h>

#include <yaml-cpp/yaml.h>

#include <iostream>
#include <fstream>
#include <cmath>
#include <string>
#include <vector>
#include <set>
#include <limits>
#include <stdexcept>

// ---------------------------------------------------------
// Helpers
// ---------------------------------------------------------

double getWeightedYield(TTree* t,
                        const std::string& weightExpr,
                        const std::string& cutExpr,
                        const std::string& label = "")
{
    int oldErrorLevel = gErrorIgnoreLevel;
    gErrorIgnoreLevel = kError;  // suppress ROOT warnings from empty selections

    t->Draw(weightExpr.c_str(), cutExpr.c_str(), "goff");

    gErrorIgnoreLevel = oldErrorLevel;

    Long64_t n = t->GetSelectedRows();
    Double_t* v = t->GetV1();

    if (n <= 0 || !v) return 0.0;

    double sumW = 0.0;
    int nBad = 0;

    for (Long64_t i = 0; i < n; ++i) {
        if (!std::isfinite(v[i])) {
            ++nBad;
            continue;
        }
        sumW += v[i];
    }

    if (nBad > 0) {
        std::cerr << "[WARN] Found " << nBad
                  << " non-finite weights in selection";
        if (!label.empty()) std::cerr << " (" << label << ")";
        std::cerr << ". They were skipped.\n";
    }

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

struct SigScanResult {
    double S_pre   = 0.0;
    double S_post  = 0.0;
    double B_pre   = 0.0;
    double B_post  = 0.0;
    double Z_pre   = 0.0;
    double Z_post  = 0.0;
    double bestCut = -999.0;
    bool ok        = false;
};

template <typename T>
static void AssignIfPresent(const YAML::Node& node, const char* key, T& target)
{
    if (node && node[key]) target = node[key].as<T>();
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

static void EnsureParentDir(const std::string& outPath)
{
    TString outDir = gSystem->DirName(outPath.c_str());
    if (outDir.Length() > 0 && outDir != ".") {
        gSystem->mkdir(outDir, kTRUE);
    }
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
    AssignIfPresent(node, "lowBin",     cfg.lowBin);
    AssignIfPresent(node, "midBin",     cfg.midBin);
    AssignIfPresent(node, "highBin",    cfg.highBin);
    AssignIfPresent(node, "nSteps",     cfg.nSteps);
    AssignIfPresent(node, "bdtMin",     cfg.bdtMin);
    AssignIfPresent(node, "bdtMax",     cfg.bdtMax);
    AssignIfPresent(node, "modelLabel", cfg.modelLabel);
    AssignIfPresent(node, "outBase",    cfg.outBase);
}

static SigScanConfig BuildConfigFromNode(const YAML::Node& cfgNode)
{
    SigScanConfig cfg;
    ApplyNodeToConfig(cfgNode, cfg);
    return cfg;
}

static SigScanConfig BuildMergedConfig(const YAML::Node& defaultNode, const YAML::Node& cfgNode)
{
    SigScanConfig cfg;
    ApplyNodeToConfig(defaultNode, cfg);
    ApplyNodeToConfig(cfgNode, cfg);
    return cfg;
}

static SigScanConfig LoadConfig(const char* yamlFile, const char* configName)
{
    YAML::Node root = YAML::LoadFile(yamlFile);

    if (root["configs"]) {
        YAML::Node configs = root["configs"];
        YAML::Node defaultNode = configs["default"];

        if (!configName || std::string(configName).empty()) {
            if (defaultNode) return BuildConfigFromNode(defaultNode);
            throw std::runtime_error("No configName provided and no default config found.");
        }

        std::string cfgName = configName;

        if (cfgName == "default") {
            if (!defaultNode) {
                throw std::runtime_error("Config 'default' not found in YAML file.");
            }
            return BuildConfigFromNode(defaultNode);
        }

        if (!configs[cfgName]) {
            throw std::runtime_error(
                std::string("Config '") + cfgName + "' not found in YAML file " + yamlFile
            );
        }

        return BuildMergedConfig(defaultNode, configs[cfgName]);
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

static bool EndsWith(const std::string& s, const std::string& suffix)
{
    return s.size() >= suffix.size() &&
           s.compare(s.size() - suffix.size(), suffix.size(), suffix) == 0;
}

static std::string StripRegionSuffix(const std::string& key)
{
    static const std::vector<std::string> regionSuffixes = {
        "_ptJJ_L200",
        "_ptJJ_L250",
        "_ptBB_G200",
        "_ptBB_G250",
        "_ptBB_G300",
        "_ptBB_G450",
        "_ptBB_200_450",
        "_ptBB_250_450",
        "_ptJJ_G200",
        "_ptJJ_G250",
        "_ptJJ_G300",
        "_ptJJ_G450",
        "_ptJJ_200_450",
        "_ptJJ_250_450"
    };

    for (const auto& suffix : regionSuffixes) {
        if (EndsWith(key, suffix)) {
            return key.substr(0, key.size() - suffix.size());
        }
    }
    return "";
}

static SigScanResult RunOneSigScan(const SigScanConfig& cfg, bool makePlot = true)
{
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);

    SigScanResult result;

    if (cfg.inFile.empty()) {
        std::cerr << "[ERROR] Empty inFile in config.\n";
        return result;
    }

    TFile* f = TFile::Open(cfg.inFile.c_str());
    if (!f || f->IsZombie()) {
        std::cerr << "[ERROR] Cannot find file: " << cfg.inFile << "\n";
        return result;
    } else {
        std::cout << "[INFO] Successfully found input file, opening: " << cfg.inFile << "\n";
    }

    TTree* t = dynamic_cast<TTree*>(f->Get(cfg.treePath.c_str()));
    if (!t) {
        std::cerr << "[ERROR] Tree not found: " << cfg.treePath << "\n";
        f->Close();
        return result;
    } else {
        std::cout << "[INFO] Successfully found tree " << cfg.treePath << "\n";
    }

    // -------------------------
    // Inclusive yields (pre BDT)
    // -------------------------
    std::string signal_inclusive =
        "(" + cfg.mBBBranch + ">=" + std::to_string(cfg.lowBin) +
        " && " + cfg.mBBBranch + "<=" + std::to_string(cfg.midBin) +
        ")";

    std::string bkg_inclusive =
        "(" + cfg.mBBBranch + ">=" + std::to_string(cfg.midBin) +
        " && " + cfg.mBBBranch + "<=" + std::to_string(cfg.highBin) +
        ")";

    std::string sigCut_inclusive =
        signal_inclusive + " && classID==" + std::to_string(cfg.sigID);

    std::string bkgCut_inclusive =
        bkg_inclusive + " && classID==" + std::to_string(cfg.bkgID);

    double S_inclusive = cfg.yieldCorr *
        getWeightedYield(t, cfg.weightVar, sigCut_inclusive, "S inclusive");

    double B_inclusive = cfg.yieldCorr *
        getWeightedYield(t, cfg.weightVar, bkgCut_inclusive, "B inclusive");

    double Z_inclusive = 0.0;
    if (B_inclusive > 0.0 && std::isfinite(B_inclusive)) {
        Z_inclusive = S_inclusive / std::sqrt(B_inclusive);
    }

    result.S_pre = S_inclusive;
    result.B_pre = B_inclusive;
    result.Z_pre = Z_inclusive;

    std::cout << "\n========== BEFORE BDT CUT ==========\n";
    std::cout << "S inclusive = " << S_inclusive << "\n";
    std::cout << "B inclusive = " << B_inclusive << "\n";
    std::cout << "S/sqrt(B) inclusive = " << Z_inclusive << "\n";
    std::cout << "====================================\n";

    // -------------------------
    // Scan over BDT cut
    // -------------------------
    int nPoints = (cfg.nSteps > 0 ? cfg.nSteps : 1);
    double step = (nPoints > 1) ? (cfg.bdtMax - cfg.bdtMin) / (nPoints - 1) : 0.0;

    TString safeName = SanitizeName(cfg.outBase);
    TGraph* gSigVsBDT = new TGraph();
    gSigVsBDT->SetName(Form("gSigVsBDT_%s", safeName.Data()));

    double bestZ   = -1.0;
    double bestCut = cfg.bdtMin;
    double bestS   = 0.0;
    double bestB   = 0.0;

    for (int i = 0; i < nPoints; ++i) {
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

        std::string sigCut_BDT_scan =
            signal_BDT_scan + " && classID==" + std::to_string(cfg.sigID);

        std::string bkgCut_BDT_scan =
            bkg_BDT_scan + " && classID==" + std::to_string(cfg.bkgID);

        double S_scan = cfg.yieldCorr *
            getWeightedYield(t, cfg.weightVar, sigCut_BDT_scan, "S scan");

        double B_scan = cfg.yieldCorr *
            getWeightedYield(t, cfg.weightVar, bkgCut_BDT_scan, "B scan");

        double Z_scan = 0.0;
        if (B_scan > 0.0 && std::isfinite(B_scan)) {
            Z_scan = S_scan / std::sqrt(B_scan);
        }

        gSigVsBDT->SetPoint(i, cut, Z_scan);

        if (Z_scan > bestZ) {
            bestZ   = Z_scan;
            bestCut = cut;
            bestS   = S_scan;
            bestB   = B_scan;
        }
    }

    if (!std::isfinite(bestZ) || bestZ < 0.0) bestZ = 0.0;

    result.S_post  = bestS;
    result.B_post  = bestB;
    result.Z_post  = bestZ;
    result.bestCut = bestCut;
    result.ok      = true;

    std::cout << "\n========== BDT SCAN RESULT ==========\n";
    std::cout << "Best cut: BDT > " << bestCut << "\n";
    std::cout << "S at best cut = " << bestS << "\n";
    std::cout << "B at best cut = " << bestB << "\n";
    std::cout << "Best S/sqrt(B) = " << bestZ << "\n";
    std::cout << "=====================================\n";

    // -------------------------
    // Plotting
    // -------------------------
    if (makePlot) {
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

        TPaveText* statsBox = new TPaveText(0.14, 0.72, 0.36, 0.82, "NDC");
        statsBox->SetFillColor(0);
        statsBox->SetFillStyle(1001);
        statsBox->SetBorderSize(1);
        statsBox->SetTextAlign(12);
        statsBox->SetTextSize(0.025);

        //statsBox->AddText(Form("Inclusive: S = %.3f, B = %.3f", S_inclusive, B_inclusive));
        //statsBox->AddText(Form("Inclusive S/#sqrt{B}: %.4f", Z_inclusive));
        statsBox->AddText(Form("Best BDT cut: > %.3f", bestCut));
        statsBox->AddText(Form("Best S/#sqrt{B}: %.4f", bestZ));
        statsBox->AddText(Form("S = %.3f, B = %.0f", bestS, bestB));
        statsBox->Draw();

        std::string outPng = cfg.outBase + ".png";
        EnsureParentDir(outPng);
        c_scan->SaveAs(outPng.c_str());

        std::cout << "[OK] Wrote: " << outPng << "\n";
    }

    f->Close();
    return result;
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

// ---------------------------------------------------------
// Original single-config / all-config driver
// ---------------------------------------------------------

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
            RunOneSigScan(cfg, true);
        } catch (const std::exception& e) {
            std::cerr << "ERROR loading config '" << configNameStr << "': "
                      << e.what() << std::endl;
        }
        return;
    }

    if (!root["configs"]) {
        try {
            SigScanConfig cfg = BuildConfigFromNode(root);
            RunOneSigScan(cfg, true);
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
            RunOneSigScan(cfg, true);
        } catch (const std::exception& e) {
            std::cerr << "ERROR in config '" << key << "': " << e.what() << std::endl;
        }
    }
}

// ---------------------------------------------------------
// Build 4 lists for one sample across the 12 regions
// and write them to a .txt file
// ---------------------------------------------------------

void sigCalcLists(const char* yamlFile = "configs/Bxx_sigcalc.yaml",
                  const char* samplePrefix = "Boosted70_ABD",
                  bool makePlots = false,
                  const char* outTxt = "")
{
    std::vector<std::string> regions = {
        "ptJJ_L200",
        "ptJJ_L250",
        "ptBB_G200",
        "ptBB_G250",
        "ptBB_G300",
        "ptBB_G450",
        "ptBB_200_450",
        "ptBB_250_450",
        "ptJJ_G200",
        "ptJJ_G250",
        "ptJJ_G300",
        "ptJJ_G450",
        "ptJJ_200_450",
        "ptJJ_250_450"
    };

    std::vector<double> sigPre;
    std::vector<double> sigPost;
    std::vector<double> bkgPre;
    std::vector<double> bkgPost;

    for (const auto& region : regions) {
        std::string cfgName = std::string(samplePrefix) + "_" + region;
        std::cout << "\nRunning config: " << cfgName << "\n";

        try {
            SigScanConfig cfg = LoadConfig(yamlFile, cfgName.c_str());
            SigScanResult res = RunOneSigScan(cfg, makePlots);

            if (!res.ok) {
                std::cerr << "[WARN] Failed config: " << cfgName << "\n";
                sigPre.push_back(std::numeric_limits<double>::quiet_NaN());
                sigPost.push_back(std::numeric_limits<double>::quiet_NaN());
                bkgPre.push_back(std::numeric_limits<double>::quiet_NaN());
                bkgPost.push_back(std::numeric_limits<double>::quiet_NaN());
                continue;
            }

            sigPre.push_back(res.S_pre);
            sigPost.push_back(res.S_post);
            bkgPre.push_back(res.B_pre);
            bkgPost.push_back(res.B_post);

            std::cout << "  S_pre   = " << res.S_pre   << "\n";
            std::cout << "  S_post  = " << res.S_post  << "\n";
            std::cout << "  B_pre   = " << res.B_pre   << "\n";
            std::cout << "  B_post  = " << res.B_post  << "\n";
            std::cout << "  bestCut = " << res.bestCut << "\n";

        } catch (const std::exception& e) {
            std::cerr << "[WARN] Exception for config " << cfgName
                      << ": " << e.what() << "\n";
            sigPre.push_back(std::numeric_limits<double>::quiet_NaN());
            sigPost.push_back(std::numeric_limits<double>::quiet_NaN());
            bkgPre.push_back(std::numeric_limits<double>::quiet_NaN());
            bkgPost.push_back(std::numeric_limits<double>::quiet_NaN());
        }
    }

    std::string outputFile;
    if (outTxt && std::string(outTxt).size() > 0) {
        outputFile = outTxt;
    } else {
        outputFile = "yields/" + std::string(samplePrefix) + "_yield_lists.txt";
    }

    EnsureParentDir(outputFile);

    std::ofstream fout(outputFile.c_str());
    if (!fout.is_open()) {
        std::cerr << "[ERROR] Could not open output text file: " << outputFile << "\n";
        return;
    }

    fout << "Sample: " << samplePrefix << "\n\n";

    fout << "Region order:\n";
    for (size_t i = 0; i < regions.size(); ++i) {
        fout << i << " -> " << regions[i] << "\n";
    }
    fout << "\n";

    WriteVector(fout, "signal_pre",  sigPre);
    WriteVector(fout, "signal_post", sigPost);
    WriteVector(fout, "bkg_pre",     bkgPre);
    WriteVector(fout, "bkg_post",    bkgPost);

    fout.close();

    std::cout << "\n[OK] Wrote yield lists to: " << outputFile << "\n";
}

// ---------------------------------------------------------
// Build 4 lists for ALL samples found in the YAML
// ---------------------------------------------------------

void sigCalcListsAll(const char* yamlFile = "configs/Rxx_sigcalc.yaml",
                     bool makePlots = false,
                     const char* outDir = "")
{
    YAML::Node root;
    try {
        root = YAML::LoadFile(yamlFile);
    } catch (const std::exception& e) {
        std::cerr << "ERROR loading YAML file: " << e.what() << std::endl;
        return;
    }

    if (!root["configs"]) {
        std::cerr << "[ERROR] No 'configs' block found in " << yamlFile << "\n";
        return;
    }

    std::set<std::string> prefixes;

    for (YAML::const_iterator it = root["configs"].begin(); it != root["configs"].end(); ++it) {
        std::string key = it->first.as<std::string>();
        if (key == "default") continue;

        std::string prefix = StripRegionSuffix(key);
        if (!prefix.empty()) prefixes.insert(prefix);
    }

    if (prefixes.empty()) {
        std::cerr << "[ERROR] No matching sample prefixes found in YAML.\n";
        return;
    }

    std::cout << "\nFound sample prefixes:\n";
    for (const auto& prefix : prefixes) {
        std::cout << "  " << prefix << "\n";
    }
    std::cout << std::endl;

    for (const auto& prefix : prefixes) {
        std::string outFile;
        if (outDir && std::string(outDir).size() > 0) {
            outFile = std::string(outDir);
            if (!outFile.empty() && outFile.back() != '/') outFile += "/";
            outFile += prefix + "_yield_lists.txt";
        }

        std::cout << "\n==================================================\n";
        std::cout << "Building lists for sample: " << prefix << "\n";
        std::cout << "==================================================\n";

        if (!outFile.empty()) {
            sigCalcLists(yamlFile, prefix.c_str(), makePlots, outFile.c_str());
        } else {
            sigCalcLists(yamlFile, prefix.c_str(), makePlots);
        }
    }
}

static bool StartsWith(const std::string& s, const std::string& prefix)
{
    return s.rfind(prefix, 0) == 0;
}

static std::string QGGroupName(const std::string& sampleName)
{
    if (StartsWith(sampleName, "Boosted50sel_bool")) return "Boosted50sel_bool";
    if (StartsWith(sampleName, "Boosted50sel_"))     return "Boosted50sel";
    if (StartsWith(sampleName, "Boosted50var"))      return "Boosted50var";
    if (StartsWith(sampleName, "Boosted50_QGT"))     return "Boosted50_QGT";
    return "Other";
}

void sigCalcQGTaggerLists(const char* yamlFile = "configs/QG/B50qg_sigcalc.yaml",
                          const char* selection = "ptJJ_G200",
                          bool makePlots = false,
                          const char* outDir = "YieldsLists_QG")
{
    YAML::Node root;
    try {
        root = YAML::LoadFile(yamlFile);
    } catch (const std::exception& e) {
        std::cerr << "ERROR loading YAML file: " << e.what() << std::endl;
        return;
    }

    if (!root["configs"]) {
        std::cerr << "[ERROR] No 'configs' block found in " << yamlFile << "\n";
        return;
    }

    std::string sel = selection ? std::string(selection) : "ptJJ_G200";
    std::string suffix = "_" + sel;

    std::map<std::string, std::vector<std::string>> groupBlocks;

    int nRun = 0;

    for (YAML::const_iterator it = root["configs"].begin(); it != root["configs"].end(); ++it) {
        std::string key = it->first.as<std::string>();
        if (key == "default") continue;
        if (!EndsWith(key, suffix)) continue;

        std::string sampleName = key.substr(0, key.size() - suffix.size());

        std::cout << "\nRunning QG config: " << key << "\n";

        double sigPre  = std::numeric_limits<double>::quiet_NaN();
        double sigPost = std::numeric_limits<double>::quiet_NaN();
        double bkgPre  = std::numeric_limits<double>::quiet_NaN();
        double bkgPost = std::numeric_limits<double>::quiet_NaN();

        try {
            SigScanConfig cfg = LoadConfig(yamlFile, key.c_str());
            SigScanResult res = RunOneSigScan(cfg, makePlots);

            if (res.ok) {
                sigPre  = res.S_pre;
                sigPost = res.S_post;
                bkgPre  = res.B_pre;
                bkgPost = res.B_post;
                ++nRun;
            } else {
                std::cerr << "[WARN] Failed config: " << key << "\n";
            }

        } catch (const std::exception& e) {
            std::cerr << "[WARN] Exception for config " << key
                      << ": " << e.what() << "\n";
        }

        std::ostringstream block;
        block << "Sample: " << sampleName << "\n";
        block << "signal_pre = {"  << sigPre  << "};\n";
        block << "signal_post = {" << sigPost << "};\n";
        block << "bkg_pre = {"     << bkgPre  << "};\n";
        block << "bkg_post = {"    << bkgPost << "};\n\n";

        groupBlocks[QGGroupName(sampleName)].push_back(block.str());
    }

    if (nRun == 0) {
        std::cerr << "[WARN] No successful configs matched selection suffix: "
                  << suffix << "\n";
    }

    std::string outDirName = outDir ? std::string(outDir) : "YieldsLists_QG";
    gSystem->mkdir(outDirName.c_str(), kTRUE);

    for (const auto& kv : groupBlocks) {
        const std::string& group = kv.first;

        std::string outputFile =
            outDirName + "/" + group + "_" + sel + "_yield_lists.txt";

        std::ofstream fout(outputFile.c_str());
        if (!fout.is_open()) {
            std::cerr << "[ERROR] Could not open output text file: "
                      << outputFile << "\n";
            continue;
        }

        fout << "Region order:\n";
        fout << "0 -> " << sel << "\n\n";

        for (const auto& block : kv.second) {
            fout << block;
        }

        fout.close();

        std::cout << "[OK] Wrote: " << outputFile << "\n";
    }
}