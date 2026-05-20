// YieldStepPlots.C
//
// Reads the *_yield_lists.txt files produced by sigCalcLists / sigCalcListsAll
// and makes one plot per region, with all samples on the x-axis.
//
// Style:
//   - sig pre        = red dotted
//   - sig post       = red solid
//   - bkg pre        = blue dotted
//   - bkg post       = blue solid
//   - data sig pre   = purple solid
//   - data sig post  = purple dashed
//   - data bkg pre   = black solid
//   - data bkg post  = black dashed
//
// Uses a log-scale y-axis.
//
// ------------------------------------------------------------

#include <TCanvas.h>
#include <TColor.h>
#include <TH1F.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TSystemDirectory.h>
#include <TSystemFile.h>
#include <TList.h>
#include <TLine.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <string>
#include <vector>
#include <cstdio>

// ------------------------------------------------------------
// Data containers
// ------------------------------------------------------------

struct YieldData {
    std::string sample;
    std::vector<std::string> region_names;
    std::vector<double> signal_pre;
    std::vector<double> signal_post;
    std::vector<double> bkg_pre;
    std::vector<double> bkg_post;

    // New optional data vectors
    std::vector<double> pR2pR3_signal_pre;
    std::vector<double> pR2pR3_signal_post;
    std::vector<double> pR2pR3_bkg_pre;
    std::vector<double> pR2pR3_bkg_post;

    bool ok = false;
};

// ------------------------------------------------------------
// Helpers
// ------------------------------------------------------------

static std::string Trim(const std::string& s)
{
    size_t start = s.find_first_not_of(" \t\r\n");
    if (start == std::string::npos) return "";
    size_t end = s.find_last_not_of(" \t\r\n");
    return s.substr(start, end - start + 1);
}

static bool StartsWith(const std::string& s, const std::string& prefix)
{
    return s.rfind(prefix, 0) == 0;
}

static bool EndsWith(const std::string& s, const std::string& suffix)
{
    return s.size() >= suffix.size() &&
           s.compare(s.size() - suffix.size(), suffix.size(), suffix) == 0;
}

static std::string ReplaceAll(std::string s, const std::string& from, const std::string& to)
{
    size_t pos = 0;
    while ((pos = s.find(from, pos)) != std::string::npos) {
        s.replace(pos, from.size(), to);
        pos += to.size();
    }
    return s;
}

static std::string SanitizeName(const std::string& s)
{
    std::string out = s;
    const std::string bad = "/\\ .-:(),{}<>=";
    for (char& c : out) {
        if (bad.find(c) != std::string::npos) c = '_';
    }
    return out;
}

static std::string PrettySampleName(const std::string& s)
{
    return ReplaceAll(s, "_", " ");
}

static std::string PrettySampleNameQG(const std::string& s)
{
    if (s == "Boosted50_QGT") return "QG Transformer";
    size_t pos = s.find("isq");
    if (pos == std::string::npos) {
        return PrettySampleName(s);
    }

    std::string isq = s.substr(pos); // isq10, isq20, ...

    if (StartsWith(s, "Boosted50sel_bool")) return isq + "_sel_bool";
    if (StartsWith(s, "Boosted50sel_")) return isq + "_sel";
    if (StartsWith(s, "Boosted50var")) return isq + "_var";

    return isq;
    
}

static void EnsureDir(const std::string& dir)
{
    if (!dir.empty()) gSystem->mkdir(dir.c_str(), kTRUE);
}

static void EnsureParentDirForFile(const std::string& filePath)
{
    TString dir = gSystem->DirName(filePath.c_str());
    if (dir.Length() > 0 && dir != ".") gSystem->mkdir(dir, kTRUE);
}

static double SafeVal(double x)
{
    return std::isfinite(x) ? x : 0.0;
}

static bool ParseVectorLine(const std::string& line,
                            const std::string& key,
                            std::vector<double>& out)
{
    std::string trimmed = Trim(line);
    if (!StartsWith(trimmed, key)) return false;

    size_t open = trimmed.find('{');
    size_t close = trimmed.find('}');
    if (open == std::string::npos || close == std::string::npos || close <= open) {
        return false;
    }

    std::string body = trimmed.substr(open + 1, close - open - 1);
    std::stringstream ss(body);
    std::string token;
    out.clear();

    while (std::getline(ss, token, ',')) {
        token = Trim(token);
        if (token.empty()) continue;

        std::string low = token;
        std::transform(low.begin(), low.end(), low.begin(),
                       [](unsigned char c){ return std::tolower(c); });

        if (low == "nan") {
            out.push_back(std::numeric_limits<double>::quiet_NaN());
        } else if (low == "inf" || low == "+inf" || low == "infinity" || low == "+infinity") {
            out.push_back(std::numeric_limits<double>::infinity());
        } else if (low == "-inf" || low == "-infinity") {
            out.push_back(-std::numeric_limits<double>::infinity());
        } else {
            out.push_back(std::stod(token));
        }
    }

    return true;
}

static int ExtractWP(const std::string& prefix)
{
    std::vector<std::string> families = {"Boosted", "Boost", "Resolved"};

    for (const auto& fam : families) {
        if (StartsWith(prefix, fam)) {
            size_t i = fam.size();
            size_t j = i;
            while (j < prefix.size() &&
                   std::isdigit(static_cast<unsigned char>(prefix[j]))) {
                ++j;
            }
            if (j > i) return std::stoi(prefix.substr(i, j - i));
        }
    }
    return -1;
}

static bool PrefixSort(const std::string& a, const std::string& b)
{
    bool aBoost = StartsWith(a, "Boosted") || StartsWith(a, "Boost");
    bool bBoost = StartsWith(b, "Boosted") || StartsWith(b, "Boost");

    bool aRes = StartsWith(a, "Resolved");
    bool bRes = StartsWith(b, "Resolved");

    int aWP = ExtractWP(a);
    int bWP = ExtractWP(b);

    if (aBoost && bBoost) {
        if (aWP == 0 && bWP != 0) return false;
        if (aWP != 0 && bWP == 0) return true;
        if (aWP != bWP) return aWP < bWP;
        return a < b;
    }

    if (aRes && bRes) {
        if (aWP != bWP) return aWP < bWP;
        return a < b;
    }

    if (aRes && bBoost) return true;
    if (aBoost && bRes) return false;

    return a < b;
}

static std::string StripYieldSuffix(const std::string& filename)
{
    const std::string suffix = "_yield_lists.txt";
    if (EndsWith(filename, suffix)) {
        return filename.substr(0, filename.size() - suffix.size());
    }
    return filename;
}

static std::string FormatYield(double x)
{
    if (!std::isfinite(x)) return "nan";

    char buf[64];
    if (std::fabs(x) >= 1.0e4 || (std::fabs(x) > 0.0 && std::fabs(x) < 0.1)) {
        std::snprintf(buf, sizeof(buf), "%.2e", x);
    } else {
        std::snprintf(buf, sizeof(buf), "%.1f", x);
    }
    return std::string(buf);
}

static std::string RegionTitle(const std::string& reg)
{
    if (reg == "ptJJ_L200")   return "p_{T,JJ} < 200 GeV";
    if (reg == "ptJJ_L250")   return "p_{T,JJ} < 250 GeV";
    if (reg == "ptBB_G200")   return "p_{T,BB} > 200 GeV";
    if (reg == "ptBB_G250")   return "p_{T,BB} > 250 GeV";
    if (reg == "ptBB_G300")   return "p_{T,BB} > 300 GeV";
    if (reg == "ptBB_G450")   return "p_{T,BB} > 450 GeV";
    if (reg == "ptBB_200_450") return "200 GeV < p_{T,BB} < 450 GeV";
    if (reg == "ptBB_250_450") return "250 GeV < p_{T,BB} < 450 GeV";
    if (reg == "ptJJ_G200")   return "p_{T,JJ} > 200 GeV";
    if (reg == "ptJJ_G250")   return "p_{T,JJ} > 250 GeV";
    if (reg == "ptJJ_G300")   return "p_{T,JJ} > 300 GeV";
    if (reg == "ptJJ_G450")   return "p_{T,JJ} > 450 GeV";
    if (reg == "ptJJ_200_450") return "200 GeV < p_{T,JJ} < 450 GeV";
    if (reg == "ptJJ_250_450") return "250 GeV < p_{T,JJ} < 450 GeV";
    return reg;
}

// ------------------------------------------------------------
// ROOT style
// ------------------------------------------------------------

void SetATLASLikeYieldStyle()
{
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);

    gStyle->SetCanvasColor(0);
    gStyle->SetPadColor(0);
    gStyle->SetFrameFillColor(0);
    gStyle->SetTitleFillColor(0);
    gStyle->SetStatColor(0);

    gStyle->SetPadTopMargin(0.11);
    gStyle->SetPadBottomMargin(0.15);
    gStyle->SetPadLeftMargin(0.12);
    gStyle->SetPadRightMargin(0.1);

    gStyle->SetPadTickX(1);
    gStyle->SetPadTickY(1);

    gStyle->SetTitleSize(0.055, "XYZ");
    gStyle->SetLabelSize(0.040, "XYZ");
    gStyle->SetTitleOffset(1.00, "X");
    gStyle->SetTitleOffset(0.95, "Y");

    gStyle->SetFrameLineWidth(2);
    gStyle->SetHistLineWidth(3);
    gStyle->SetLineWidth(3);

    gStyle->SetLegendBorderSize(1);
    gStyle->SetLegendFillColor(0);
    gStyle->SetLegendFont(42);

    gROOT->ForceStyle();
}

void DrawATLASInternal(double x=0.16, double y=0.83, double textSize=0.055)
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
    lat2.DrawLatex(x + 0.16, y, "Internal");
}

void DrawPlotTitle(const std::string& title)
{
    TLatex latex;
    latex.SetNDC(true);
    latex.SetTextFont(42);
    latex.SetTextSize(0.045);
    latex.SetTextAlign(22);
    latex.DrawLatex(0.5, 0.94, title.c_str());
}

// ------------------------------------------------------------
// Read one txt file
// ------------------------------------------------------------

YieldData ReadYieldFile(const char* txtFile)
{
    YieldData yd;

    std::ifstream fin(txtFile);
    if (!fin.is_open()) {
        std::cerr << "[ERROR] Could not open " << txtFile << "\n";
        return yd;
    }

    std::string line;
    bool inRegionOrder = false;

    while (std::getline(fin, line)) {
        std::string t = Trim(line);

        if (StartsWith(t, "Sample:")) {
            yd.sample = Trim(t.substr(std::string("Sample:").size()));
            continue;
        }

        if (StartsWith(t, "Region order:")) {
            inRegionOrder = true;
            continue;
        }

        if (inRegionOrder) {
            if (StartsWith(t, "signal_pre")) {
                inRegionOrder = false;
            } else if (!t.empty()) {
                size_t arrow = t.find("->");
                if (arrow != std::string::npos) {
                    std::string reg = Trim(t.substr(arrow + 2));
                    yd.region_names.push_back(reg);
                    continue;
                }
            }
        }

        if (ParseVectorLine(t, "signal_pre", yd.signal_pre)) continue;
        if (ParseVectorLine(t, "signal_post", yd.signal_post)) continue;
        if (ParseVectorLine(t, "bkg_pre", yd.bkg_pre)) continue;
        if (ParseVectorLine(t, "bkg_post", yd.bkg_post)) continue;

        // New optional lines
        if (ParseVectorLine(t, "pR2pR3_signal_pre", yd.pR2pR3_signal_pre)) continue;
        if (ParseVectorLine(t, "pR2pR3_signal_post", yd.pR2pR3_signal_post)) continue;
        if (ParseVectorLine(t, "pR2pR3_bkg_pre", yd.pR2pR3_bkg_pre)) continue;
        if (ParseVectorLine(t, "pR2pR3_bkg_post", yd.pR2pR3_bkg_post)) continue;
    }

    fin.close();

    if (yd.sample.empty()) {
        std::string base = gSystem->BaseName(txtFile);
        yd.sample = StripYieldSuffix(base);
    }

    bool sizesOK =
        (yd.signal_pre.size()  == yd.signal_post.size()) &&
        (yd.signal_pre.size()  == yd.bkg_pre.size()) &&
        (yd.signal_pre.size()  == yd.bkg_post.size()) &&
        (!yd.signal_pre.empty());

    if (!sizesOK) {
        std::cerr << "[ERROR] Bad vector sizes in " << txtFile << "\n";
        std::cerr << "  signal_pre  size = " << yd.signal_pre.size()  << "\n";
        std::cerr << "  signal_post size = " << yd.signal_post.size() << "\n";
        std::cerr << "  bkg_pre     size = " << yd.bkg_pre.size()     << "\n";
        std::cerr << "  bkg_post    size = " << yd.bkg_post.size()    << "\n";
        return yd;
    }

    // If optional vectors are missing, fill with zeros
    const size_t n = yd.signal_pre.size();
    if (yd.pR2pR3_signal_pre.empty())  yd.pR2pR3_signal_pre.assign(n, 0.0);
    if (yd.pR2pR3_signal_post.empty()) yd.pR2pR3_signal_post.assign(n, 0.0);
    if (yd.pR2pR3_bkg_pre.empty())     yd.pR2pR3_bkg_pre.assign(n, 0.0);
    if (yd.pR2pR3_bkg_post.empty())    yd.pR2pR3_bkg_post.assign(n, 0.0);

    if (yd.pR2pR3_signal_pre.size()  != n) yd.pR2pR3_signal_pre.assign(n, 0.0);
    if (yd.pR2pR3_signal_post.size() != n) yd.pR2pR3_signal_post.assign(n, 0.0);
    if (yd.pR2pR3_bkg_pre.size()     != n) yd.pR2pR3_bkg_pre.assign(n, 0.0);
    if (yd.pR2pR3_bkg_post.size()    != n) yd.pR2pR3_bkg_post.assign(n, 0.0);

    if (!yd.region_names.empty() && yd.region_names.size() != yd.signal_pre.size()) {
        std::cerr << "[WARNING] Region count does not match vector size in " << txtFile << "\n";
        std::cerr << "  region_names size = " << yd.region_names.size() << "\n";
        std::cerr << "  vector size       = " << yd.signal_pre.size() << "\n";
    }

    yd.ok = true;
    return yd;
}

// ------------------------------------------------------------
// Make region list
// ------------------------------------------------------------

std::vector<std::string> GetMasterRegionOrder()
{
    return {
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
}

int FindRegionIndex(const YieldData& yd, const std::string& region)
{
    for (size_t i = 0; i < yd.region_names.size(); ++i) {
        if (yd.region_names[i] == region) return static_cast<int>(i);
    }

    if (yd.region_names.empty()) {
        std::vector<std::string> master = GetMasterRegionOrder();
        if (yd.signal_pre.size() == master.size()) {
            for (size_t i = 0; i < master.size(); ++i) {
                if (master[i] == region) return static_cast<int>(i);
            }
        }
    }

    return -1;
}

// ------------------------------------------------------------
// Plot one region across all samples
// ------------------------------------------------------------

void MakeOneRegionPlot(const std::vector<YieldData>& allData,
                       const std::string& region,
                       const char* outDir = "YieldStepPlots",
                       bool useQGLabels = false)
{
    if (allData.empty()) return;

    SetATLASLikeYieldStyle();

    const int redLine       = kRed+1;
    const int blueLine      = kBlue+2;
    const int lightBlueLine = kAzure+1;
    const int lightRedLine  = kOrange+1;

    std::vector<const YieldData*> plotData;
    plotData.reserve(allData.size());

    for (const auto& yd : allData) {
        int idx = FindRegionIndex(yd, region);
        if (idx >= 0) plotData.push_back(&yd);
    }

    if (plotData.empty()) return;

    const int nSamples = static_cast<int>(plotData.size());

    std::string cname = "c_" + SanitizeName(region);
    TCanvas* c = new TCanvas(cname.c_str(), cname.c_str(), 1400, 1100);
    c->SetLogy();

    TH1F* hSigPre   = new TH1F((cname + "_sigpre").c_str(),    "", nSamples, 0.5, nSamples + 0.5);
    TH1F* hSigPost  = new TH1F((cname + "_sigpost").c_str(),   "", nSamples, 0.5, nSamples + 0.5);
    TH1F* hBkgPre   = new TH1F((cname + "_bkgpre").c_str(),    "", nSamples, 0.5, nSamples + 0.5);
    TH1F* hBkgPost  = new TH1F((cname + "_bkgpost").c_str(),   "", nSamples, 0.5, nSamples + 0.5);

    TH1F* hDataSigPre  = new TH1F((cname + "_datasigpre").c_str(),  "", nSamples, 0.5, nSamples + 0.5);
    TH1F* hDataSigPost = new TH1F((cname + "_datasigpost").c_str(), "", nSamples, 0.5, nSamples + 0.5);
    TH1F* hDataBkgPre  = new TH1F((cname + "_databkgpre").c_str(),  "", nSamples, 0.5, nSamples + 0.5);
    TH1F* hDataBkgPost = new TH1F((cname + "_databkgpost").c_str(), "", nSamples, 0.5, nSamples + 0.5);

    double ymax = 0.0;
    double ymin = std::numeric_limits<double>::infinity();

    auto updateRange = [&](double v) {
        if (std::isfinite(v) && v > 0.0) {
            ymax = std::max(ymax, v);
            ymin = std::min(ymin, v);
        }
    };

    bool hasDataSig = false;
    bool hasDataBkg = false;
    bool hasPR2PR3 = hasDataSig || hasDataBkg;

    for (int i = 0; i < nSamples; ++i) {
        const YieldData& yd = *plotData[i];
        int idx = FindRegionIndex(yd, region);

        double sigPreVal      = 0.0;
        double sigPostVal     = 0.0;
        double bkgPreVal      = 0.0;
        double bkgPostVal     = 0.0;
        double dataSigPreVal  = 0.0;
        double dataSigPostVal = 0.0;
        double dataBkgPreVal  = 0.0;
        double dataBkgPostVal = 0.0;

        if (idx >= 0 &&
            idx < static_cast<int>(yd.signal_pre.size()) &&
            idx < static_cast<int>(yd.signal_post.size()) &&
            idx < static_cast<int>(yd.bkg_pre.size()) &&
            idx < static_cast<int>(yd.bkg_post.size())) {

            sigPreVal  = SafeVal(yd.signal_pre[idx]);
            sigPostVal = SafeVal(yd.signal_post[idx]);
            bkgPreVal  = SafeVal(yd.bkg_pre[idx]);
            bkgPostVal = SafeVal(yd.bkg_post[idx]);

            if (idx < static_cast<int>(yd.pR2pR3_signal_pre.size()))
                dataSigPreVal = SafeVal(yd.pR2pR3_signal_pre[idx]);
            if (idx < static_cast<int>(yd.pR2pR3_signal_post.size()))
                dataSigPostVal = SafeVal(yd.pR2pR3_signal_post[idx]);
            if (idx < static_cast<int>(yd.pR2pR3_bkg_pre.size()))
                dataBkgPreVal = SafeVal(yd.pR2pR3_bkg_pre[idx]);
            if (idx < static_cast<int>(yd.pR2pR3_bkg_post.size()))
                dataBkgPostVal = SafeVal(yd.pR2pR3_bkg_post[idx]);
        }

        hSigPre     ->SetBinContent(i + 1, sigPreVal);
        hSigPost    ->SetBinContent(i + 1, sigPostVal);
        hBkgPre     ->SetBinContent(i + 1, bkgPreVal);
        hBkgPost    ->SetBinContent(i + 1, bkgPostVal);
        hDataSigPre ->SetBinContent(i + 1, dataSigPreVal);
        hDataSigPost->SetBinContent(i + 1, dataSigPostVal);
        hDataBkgPre ->SetBinContent(i + 1, dataBkgPreVal);
        hDataBkgPost->SetBinContent(i + 1, dataBkgPostVal);

        std::string label = useQGLabels ? PrettySampleNameQG(yd.sample) : PrettySampleName(yd.sample);
        const char* clabel = label.c_str();
        hSigPre     ->GetXaxis()->SetBinLabel(i + 1, label.c_str());
        hSigPost    ->GetXaxis()->SetBinLabel(i + 1, label.c_str());
        hBkgPre     ->GetXaxis()->SetBinLabel(i + 1, label.c_str());
        hBkgPost    ->GetXaxis()->SetBinLabel(i + 1, label.c_str());
        hDataSigPre ->GetXaxis()->SetBinLabel(i + 1, label.c_str());
        hDataSigPost->GetXaxis()->SetBinLabel(i + 1, label.c_str());
        hDataBkgPre ->GetXaxis()->SetBinLabel(i + 1, label.c_str());
        hDataBkgPost->GetXaxis()->SetBinLabel(i + 1, label.c_str());

        updateRange(sigPreVal);
        updateRange(sigPostVal);
        updateRange(bkgPreVal);
        updateRange(bkgPostVal);
        updateRange(dataSigPreVal);
        updateRange(dataSigPostVal);
        updateRange(dataBkgPreVal);
        updateRange(dataBkgPostVal);

        if (dataSigPreVal > 0.0 || dataSigPostVal > 0.0) hasDataSig = true;
        if (dataBkgPreVal > 0.0 || dataBkgPostVal > 0.0) hasDataBkg = true;
    }

    if (ymax <= 0.0) ymax = 1.0;
    if (!std::isfinite(ymin) || ymin <= 0.0) ymin = 1.0;

    double yminPlot = ymin / 5.0;
    double ymaxPlot = ymax * 25.0;

    hSigPre->SetLineColor(lightRedLine);
    hSigPre->SetLineStyle(3);
    hSigPre->SetLineWidth(7);

    hSigPost->SetLineColor(lightRedLine);
    hSigPost->SetLineStyle(1);
    hSigPost->SetLineWidth(7);

    hBkgPre->SetLineColor(lightBlueLine);
    hBkgPre->SetLineStyle(3);
    hBkgPre->SetLineWidth(7);

    hBkgPost->SetLineColor(lightBlueLine);
    hBkgPost->SetLineStyle(1);
    hBkgPost->SetLineWidth(7);

    hDataSigPre->SetLineColor(redLine);
    hDataSigPre->SetLineStyle(3);
    hDataSigPre->SetLineWidth(5);

    hDataSigPost->SetLineColor(redLine);
    hDataSigPost->SetLineStyle(2);
    hDataSigPost->SetLineWidth(5);

    hDataBkgPre->SetLineColor(blueLine);
    hDataBkgPre->SetLineStyle(3);
    hDataBkgPre->SetLineWidth(5);

    hDataBkgPost->SetLineColor(blueLine);
    hDataBkgPost->SetLineStyle(2);
    hDataBkgPost->SetLineWidth(5);

    for (TH1F* h : {hSigPre,hSigPost,hBkgPre,hBkgPost,hDataSigPre,hDataSigPost,hDataBkgPre,hDataBkgPost}) {
        h->SetFillStyle(0);
        h->SetMarkerStyle(0);
    }

    hBkgPre->SetMinimum(yminPlot);
    hBkgPre->SetMaximum(ymaxPlot);
    hBkgPre->GetYaxis()->SetTitle("Events");
    hBkgPre->GetXaxis()->SetLabelSize(0.045);
    hBkgPre->GetXaxis()->SetLabelOffset(0.01);
    hBkgPre->GetXaxis()->LabelsOption("d");
    hBkgPre->GetYaxis()->SetLabelSize(0.045);
    hBkgPre->GetXaxis()->SetTitleSize(0.055);
    hBkgPre->GetXaxis()->SetTitleOffset(1.6);

    hBkgPre->Draw("HIST ][");
    hSigPre->Draw("HIST SAME ][");
    hBkgPost->Draw("HIST SAME ][");
    hSigPost->Draw("HIST SAME ][");

    if (hasDataSig) {
        hDataSigPre->Draw("HIST SAME ][");
        hDataSigPost->Draw("HIST SAME ][");
    }

    if (hasDataBkg) {
        hDataBkgPre->Draw("HIST SAME ][");
        hDataBkgPost->Draw("HIST SAME ][");
    }

    DrawATLASInternal(0.16, 0.83, 0.055);
    DrawPlotTitle(RegionTitle(region));

    TLegend* leg = new TLegend(0.16, 0.74, 0.45, 0.81);
    leg->SetNColumns(2);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextFont(42);
    leg->SetTextSize(0.026);
    leg->SetMargin(0.18);

    leg->AddEntry(hSigPre,      "sig pre-BDT",          "l");
    leg->AddEntry(hSigPost,     "sig post-BDT",         "l");
    leg->AddEntry(hBkgPre,      "bkg pre-BDT",          "l");
    leg->AddEntry(hBkgPost,     "bkg post-BDT",         "l");

    leg->Draw();

    if (hasPR2PR3){
        TLegend* leg2 = new TLegend(0.45, 0.74, 0.88, 0.81);
        leg2->SetNColumns(2);
        leg2->SetBorderSize(0);
        leg2->SetFillStyle(0);
        leg2->SetTextFont(42);
        leg2->SetTextSize(0.026);
        leg2->SetMargin(0.18);

        leg2->AddEntry(hDataSigPre,      "pR2pR3 sig pre-NN",          "l");
        leg2->AddEntry(hDataSigPost,     "pR2pR3 sig post-NN",         "l");
        leg2->AddEntry(hDataBkgPre,      "pR2pR3 bkg pre-NN",          "l");
        leg2->AddEntry(hDataBkgPost,     "pR2pR3 bkg post-NN",         "l");

        leg2->Draw();
    }

    gPad->RedrawAxis();

    EnsureDir(outDir);

    std::string outPng = std::string(outDir) + "/" + region + ".png";
    EnsureParentDirForFile(outPng);
    c->SaveAs(outPng.c_str());

    std::cout << "[OK] Wrote: " << outPng << "\n";
}

// ------------------------------------------------------------
// For QG tagger yields files
// ------------------------------------------------------------

std::vector<YieldData> ReadYieldFileMultiSample(const char* txtFile)
{
    std::vector<YieldData> out;

    std::ifstream fin(txtFile);
    if (!fin.is_open()) {
        std::cerr << "[ERROR] Could not open " << txtFile << "\n";
        return out;
    }

    std::vector<std::string> regionNames;
    YieldData current;

    std::string line;
    bool inRegionOrder = false;
    bool haveSample = false;

    auto pushCurrent = [&]() {
        if (!haveSample) return;

        current.region_names = regionNames;

        bool sizesOK =
            (current.signal_pre.size()  == current.signal_post.size()) &&
            (current.signal_pre.size()  == current.bkg_pre.size()) &&
            (current.signal_pre.size()  == current.bkg_post.size()) &&
            (!current.signal_pre.empty());

        if (!sizesOK) return;

        const size_t n = current.signal_pre.size();

        if (current.pR2pR3_signal_pre.empty())  current.pR2pR3_signal_pre.assign(n, 0.0);
        if (current.pR2pR3_signal_post.empty()) current.pR2pR3_signal_post.assign(n, 0.0);
        if (current.pR2pR3_bkg_pre.empty())     current.pR2pR3_bkg_pre.assign(n, 0.0);
        if (current.pR2pR3_bkg_post.empty())    current.pR2pR3_bkg_post.assign(n, 0.0);

        current.ok = true;
        out.push_back(current);
    };

    while (std::getline(fin, line)) {
        std::string t = Trim(line);

        if (StartsWith(t, "Region order:")) {
            inRegionOrder = true;
            continue;
        }

        if (inRegionOrder) {
            if (StartsWith(t, "Sample:")) {
                inRegionOrder = false;
            } else if (!t.empty()) {
                size_t arrow = t.find("->");
                if (arrow != std::string::npos) {
                    regionNames.push_back(Trim(t.substr(arrow + 2)));
                    continue;
                }
            }
        }

        if (StartsWith(t, "Sample:")) {
            pushCurrent();

            current = YieldData();
            current.sample = Trim(t.substr(std::string("Sample:").size()));
            haveSample = true;
            continue;
        }

        if (!haveSample) continue;

        if (ParseVectorLine(t, "signal_pre", current.signal_pre)) continue;
        if (ParseVectorLine(t, "signal_post", current.signal_post)) continue;
        if (ParseVectorLine(t, "bkg_pre", current.bkg_pre)) continue;
        if (ParseVectorLine(t, "bkg_post", current.bkg_post)) continue;

        if (ParseVectorLine(t, "pR2pR3_signal_pre", current.pR2pR3_signal_pre)) continue;
        if (ParseVectorLine(t, "pR2pR3_signal_post", current.pR2pR3_signal_post)) continue;
        if (ParseVectorLine(t, "pR2pR3_bkg_pre", current.pR2pR3_bkg_pre)) continue;
        if (ParseVectorLine(t, "pR2pR3_bkg_post", current.pR2pR3_bkg_post)) continue;
    }

    pushCurrent();
    fin.close();

    return out;
}

// ------------------------------------------------------------
// Read all txt files in a directory
// ------------------------------------------------------------

std::vector<YieldData> ReadAllYieldFiles(const char* inputDir = ".")
{
    TSystemDirectory dir(inputDir, inputDir);
    TList* files = dir.GetListOfFiles();

    std::vector<YieldData> allData;

    if (!files) {
        std::cerr << "[ERROR] Could not read directory: " << inputDir << "\n";
        return allData;
    }

    std::vector<std::string> txtFiles;

    TIter next(files);
    while (TObject* obj = next()) {
        TSystemFile* file = dynamic_cast<TSystemFile*>(obj);
        if (!file) continue;
        if (file->IsDirectory()) continue;

        std::string name = file->GetName();
        if (EndsWith(name, "_yield_lists.txt")) {
            txtFiles.push_back(std::string(inputDir) + "/" + name);
        }
    }

    if (txtFiles.empty()) {
        std::cerr << "[ERROR] No *_yield_lists.txt files found in " << inputDir << "\n";
        return allData;
    }

    std::sort(txtFiles.begin(), txtFiles.end(),
              [](const std::string& a, const std::string& b) {
                  std::string sa = StripYieldSuffix(gSystem->BaseName(a.c_str()));
                  std::string sb = StripYieldSuffix(gSystem->BaseName(b.c_str()));
                  return PrefixSort(sa, sb);
              });

    std::cout << "Found txt files:\n";
    for (const auto& f : txtFiles) {
        std::cout << "  " << f << "\n";
    }
    std::cout << std::endl;

    for (const auto& f : txtFiles) {
        YieldData yd = ReadYieldFile(f.c_str());
        if (yd.ok) allData.push_back(yd);
    }

    return allData;
}

// ------------------------------------------------------------
// Main driver
// ------------------------------------------------------------

void makeYieldStepPlotsAll(const char* inputDir = ".",
                           const char* outDir = "YieldStepPlots")
{
    std::vector<YieldData> allData = ReadAllYieldFiles(inputDir);
    if (allData.empty()) return;

    std::vector<std::string> masterRegions = GetMasterRegionOrder();

    std::cout << "==================================================\n";
    std::cout << "Making step yield plots for all regions\n";
    std::cout << "==================================================\n";

    for (const auto& region : masterRegions) {
        MakeOneRegionPlot(allData, region, outDir);
    }
}

// ------------------------------------------------------------
// QG driver
// ------------------------------------------------------------

// ------------------------------------------------------------
// QG driver
// ------------------------------------------------------------

// ------------------------------------------------------------
// QG driver: make one plot per QG yield txt file
// ------------------------------------------------------------

void makeQGYieldStepPlotsAll(const char* inputDir = "YieldsLists_QG",
                             const char* outDir = "YieldStepPlots_QG",
                             const char* selection = "ptJJ_G200")
{
    TSystemDirectory dir(inputDir, inputDir);
    TList* files = dir.GetListOfFiles();

    if (!files) {
        std::cerr << "[ERROR] Could not read directory: " << inputDir << "\n";
        return;
    }

    TIter next(files);
    while (TObject* obj = next()) {
        TSystemFile* file = dynamic_cast<TSystemFile*>(obj);
        if (!file) continue;
        if (file->IsDirectory()) continue;

        std::string name = file->GetName();

        if (!EndsWith(name, "_yield_lists.txt")) continue;

        std::string fullPath = std::string(inputDir) + "/" + name;

        std::vector<YieldData> oneFileData = ReadYieldFileMultiSample(fullPath.c_str());
        if (oneFileData.empty()) {
            YieldData yd = ReadYieldFile(fullPath.c_str());
            if (yd.ok) oneFileData.push_back(yd);
        }

        if (oneFileData.empty()) {
            std::cerr << "[WARN] No valid yield data in " << fullPath << "\n";
            continue;
        }

        std::string groupName = StripYieldSuffix(name);
        std::string thisOutDir = std::string(outDir) + "/" + groupName;

        std::cout << "\nMaking QG plot for: " << groupName << "\n";

        MakeOneRegionPlot(oneFileData, selection, thisOutDir.c_str(), true);
    }
}