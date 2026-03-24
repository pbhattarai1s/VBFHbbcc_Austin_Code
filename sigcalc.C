#include <TFile.h>
#include <TTree.h>
#include <TH1D.h>
#include <TMath.h>
#include <iostream>
#include <cmath>
#include <string>
#include <TGraph.h>
#include <TCanvas.h>
#include <TPaveText.h>
#include <TString.h>
#include <TLatex.h>

double getWeightedYield(TTree* t, const std::string& expr)
{
    t->Draw("1", expr.c_str(), "goff");
    Long64_t n = t->GetSelectedRows();
    Double_t* w = t->GetW();  // per-row weights (pointer)

    double sumW = 0.0;
    for (Long64_t i = 0; i < n; ++i) sumW += w[i];
    return sumW;
}

void sigcalc(){

    // Resolved pTBB > 450 GeV
    const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/ResolvedVBF/Resolved77/Resolved77_AdaBoost_default_ptBB_G450.root";
    //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/ResolvedVBF/Resolved77/Resolved77_GradBoost_default_ptBB_G450.root";
    //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/ResolvedVBF/Resolved1b/Resolved1b_AdaBoost_default_ptBB_G450.root";
    //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/ResolvedVBF/Resolved1b/Resolved1b_GradBoost_default_ptBB_G450.root";
  
    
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
    //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/BoostedVBF/ptJJ_250_450/Boosted0_AdaBoost_default_ptJJ_250_450.root";
    //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/BoostedVBF/ptJJ_250_450/Boosted50_AdaBoost_default_ptJJ_250_450.root";
    //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/BoostedVBF/ptJJ_250_450/Boosted60_AdaBoost_default_ptJJ_250_450.root";
    //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/BoostedVBF/ptJJ_250_450/Boosted70_AdaBoost_default_ptJJ_250_450.root";
    //const char* TMVA_FILE = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/TMVA_workspace/trainings/trees/BoostedVBF/ptJJ_250_450/Boosted80_AdaBoost_default_ptJJ_250_450.root";

    const char* tree_path = "dataset/TestTree";

    const char* mBB_branch = "mBB";
    const char* BDT_branch = "BDT";
    const char* weight = "eventWeight";

    const double BDT_score  = 1.0;
    const double yield_corr = 2.0; 

    const int sig_ID = 0; // signal ID in TMVA Tree
    const int bkg_ID = 1; // background ID in TMVA Tree

    const double LOWBIN  = 100000.0;
    const double MIDBIN  = 140000.0;
    const double HIGHBIN = 200000.0;
    
    TFile* f = TFile::Open(TMVA_FILE);
    if(!f || f->IsZombie()){
        std::cerr << "[ERROR] Cannot find file: " << TMVA_FILE << "\n";
        return;
    }
    else {
        std::cout << "[INFO] Successfully found input file, opening: " << TMVA_FILE << "\n";
    }

    TTree* t = dynamic_cast<TTree*>(f->Get(tree_path));
    if(!t){
        std::cerr << "[ERROR] Tree not found." << "\n";
        return;
    }
    else{
        std::cout << "[INFO] Successfully found tree " << tree_path << "\n";
    }

    std::string signal_inclusive = "(" + std::string(mBB_branch) + ">=" + std::to_string(LOWBIN) +
                                    " && " + std::string(mBB_branch) + "<=" + std::to_string(MIDBIN) +
                                    ")";

    std::string bkg_inclusive =    "(" + std::string(mBB_branch) + ">=" + std::to_string(MIDBIN) +
                                    " && " + std::string(mBB_branch) + "<" + std::to_string(HIGHBIN) +
                                    ")";
    
    std::string signal_BDT_cut =    "(" + std::string(mBB_branch) + ">=" + std::to_string(LOWBIN) +
                                    " && " + std::string(mBB_branch) + "<=" + std::to_string(MIDBIN) +
                                    " && " + std::string(BDT_branch) + ">" + std::to_string(BDT_score) +
                                    ")";

    std::string bkg_BDT_cut =       "(" + std::string(mBB_branch) + ">=" + std::to_string(MIDBIN) +
                                    " && " + std::string(mBB_branch) + "<" + std::to_string(HIGHBIN) +
                                    " && " + std::string(BDT_branch) + ">" + std::to_string(BDT_score) +
                                    ")";

    std::string sigExp_inclusive = std::to_string(yield_corr) + "*" + std::string(weight) + "*(" + signal_inclusive + " && classID==" + std::to_string(sig_ID) + ")";
    std::string bkgExp_inclusive = std::to_string(yield_corr) + "*" + std::string(weight) + "*(" + bkg_inclusive + " && classID==" + std::to_string(bkg_ID) + ")";
    std::string sigExp_BDT_cut =   std::to_string(yield_corr) + "*" + std::string(weight) + "*(" + signal_BDT_cut + " && classID==" + std::to_string(sig_ID) + ")";
    std::string bkgExp_BDT_cut =   std::to_string(yield_corr) + "*" + std::string(weight) + "*(" + bkg_BDT_cut + " && classID==" + std::to_string(bkg_ID) + ")";

    std::cout << "[INFO] Signal with no BDT cut: " << sigExp_inclusive << "\n";
    std::cout << "[INFO] Background with no BDT cut: " << bkgExp_inclusive << "\n";
    std::cout << "[INFO] Signal with a BDT cut: " << sigExp_BDT_cut << "\n";
    std::cout << "[INFO] Background with a BDT cut: " << bkgExp_BDT_cut << "\n";

    Long64_t numSigSel = t->Draw("1", sigExp_inclusive.c_str(), "goff");
    Long64_t numBkgSel = t->Draw("1", bkgExp_inclusive.c_str(), "goff");
    Long64_t numSigSel_BDT_cut = t->Draw("1", sigExp_BDT_cut.c_str(), "goff");
    Long64_t numBkgSel_BDT_cut = t->Draw("1", bkgExp_BDT_cut.c_str(), "goff");
    
    double S_inclusive     = getWeightedYield(t, sigExp_inclusive); 
    double B_inclusive     = getWeightedYield(t, bkgExp_inclusive);
    double S_BDT           = getWeightedYield(t, sigExp_BDT_cut);
    double B_BDT           = getWeightedYield(t, bkgExp_BDT_cut);

    double sumw2S_inclusive = 0.0;
    double sumw2B_inclusive = 0.0;
    double sumw2S_BDT = 0.0;
    double sumw2B_BDT = 0.0;

    float mBB = 0.f, BDT = 0.f, w = 1.f;
    int classID = -99999;

    t->SetBranchStatus("*", 0);
    t->SetBranchStatus(mBB_branch, 1);
    t->SetBranchStatus(BDT_branch, 1);
    t->SetBranchStatus(weight, 1);
    t->SetBranchStatus("classID", 1);

    t->SetBranchAddress(mBB_branch, &mBB);
    t->SetBranchAddress(BDT_branch, &BDT);
    t->SetBranchAddress(weight, &w);
    t->SetBranchAddress("classID", &classID);

    Long64_t nTot = t->GetEntries();
    for (Long64_t i = 0; i < nTot; ++i){
        t->GetEntry(i);

        const double wc = yield_corr * static_cast<double>(w);

        // Inclusive regions 
        bool inSigInc = (mBB >= LOWBIN && mBB <= MIDBIN);
        bool inBkgInc = (mBB >= MIDBIN && mBB <= HIGHBIN);

        if (inSigInc && classID == sig_ID) sumw2S_inclusive += wc * wc;
        if (inBkgInc && classID == bkg_ID) sumw2B_inclusive += wc * wc;

        // BDT-cut regions
        bool passBDT = (BDT > BDT_score);
        if (passBDT){
            if (inSigInc && classID == sig_ID) sumw2S_BDT += wc * wc;
            if (inBkgInc && classID == bkg_ID) sumw2B_BDT += wc * wc;
        }
    }

    t->SetBranchStatus("*", 1);

    double errS_inclusive = std::sqrt(sumw2S_inclusive);
    double errB_inclusive = std::sqrt(sumw2B_inclusive);
    double errS_BDT = std::sqrt(sumw2S_BDT);
    double errB_BDT = std::sqrt(sumw2B_BDT);

    // ------------------------------------------------------------
    // Significance printer
    // ------------------------------------------------------------
    auto print_sig = [](const std::string& label, double S, double B){
        double Z_sb  = (B > 0.0) ? S / std::sqrt(B) : 0.0;

        std::cout << "\n[" << label << "]\n";
        std::cout << "  S = " << S << "\n";
        std::cout << "  B = " << B << "\n";
        std::cout << "  S/sqrt(B)   = " << Z_sb << "\n";
        if (B < 0.0){
            std::cout << "  [WARNING] Background yield is negative. Check weights/sign conventions.\n";
        }
    };

    // ------------------------------------------------------------
    // Output summary
    // ------------------------------------------------------------
    std::cout << "\n========== COUNTS ==========\n";
    std::cout << "Inclusive selected rows (unweighted): S=" << numSigSel
              << ", B=" << numBkgSel << "\n";
    std::cout << "BDT-cut selected rows (unweighted):   S=" << numSigSel_BDT_cut
              << ", B=" << numBkgSel_BDT_cut << "\n";

    std::cout << "Inclusive weighted yields: S=" << S_inclusive << " +/- " << errS_inclusive
              << ", B=" << B_inclusive << " +/- " << errB_inclusive << "\n";
    std::cout << "BDT-cut weighted yields:   S=" << S_BDT << " +/- " << errS_BDT
              << ", B=" << B_BDT << " +/- " << errB_BDT << "\n";
    std::cout << "============================\n";

    print_sig("Inclusive (S:100-140, B:140-200)", S_inclusive, B_inclusive);
    print_sig("BDT cut (S:100-140, B:140-200)",   S_BDT, B_BDT);

    // ------------------------------------------------------------
    // Scan significance vs BDT cut (explicit, no lambdas)
    // ------------------------------------------------------------
    const int nSteps = 1000;     // 0.00 -> 1.00 in 0.01 steps
    const double bdtMin = -1;  // if your BDT is [-1,1], change to -1.0
    const double bdtMax = 1;
    const double step = (bdtMax - bdtMin) / (nSteps - 1);

    TGraph* gSigVsBDT = new TGraph();
    gSigVsBDT->SetName("gSigVsBDT");

    double bestZ = -1.0;
    double bestCut = -999.0;
    double bestS = 0.0;
    double bestB = 0.0;

    for (int i = 0; i < nSteps; ++i) {
        double cut = bdtMin + i * step;

        // Rebuild expressions at this cut (same structure as your current code)
        std::string signal_BDT_scan =
            "(" + std::string(mBB_branch) + ">=" + std::to_string(LOWBIN) +
            " && " + std::string(mBB_branch) + "<=" + std::to_string(MIDBIN) +
            " && " + std::string(BDT_branch) + ">" + std::to_string(cut) +
            ")";

        std::string bkg_BDT_scan =
            "(" + std::string(mBB_branch) + ">=" + std::to_string(MIDBIN) +
            " && " + std::string(mBB_branch) + "<=" + std::to_string(HIGHBIN) +
            " && " + std::string(BDT_branch) + ">" + std::to_string(cut) +
            ")";

        std::string sigExp_BDT_scan =
            std::to_string(yield_corr) + "*" + std::string(weight) + "*(" +
            signal_BDT_scan + " && classID==" + std::to_string(sig_ID) + ")";

        std::string bkgExp_BDT_scan =
            std::to_string(yield_corr) + "*" + std::string(weight) + "*(" +
            bkg_BDT_scan + " && classID==" + std::to_string(bkg_ID) + ")";

        // Weighted yields at this cut
        double S_scan = getWeightedYield(t, sigExp_BDT_scan);
        double B_scan = getWeightedYield(t, bkgExp_BDT_scan);

        // Significance
        double Z_scan = 0.0;
        if (B_scan > 0.0) Z_scan = S_scan / std::sqrt(B_scan);

        gSigVsBDT->SetPoint(i, cut, Z_scan);

        if (Z_scan > bestZ) {
            bestZ = Z_scan;
            bestCut = cut;
            bestS = S_scan;
            bestB = B_scan;
        }
    }

    std::cout << "\n========== BDT SCAN RESULT ==========\n";
    std::cout << "Best cut: BDT > " << bestCut << "\n";
    std::cout << "S at best cut = " << bestS << "\n";
    std::cout << "B at best cut = " << bestB << "\n";
    std::cout << "Best S/sqrt(B) = " << bestZ << "\n";
    std::cout << "=====================================\n";

    TCanvas* c_scan = new TCanvas("c_scan", "S/sqrt(B) vs BDT cut", 900, 700);
    gSigVsBDT->SetTitle("S/#sqrt{B} vs BDT cut;BDT cut;S/#sqrt{B}");
    gSigVsBDT->SetLineColor(kBlue);
    gSigVsBDT->SetLineWidth(2);
    gSigVsBDT->Draw("AL");  // line only
    gPad->Update();
    gSigVsBDT->GetXaxis()->SetLimits(-1, 1);

    // ATLAS Internal on left
    TLatex latex;
    latex.SetNDC();
    latex.SetTextFont(72);          // ATLAS font
    latex.SetTextSize(0.045);
    latex.DrawLatex(0.14, 0.85, "ATLAS");

    TLatex latex2;
    latex2.SetNDC();
    latex2.SetTextFont(42);         // regular font
    latex2.SetTextSize(0.045);
    latex2.DrawLatex(0.27, 0.85, "Internal");

    TLatex latex3;
    latex3.SetNDC();
    latex3.SetTextFont(42);      
    latex3.SetTextSize(0.04);
    latex3.DrawLatex(0.14, 0.81, "Resolved77 VBF Trigger AB (D) Model");
    //latex3.DrawLatex(0.14, 0.81, "Resolved77 VBF Trigger GB (D) Model");
    //latex3.DrawLatex(0.14, 0.81, "Resolved77 1b Triggers AB (D) Model");
    //latex3.DrawLatex(0.14, 0.81, "Resolved77 1b Triggers GB (D) Model");

    // Box in NDC coordinates: (x1,y1) to (x2,y2)
    TPaveText* statsBox = new TPaveText(0.14, 0.63, 0.42, 0.76, "NDC");
    statsBox->SetFillColor(0);   // transparent/white
    statsBox->SetFillStyle(1001);
    statsBox->SetBorderSize(1);
    statsBox->SetTextAlign(12);  // left aligned
    statsBox->SetTextSize(0.03);

    statsBox->AddText(Form("Best BDT cut: > %.3f", bestCut));
    statsBox->AddText(Form("Best S/#sqrt{B}: %.4f", bestZ));
    statsBox->AddText(Form("S = %.3f, B = %.3f", bestS, bestB));

    statsBox->Draw();

    c_scan->SaveAs("sig_vs_bdt_Resolved77_AdaBoost_ptBB_G450.png");
    //c_scan->SaveAs("sig_vs_bdt_Resolved77_GradBoost_ptBB_G450.png");
    //c_scan->SaveAs("sig_vs_bdt_Resolved771b_AdaBoost_ptBB_G450.png");
    //c_scan->SaveAs("sig_vs_bdt_Resolved771b_GradBoost_ptBB_G450.png");

    //c_scan->SaveAs("sig_vs_bdt_Boosted0_ptBB_G450.png");
    //c_scan->SaveAs("sig_vs_bdt_Boosted50_ptBB_G450_test.png");
    //c_scan->SaveAs("sig_vs_bdt_Boosted60_ptBB_G450.png");
    //c_scan->SaveAs("sig_vs_bdt_Boosted70_ptBB_G450.png");
    //c_scan->SaveAs("sig_vs_bdt_Boosted80_ptBB_G450.png");

    //c_scan->SaveAs("sig_vs_bdt_Boosted0_ptJJ_G450.png");
    //c_scan->SaveAs("sig_vs_bdt_Boosted50_ptJJ_G450.png");
    //c_scan->SaveAs("sig_vs_bdt_Boosted60_ptJJ_G450.png");
    //c_scan->SaveAs("sig_vs_bdt_Boosted70_ptJJ_G450.png");
    //c_scan->SaveAs("sig_vs_bdt_Boosted80_ptJJ_G450.png");

    //c_scan->SaveAs("sig_vs_bdt_Boosted0_ptBB_250_450.png");
    //c_scan->SaveAs("sig_vs_bdt_Boosted50_ptBB_250_450.png");
    //c_scan->SaveAs("sig_vs_bdt_Boosted60_ptBB_250_450.png");
    //c_scan->SaveAs("sig_vs_bdt_Boosted70_ptBB_250_450.png");
    //c_scan->SaveAs("sig_vs_bdt_Boosted80_ptBB_250_450.png");

    //c_scan->SaveAs("sig_vs_bdt_Boosted0_ptJJ_250_450.png");
    //c_scan->SaveAs("sig_vs_bdt_Boosted50_ptJJ_250_450.png");
    //c_scan->SaveAs("sig_vs_bdt_Boosted60_ptJJ_250_450.png");
    //c_scan->SaveAs("sig_vs_bdt_Boosted70_ptJJ_250_450.png");
    //c_scan->SaveAs("sig_vs_bdt_Boosted80_ptJJ_250_450.png");

    f->Close();


}
