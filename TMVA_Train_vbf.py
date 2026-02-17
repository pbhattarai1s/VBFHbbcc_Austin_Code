#!/usr/bin/env python
# @(#)root/tmva $Id: TMVAClassification.py 38475 2011-03-17 10:46:00Z evt $
# ------------------------------------------------------------------------------ #
import sys    # exit
import time   # time accounting
import getopt # command line parser
import ROOT

# Default settings for command line arguments
DEFAULT_OUTFNAME         = "events.root"

################### Resolved ###################
#DEFAULT_INFNAMESIG           = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/ntuples/hight_pT_samples/MC23ad_vbfhbb_20260205_UB/MC23ad_vbfhbb_20260205_UB.root"
#DEFAULT_INFNAMEBACK          = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/ntuples/high_pT_samples/data2223/tree_data2223.root"
################### Boosted0 ####################
#DEFAULT_INFNAMESIG           = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/ntuples/boostedVBF/boosted0/tree_vbfhbb2223.root"
#DEFAULT_INFNAMEBACK          = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/ntuples/boostedVBF/boosted0/tree_data2223.root"
################### Boosted50 ###################
#DEFAULT_INFNAMESIG           = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/ntuples/boostedVBF/boosted50/tree_vbfhbb2223.root"
#DEFAULT_INFNAMEBACK          = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/ntuples/boostedVBF/boosted50/tree_data2223.root"
################### Boosted60 ###################
#DEFAULT_INFNAMESIG           = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/ntuples/boostedVBF/boosted60/tree_vbfhbb2223.root"
#DEFAULT_INFNAMEBACK          = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/ntuples/boostedVBF/boosted60/tree_data2223.root"
################### Boosted70 ###################
#DEFAULT_INFNAMESIG           = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/ntuples/boostedVBF/boosted70/tree_vbfhbb2223.root"
#DEFAULT_INFNAMEBACK          = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/ntuples/boostedVBF/boosted70/tree_data2223.root"
################### Boosted80 ###################
DEFAULT_INFNAMESIG           = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/ntuples/boostedVBF/boosted80/tree_vbfhbb2223.root"
DEFAULT_INFNAMEBACK          = "/eos/user/a/amullins/VBFHbbcc_FullRun3/high_pT_studies/ntuples/boostedVBF/boosted80/tree_data2223.root"

DEFAULT_TREE             = "Nominal"
DEFAULT_METHODS          = "BDT"

# For boosted VBF samples removed mBB_angle from variable list and add pTBB>450e3 selection requirement
VARIABLES             = ["mJJ","pTJJ","pTBB","pT_balance","nJets20pt_rap","dPhiBBJJ","NTrk500PVJ1","NTrk500PVJ2","centralMaxPt","GN2v01bBinB1","GN2v01bBinB2"]
SIG_SELECTION         = "pTBB>450e3 && eventWeight!=1"
BKG_SELECTION         = "pTBB>450e3 && eventWeight==1 && (mBB<100e3 || mBB>140e3)"
SPECTATORS            = ["mBB","eventWeight"]

# Print usage help ------------------------------------------------------------------
def usage():
    print(" ")

# Main routine
def main():
    try:
        # retrive command line options
        shortopts  = "m:i:t:o:vh?"
        longopts   = ["methods=", "inputfile=", "inputtrees=", "outputfile=", "verbose", "help", "usage"]
        opts, args = getopt.getopt( sys.argv[1:], shortopts, longopts )

    except getopt.GetoptError:
        usage()
        sys.exit(1)

    infnamesig     = DEFAULT_INFNAMESIG
    infnameback     = DEFAULT_INFNAMEBACK
    treeName = DEFAULT_TREE
    outfname    = DEFAULT_OUTFNAME
    methods     = DEFAULT_METHODS
    verbose     = False
    for o, a in opts:
        if o in ("-?", "-h", "--help", "--usage"):
            usage()
            sys.exit(0)
        elif o in ("-m", "--methods"):
            methods = a
        elif o in ("-i", "--inputfile"):
            infname = a
        elif o in ("-o", "--outputfile"):
            outfname = a
        elif o in ("-t", "--inputtrees"):
            treeName = a
        elif o in ("-v", "--verbose"):
            verbose = True

    # Print methods
    mlist = methods.replace(' ',',').split(',')
    # Import ROOT classes
    from ROOT import gSystem, gROOT, gApplication, TFile, TTree, TCut
    
    # check ROOT version, give alarm if 5.18 
    
    # Logon not automatically loaded through PyROOT (logon loads TMVA library) load also GUI
    gROOT.SetMacroPath( "./" )
    gROOT.Macro       ( "./TMVAlogon.C" )    
    gROOT.LoadMacro   ( "./TMVAGui.C" )
    
    # Import TMVA classes from ROOT
    from ROOT import TMVA

    # Output file
    outputFile = TFile( outfname, 'RECREATE' )
    
    # Create instance of TMVA factory (see TMVA/macros/TMVAClassification.C for more factory options)
    # All TMVA output can be suppressed by removing the "!" (not) in 
    # front of the "Silent" argument in the option string
#    factory = TMVA.Factory( "TMVAClassification", outputFile, 
#                            "!V:!Silent:Color:DrawProgressBar:Transformations=I;D;P;G,D:AnalysisType=Classification" )
    jobname =DEFAULT_OUTFNAME
    factory = TMVA.Factory( jobname.replace(".root", ""), outputFile, 
                            "!V:!Silent:Color:DrawProgressBar:Transformations=I:AnalysisType=Classification" ) # pascal
                            #"!V:!Silent:Color:DrawProgressBar:Transformations=I:AnalysisType=multiclass" ) # pascal

    # Set verbosity
    factory.SetVerbose( verbose )


    dataloader = TMVA.DataLoader("dataset")

    # Define the input variables that shall be used for the classifier training
    # note that you may also use variable expressions, such as: "3*var1/var2*abs(var3)"
    theCat1Vars = ""; theCat2Vars = ""; theCat3Vars = ""; 
    for var in VARIABLES:
        dataloader.AddVariable( var, 'F')
        theCat1Vars+=var+":"
        theCat2Vars+=var+":"
        theCat3Vars+=var+":"

    theCat1Vars=theCat1Vars.rstrip(":")
    theCat2Vars=theCat2Vars.rstrip(":")
    theCat3Vars=theCat3Vars.rstrip(":")

    # You can add so-called "Spectator variables", which are not used in the MVA training, 
    for spect in SPECTATORS:
        dataloader.AddSpectator( spect, spect)




    # open file
    inputSig = TFile.Open( infnamesig )
    inputBack = TFile.Open( infnameback )

    # Get the signal and background trees for training
    inputtreesig      = inputSig.Get( treeName )
    inputtreeback      = inputBack.Get( treeName )

    # Global event weights (see below for setting event-wise weights)
    signalWeight     = 1.0
    backgroundWeight = 1.0

    dataloader.AddTree    ( inputtreesig, "Signal",    1)
    dataloader.AddTree    ( inputtreeback, "Background",  1)

    dataloader.SetWeightExpression     ( "(eventWeight)", "Signal"   )
    dataloader.SetWeightExpression     ( "(eventWeight)", "Background"   )

    dataloader.AddCut     ( SIG_SELECTION+"&&1", "Signal"   )
    dataloader.AddCut     ( BKG_SELECTION+"&&1", "Background"   )

    if "kNN100" in mlist:
        factory.BookMethod( TMVA.Types.kKNN, "KNN100",
                "!V:H:nkNN=100:ScaleFrac=0.8:UseKernel=F:UseWeight=F:Trim=False:BalanceDepth=6" )
    
    if "kNN100trim" in mlist:
        factory.BookMethod( TMVA.Types.kKNN, "KNN100trim",
                "!V:H:nkNN=100:ScaleFrac=0.8:UseKernel=F:UseWeight=F:Trim=True:BalanceDepth=6" )
        
    if "likelihood" in mlist:
        factory.BookMethod( TMVA.Types.kLikelihood, "Likelihood","H:!V:" );
    
    if "BDT" in mlist:
        # Default Settings from TMVA User Guide
        #BDToptions = "!H:NTrees=1000:MinNodeSize=10:MaxDepth=10:BoostType=AdaBoost:AdaBoostBeta=0.15:SeparationType=GiniIndex:nCuts=100:PruneMethod=NoPruning:VerbosityLevel=Error"
        #factory.BookMethod(dataloader, TMVA.Types.kBDT, "BDT",BDToptions)
        
        # Default Grad Boost Settings from TMVA User Guide
        #BDToptions ="!H:!V:NTrees=1000:BoostType=Grad:Shrinkage=0.30:UseBaggedGrad:GradBaggingFraction=0.6:SeparationType=GiniIndex:nCuts=20:PruneMethod=CostComplexity:PruneStrength=50:MaxDepth=1"
        #factory.BookMethod(dataloader, TMVA.Types.kBDT, "BDT",BDToptions)
        
        # Optimized AdaBoost Settings
        BDToptions = "!H:NTrees=400:MinNodeSize=1:MaxDepth=4:BoostType=AdaBoost:AdaBoostBeta=0.15:SeparationType=GiniIndex:nCuts=100:PruneMethod=NoPruning:VerbosityLevel=Error"
        factory.BookMethod(dataloader, TMVA.Types.kBDT, "BDT",BDToptions)
        
        # Optimized Grad Boost Settings
        #BDToptions = "!H:NTrees=400:MinNodeSize=1:MaxDepth=2:BoostType=Grad:AdaBoostBeta=0.15:SeparationType=GiniIndex:nCuts=100:PruneMethod=NoPruning:VerbosityLevel=Error"
        #factory.BookMethod(dataloader, TMVA.Types.kBDT, "BDT",BDToptions)
        
    
    if "MLP" in mlist:
        MLPoptions = "H:!V:NeuronType=tanh:VarTransform=N:NCycles=600:HiddenLayers=N+5:TestRate=5:!UseRegulator";
        factory.BookMethod(dataloader, TMVA.Types.kMLP, "MLP",MLPoptions)
    if "FDA_GA" in mlist:
        FDAoptions = "H:!V:Formula=(0)+(1)*x0+(2)*x1+(3)*x2+(4)*x3:ParRanges=(-1,1);(-10,10);(-10,10);(-10,10);(-10,10):FitMethod=GA:PopSize=300:Cycles=3:Steps=20:Trim=True:SaveBestGen=1"
        factory.BookMethod(dataloader, TMVA.Types.kFDA, "FDA_GA",FDAoptions)
    if "PDEFoam" in mlist:
        PDEoptions = "!H:!V:TailCut=0.001:VolFrac=0.0666:nActiveCells=500:nSampl=2000:nBin=5:Nmin=100:Kernel=None:Compress=T"
        factory.BookMethod(dataloader, TMVA.Types.kPDEFoam, "PDEFoam",PDEoptions)

    # ---- Now you can tell the factory to train, test, and evaluate the MVAs. 
    # Train MVAs
    factory.TrainAllMethods()
    
    # Test MVAs
    factory.TestAllMethods()
    
    # Evaluate MVAs
    factory.EvaluateAllMethods()    
    
    # Save the output.
    outputFile.Close()
    
    
    # open the GUI for the result macros    
    #gROOT.ProcessLine( "TMVAGui(\"%s\")" % outfname )
    
    # keep the ROOT thread running
    #gApplication.Run() 

# ----------------------------------------------------------


if __name__ == "__main__":
    main()
