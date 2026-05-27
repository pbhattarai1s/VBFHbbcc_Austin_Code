# Getting Started
To run a training, input your sig/bkg samples on lines 11-12, add your desired variables on line 17, and update your desired BDT settings on line 148 in `TMVA_Train_vbf.py`


# Running a training
```bash
setupATLAS
lsetup "root 6.36.02-x86_64-el9-gcc14-opt"
python TMVA_Train_vbf.py --selection <chosen_selection>
```
The selections that you can choose from: `ptBB_G200`, `ptBB_G250`, `ptBB_G300`, `ptBB_G450`, `ptBB_200_450`, `ptBB_250_450` `ptJJ_G200`, `ptJJ_G250`, `ptJJ_G300`,`ptJJ_G450`, `ptJJ_200_450`, `ptJJ_250_450`.

# Creating ROC Curves and Plotting Test Trees
Create a yaml file following the structure of `configs/Rxx_roc.yaml`. 
```bash
root -l -q 'multiROCdrawer.C("your_config.yaml")'
```

# Creating Classification Distributions fro Test Trees
Create a yaml file following the structure of `configs/Rxx_classifier.yaml`.
```bash
root -l -q 'classifierHist.C("your_config.yaml")'
```

# Calculating Z and Plotting vs BDT Cut 
`sigCalc.C` generates an output summary of inclusive and BDT-cut weighted yields as well as calculates S/sqrt(B) for a given input BDT cut. The script will also give you a summary of BDT cut with the largest value of S/sqrt(B) and plot S/sqrt(B) as a function of BDT cut from 0-1. Create a yaml file following the structure of `configs/Rxx_sigcalc.yaml`.
```bash
root -l -q 'sigCalc.C("your_config.yaml")'
```
`sigCalc_poly.C` does the same thing as `sigCalc.C` but now fits fourth order polynomial in the Higgs mass window. This does a better background estimation. Significance, Z, is now calculated using the small statisitcs forumla. For all trainings in a config:
```bash
root -l -q 'sigCalc_poly.C("path/to/config/yaml", "", "n")'
```
For a specific training and region:
```bash
root -l -q 'sigCalc_poly.C("path/to/config/yaml", "name_of_training_in_yaml_config", "n")'
```

For the bkg estimation, the third argument is the order of the poylnomial:
- n=1,2,3...

# (OLD) Generating mBB Histograms
Update trained model path and add best BDT cut from `sigcalc.C` into `BDT_hist.C`
```bash
root -l -q 'BDT_hist.C(true)'
root -l -q 'BDT_hist.C(false)'
```
The `false` flag computes the histograms with weight yields while the `true` flag computers the histograms with a normalization of 1 for signal and background entries.

# (NEW) Generating mBB Histograms
To generate mXX (XX=BB,CC) histograms, use `BDT_hist_poly.C`. This used a polynomial function to estimate the background in the Higgs mass window. The order of the polynomial currently is hardcoded but can be changed.

For bkg only histograms to see the polynomial fit and ignore the signal curve:
```bash
root -l
.L BDT_hist_poly.C+
BDT_hist_poly("path/to/config/yaml", "", "", "polN", true, true, "outdir")
```

To include the signal curve and add a ratio plot of S/B:
```bash
root -l
.L BDT_hist_poly.C+
BDT_hist_poly("path/to/config/yaml", "", "", "polN", true, false, "outdir")
```

The for functional arguments are:
- yaml config path
- selection name
- sample name
- polyOrder = choose polynomial eg. N=1,2,3,...
- normalization of entries = true
- bkg only = false
- outdir name


# Generating Yields Plots
`sigCalc.C` and `sigCalc_poly.C` both generate yields text files for each sample and region.
```bash
root -l
.L sigCalc_poly.C+
sigCalcListsAll("path/to/config/yaml", false, "outdir_name", "cut1,cut2,...", "n")
```
The last argument allows you to define the specific regions you would like generate yields for. The kRegions vector in `sigCalc_poly.C` defines a large list of regions, you can add or subtract from this. If you would like to run on all cuts listed in the vector, do:
```bash
sigCalcListsAll("path/to/config/yaml", false, "out_dir_name", "", "n")
```
The last argument allows you to choose the order of the polynomial used in estimating the background. The code will default to 4 if left blank.
- n = 1,2,3,...

If you want to generate all sig vs BDT plots and yields files, then set the second argument to `true`. To make the step plots, run:
```bash
root -l
.L YieldStepPlots.C+
makeYieldStepPlotsAll("path/to/yield/txts", "outdir_name")
```
If you are looking at the Quark Gluon tagging variables, use the `makeQGYieldStepPlotsAll` function in `sigCalc_poly.C`:
```bash
root -l
.L YieldStepPlots.C+
makeQGYieldStepPlotsAll("path/to/yield/txts", "outdir_name", "region")
```
This currently only takes one region as an argument; therefore, multiple regions must be ran one by one.