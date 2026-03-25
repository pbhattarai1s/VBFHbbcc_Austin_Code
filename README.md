# Getting Started
To run a training, input your sig/bkg samples on lines 11-12, add your desired variables on line 17, and update your desired BDT settings on line 148 in `TMVA_Train_vbf.py`


# Running a training
```bash
setupATLAS
lsetup "root 6.36.02-x86_64-el9-gcc14-opt"
python TMVA_Train_vbf.py --selection <chosen_selection>
```
The selections that you can choose from: `ptBB_G450`, `ptJJ_G450`, `ptBB_250_450`, `ptJJ_250_450`.

# Creating ROC Curves and Plotting Test Trees
Update test tree paths and labeling in `multiROCdrawer.C`
```bash
root -l -q multiROCdrawer.C
````

# Creating Classification Distributions fro Test Trees
Update test tree paths and labeling in `ClassifierD.C`
```bash
root -l -q ClassifierD.C
```

# Calculating S/sqrt(B) and Plotting vs BDT Cut
`sigcalc.C` generates an output summary of inclusive and BDT-cut weighted yields as well as calculates S/sqrt(B) for a given input BDT cut. The script will also give you a summary of BDT cut with the largest value of S/sqrt(B) and plot S/sqrt(B) as a function of BDT cut from 0-1.
```bash
root -l -q sigcalc.C
```

# Generating mBB Histogram
Update trained model path and add best BDT cut from `sigcalc.C` into `BDT_hist.C`
```bash
root -l -q 'BDT_hist.C(true)'
root -l -q 'BDT_hist.C(false)'
````
The `false` flag computes the histograms with weight yields while the `true` flag computers the histograms with a normalization of 1 for signal and background entries.
