# Getting Started
To run a training, input your sig/bkg samples on lines 11-12, add your desired variables on line 17, and update your desired BDT settings on line 148 in `TMVA_Train_vbf.py`


# Running a training
```bash
setupATLAS
lsetup "root 6.36.02-x86_64-el9-gcc14-opt"
python TMVA_Train_vbf.py
```

# Creating ROC Curves and Plotting Test Trees
Update test tree paths and labeling in `multiROCdrawer.C`
```bash
root -l -q multiROCdrawer.C
````

Update trained model path in `BDT_hist.C`
```bash
root -l -q BDT_hist.C
```

# Storage

ROC curves can be storage in the following space for convenience
```bash
plotting/ROC_plots/
```
