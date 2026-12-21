# Protein-free handle characterization

These MATLAB scripts fit the curves in Supplementary Fig. 4 using the models in Supplementary Note 1. They require Curve Fitting Toolbox. Place the two MAT files in this directory and run the following commands here.

```matlab
load('OD\_N71\_FEC.mat','f1','e1')
OD\_FEC\_Fitting
load('dsDNA\_N41\_FEC.mat','f1','e1')
dsDNA\_FEC\_Fitting
```

Both fits use 1.5–18 pN. The origami script subtracts the median force below 630 nm for this trace, then fits a 600-nm extensible rod. The dsDNA script averages five-point blocks and fits a 612-nm extensible worm-like chain with a force offset.

