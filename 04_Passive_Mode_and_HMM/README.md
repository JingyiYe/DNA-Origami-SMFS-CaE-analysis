# Passive-mode HMM analysis and contour-length conversion

From the repository root, add `03\_Force\_Ramp\_Analysis` and `04\_Passive\_Mode\_and\_HMM` to the MATLAB path. The first contains `FilterAndDecimate.m` and `XWLCContour.m`. For fitting, configure MATLAB's Python interface with NumPy and hmmlearn 0.2.8, and install Curve Fitting Toolbox and Statistics and Machine Learning Toolbox.

## From calibrated traces to fitted states

1. Select intervals with `hires\_passive\_processing` and extract them with `hires\_passive\_split`. These produce `\*\_bounds.mat` and `\*\_split.mat`. Ten-point averages aid visual selection. Use the original 2,500-Hz observations for fitting.
2. Use `isomerization\_split` only when kinetic regimes need separate analysis.
3. In `pyHMM\_oneMolecule.m`, set `minN` and `maxN` for the observable states. Both default to 3. To compare two through four states, set them to 2 and 4. The script calls `pyHMM2` and `hmm\_lifetimes\_n\_v2` and saves `\*\_pyfit.mat`.
4. Run `AnalyzeStates\_v3` on a saved fit to plot the first trajectory, state-resolved force distributions and dwell-time survival curves (Supplementary Fig. 9).

The main Bell plot uses states 1 and 2. The optional `pyHMM\_oneMolecule23.m` requires at least three states and plots states 2 and 3. Use separate working directories for the two runs to avoid overwriting results. `basicHMM.m` and `varycolor.m` are optional utilities.

## From fitted forces to residue counts

`DO\_forceToAA(Fu, Fi, N)` returns the estimated folded residue count for state force `Fi` relative to unfolded force `Fu`, both in pN. See the [worked example](../README.md#reproduce-supplementary-table-8) and Supplementary Note 1.

Check the state labels and dwell definitions before comparing kinetic fits. The original kinetics routine uses elapsed sample intervals, while the visualization counts both endpoints and reports milliseconds.

