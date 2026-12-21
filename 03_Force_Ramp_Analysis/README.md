# Force-ramp analysis

Use MATLAB with Signal Processing Toolbox (`filtfilt`) and Statistics and Machine Learning Toolbox (`refline`). Work on a copy of the calibrated pulling data. The handle-only example files have a different format.

1. Run `hires\_pull\_processing('CaE')` on MAT files containing `stepdata.time`, `stepdata.force` and `stepdata.extension` cell arrays. This writes `\*\_pull.mat`.
2. Run `FindRampBoundariesMini` on a processed file. Select one interval per file and press **e** to save the boundaries in that file.
3. Run `rip\_data = unfold\_finder()` on the annotated file. Inspect the assigned cycles and local fits. The analysis calls `FindRampCycles`, `FilterAndDecimate` and `XWLCContour`.

Each row of `rip\_data{fileIndex}{pullIndex}` gives the processed event index, force (pN), extension increment (nm) and contour-length increment (nm). Divide the last column by 0.36 nm per residue for the residue equivalent.

Check the acquisition settings before analysis. The boundary routine uses a 1,000-Hz constant for its search window. The protocol describes 2,500-Hz force traces. See Steps 55–68 and Supplementary Note 1.

