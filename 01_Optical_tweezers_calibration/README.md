# Optical-tweezers calibration

Box 3 describes the instrument-specific calibration. These third-party MATLAB routines require the matching laboratory software and data format. Set the global variables `rawDataPath` and `analysisPath` to the input and output directories.

1. Run `Calibrate.m` on high-frequency detector recordings (`.dat`) to write `cal\*.mat`. Check the sampling rate, bead radii, viscosity and temperature for the instrument.
2. Run `Calibrate\_AverageCalibration.m` on repeated calibrations and save the summary as `avCal.mat`.
3. Run `MakeOffsetFiles\_Batch.m` with the three-column batch list and associated offset recordings to generate detector-offset files.



The default calibration and offset sampling rates are 62,500 Hz and 2,500 Hz, respectively.

