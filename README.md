# DNA-Origami-SMFS-CaE-analysis

Analysis code accompanying the protocol **DNA origami-enhanced single-molecule force spectroscopy with AlphaFold-assisted structural interpretation**.

This repository contains MATLAB and Python scripts and a Google Colab notebook for optical-tweezers calibration, mechanical characterization of DNA handles, force-ramp and passive-mode analysis of calerythrin (CaE), contour-length and residue-count estimation, and AF-Cluster-based structural interpretation of CaE and its truncated constructs (CaE234 and CaE34).

## Repository contents

```text
DNA-Origami-SMFS-CaE-analysis/
├── README.md
├── WorkedExample.m
├── LICENSE
├── 01_Optical_tweezers_calibration/
│   ├── README.md
│   ├── Calibrate.m
│   ├── Calibrate_AverageCalibration.m
│   └── MakeOffsetFiles_Batch.m
├── 02_Handle_Characterization/
│   ├── README.md
│   ├── OD_FEC_Fitting.m
│   └── dsDNA_FEC_Fitting.m
├── 03_Force_Ramp_Analysis/
│   ├── README.md
│   ├── hires_pull_processing.m
│   ├── FindRampBoundariesMini.m
│   ├── FindRampCycles.m
│   ├── unfold_finder.m
│   ├── FilterAndDecimate.m
│   └── XWLCContour.m
├── 04_Passive_Mode_and_HMM/
│   ├── README.md
│   ├── hires_passive_processing.m
│   ├── hires_passive_split.m
│   ├── isomerization_split.m
│   ├── pyHMM_oneMolecule.m
│   ├── pyHMM_oneMolecule23.m
│   ├── pyHMM2.m
│   ├── hmm_lifetimes_n_v2.m
│   ├── AnalyzeStates_v3.m
│   ├── DO_forceToAA.m
│   ├── basicHMM.m
│   └── varycolor.m
└── 05_AF-Cluster_and_Structural_Analysis/
    ├── README.md
    ├── AFcluster.ipynb
    ├── AFClusterAnalysisPlots.py
    └── AFcluster_postprocess.py
```

## Analysis workflow

| Module | Main function | Protocol reference |
| --- | --- | --- |
| [01. Optical-tweezers calibration](01_Optical_tweezers_calibration/README.md) | Power-spectrum-based trap calibration, averaging repeated calibrations and detector-offset correction using instrument-specific third-party MATLAB routines. | Box 3 |
| [02. Handle characterization](02_Handle_Characterization/README.md) | Fit protein-free DNA origami and dsDNA force–extension curves using the extensible rigid-rod and worm-like chain models, respectively. | Box 5; Supplementary Fig. 4; Supplementary Note 1 |
| [03. Force-ramp analysis](03_Force_Ramp_Analysis/README.md) | Process pulling trajectories, identify ramp cycles and unfolding events, and calculate contour-length increments. | Steps 55–68; Supplementary Note 1 |
| [04. Passive-mode and HMM analysis](04_Passive_Mode_and_HMM/README.md) | Select and segment passive-mode traces, fit hidden Markov models (HMMs), assign states, and analyze state lifetimes and kinetics. | Steps 69–78; Supplementary Note 2; Supplementary Fig. 9 |
| Contour-length conversion | [XWLCContour.m](03_Force_Ramp_Analysis/XWLCContour.m) provides the WLC calculation used in force-ramp and passive-mode analysis. [DO_forceToAA.m](04_Passive_Mode_and_HMM/DO_forceToAA.m) converts state forces to estimated folded residue counts and contour-length changes, accounting for the compliance of the traps, DNA origami handles and unfolded polypeptide, including the unstructured tag/linker. | Supplementary Note 1; Step 98 |
| Worked example | Convert saved HMM mean forces to unfolded contour lengths and residue counts using the MATLAB example below. | Supplementary Note 1; Supplementary Table 8 |
| [05. AF-Cluster and structural analysis](05_AF-Cluster_and_Structural_Analysis/README.md) | Cluster multiple sequence alignments (MSAs), generate structural ensembles using AlphaFold2, and analyze pLDDT, Cα RMSD, pairwise Cα-distance PCA and structural ensembles. | Steps 79–91; Supplementary Figs. 10, 11 and 14 |

For AF-Cluster analysis, use [AFcluster.ipynb](05_AF-Cluster_and_Structural_Analysis/AFcluster.ipynb) in Google Colab with GPU acceleration. The prediction settings described in the protocol are AlphaFold2 `model_3_ptm`, three recycles and random seed 0, with the internal MSA gap filter (>25% gaps) implemented by AF-Cluster. The notebook uses `ClusterMSA.py` from the [original AF-Cluster repository](https://github.com/HWaymentSteele/AF_Cluster).

Use [AFClusterAnalysisPlots.py](05_AF-Cluster_and_Structural_Analysis/AFClusterAnalysisPlots.py) for downstream structural analysis and plotting. Set the construct name, predicted-structure directory, reference PDB and output directory before running the script. [AFcluster_postprocess.py](05_AF-Cluster_and_Structural_Analysis/AFcluster_postprocess.py) is an additional post-processing script with its own input-format and path requirements.

## Software requirements

The software environment reported in the protocol is:

| Analysis | Software |
| --- | --- |
| Optical-tweezers acquisition and local analysis | LabVIEW 2018; Windows 10 (64-bit); MATLAB R2022b |
| MATLAB toolboxes | Signal Processing Toolbox; Curve Fitting Toolbox; Statistics and Machine Learning Toolbox |
| HMM fitting | Python 3.10; hmmlearn 0.2.8; NumPy |
| Structural ensemble prediction | Google Colab (GPU runtime); ColabFold 1.5.2; MMseqs2; AlphaFold2; AF-Cluster |
| Structural post-processing | Python 3.10; MDTraj 1.9.9; scikit-learn 1.2.2; NumPy; SciPy; pandas; Matplotlib; seaborn |
| Structural visualization and interaction analysis | ChimeraX 1.7; ProteinTools web server |

The calibration scripts require the corresponding laboratory software, input formats and additional third-party MATLAB functions. The calibration-related dependencies include `GheCalibrate_ReadHighFreqFile`, `GheCalibrate_ProcessOneDetector`, `GheCalibrate_OrganizeResults`, `GheCalibrate_PlotFits`, `MakeOffsetFiles_InputParamDialog` and `MakeOffsetFiles_ProcessSingleFile`. These auxiliary functions must be obtained separately from the appropriate software source. The downstream example below starts from saved HMM results and does not require instrument calibration.

## Getting started

Clone the repository:

```bash
git clone https://github.com/JingyiYe/DNA-Origami-SMFS-CaE-analysis.git
cd DNA-Origami-SMFS-CaE-analysis
```

For MATLAB analysis, open the repository directory and add the following folders to the MATLAB path:

```matlab
addpath('01_Optical_tweezers_calibration', ...
        '02_Handle_Characterization', ...
        '03_Force_Ramp_Analysis', ...
        '04_Passive_Mode_and_HMM')
```

Configure MATLAB's Python interface (`pyenv`) to use an environment containing Python 3.10, NumPy and hmmlearn 0.2.8 before fitting HMMs. Install the relevant MATLAB toolboxes and Python packages for the selected workflow. For each workflow, follow the corresponding module README, use working copies of the data, and update the example input and output paths as needed.

The main passive-mode HMM fitting script defaults to three states; set `minN = 2` and `maxN = 4` when comparing models with two to four states, as described in Supplementary Note 2.

## Example data and worked example

The companion data record is available at **[figshare: 10.6084/m9.figshare.32861552](https://doi.org/10.6084/m9.figshare.32861552)**. The protocol describes representative experimental and computational datasets, including:

- `OD_N71_FEC.mat` and `dsDNA_N41_FEC.mat`: handle-only force–extension data underlying Supplementary Fig. 4.
- `6N80_10_split_pyfit.mat`: representative passive-mode dataset with saved HMM fitting results used in Supplementary Note 1.
- Representative CaE AF-Cluster input and output datasets.

The example data are distributed separately from the code repository. For the passive-mode example, place `6N80_10_split_pyfit.mat` in the repository root and run the following commands in MATLAB:

```matlab
addpath('03_Force_Ramp_Analysis','04_Passive_Mode_and_HMM')
load('6N80_10_split_pyfit.mat', 'results')

F = sort(results.mu{1,1}(:));
N = 177;
Fu = F(1);
N_folded = arrayfun(@(Fi) DO_forceToAA(Fu, Fi, N), F);
N_unfolded = N - N_folded;
Lc_unfolded = 0.36 .* N_unfolded;

T = table(F, Lc_unfolded, N_unfolded, N_folded, ...
    'VariableNames', {'Force_pN','ContourLength_nm', ...
                      'UnfoldedResidues','FoldedResidues'});
disp(T)
```

This example assumes a 177-residue CaE construct and uses the lowest-force state as the unfolded reference. The expected unfolded contour lengths in ascending force order are 63.720, 41.505, 32.169 and 12.708 nm, corresponding to Supplementary Table 8. The example demonstrates the conversion from saved HMM state mean forces; it does not refit the HMM from raw observations.

## License and attribution

The repository's own analysis code is distributed under the [MIT License](LICENSE). Third-party scripts, calibration routines and software retain their original authorship and license terms. AF-Cluster, ColabFold, AlphaFold2, MMseqs2, hmmlearn, MDTraj, scikit-learn, MATLAB and ChimeraX are available from their respective developers.

## Associated manuscript

Ye, J., Cañari-Chumpitaz, C. et al. *DNA origami-enhanced single-molecule force spectroscopy with AlphaFold-assisted structural interpretation*. Protocol manuscript. A full publication citation will be added after publication.

## Contact

For questions about the code or associated protocol, please contact Honglu Zhang (Shanghai Jiao Tong University, [z.hl@sjtu.edu.cn](mailto:z.hl@sjtu.edu.cn)).
