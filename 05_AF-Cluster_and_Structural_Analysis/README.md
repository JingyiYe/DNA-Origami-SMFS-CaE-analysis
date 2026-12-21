# AF-Cluster and structural analysis

Use a separate working directory for each construct (CaE, CaE234 or CaE34). See Steps 79–91 and Supplementary Figs. 10, 11 and 14.

1. Generate a full MSA with ColabFold/MMseqs2 and retain its `.a3m` file. Open [AFcluster.ipynb](AFcluster_v2.ipynb) in Google Colab and replace the example input path. The notebook calls `ClusterMSA.py` from [AF-Cluster](https://github.com/HWaymentSteele/AF_Cluster). Check that the local checkout is named `AFcluster` and contains `scripts/ClusterMSA.py`.
2. Run clustering and prediction. The notebook specifies `model\_3\_ptm`, three recycles and seed 0. Keep the subsampled MSAs, metadata, logs and output PDBs together. Save additional outputs required by Step 82, including predicted aligned errors, separately before the session ends.
3. Set `CONSTRUCT\_NAME`, `PDB\_DIR`, `REF\_PDB` and `OUTPUT\_DIR` in [AFClusterAnalysisPlots.py](AFClusterAnalysisPlots_v2.py). Use a reference with matching Cα positions. Run `python AFClusterAnalysisPlots.py` with NumPy, pandas, MDTraj, scikit-learn, Matplotlib and seaborn installed.
4. Inspect the CSV, pickle file and plots. The default PCA excludes uniform controls and the full-MSA reference. Record the variance ratios for all retained components from `explained\_var`. Use ChimeraX for superposition and ProteinTools for interaction analysis.

