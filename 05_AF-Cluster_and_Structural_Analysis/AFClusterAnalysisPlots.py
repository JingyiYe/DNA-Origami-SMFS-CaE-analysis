# -*- coding: utf-8 -*-
"""
Created on Wed Dec  2 09:43:44 2026

@author: ccana
"""

# -*- coding: utf-8 -*-
"""
CC_AFCluster_Analysis_Plots_v2.py

Analyze and visualize AF-Cluster structural ensembles for publication:
  1. Filter and summarize generated vs. retained PDB models.
  2. Extract per-residue C-alpha pLDDT scores and compute C-alpha RMSD to a reference structure.
  3. Perform PCA on all-pairs C-alpha contact distances and report explained variance.
  4. Optionally merge MSA cluster sizes from ClusterMSA.py metadata (*_cluster_metadata.tsv).
  5. Generate figures (PCA landscape, RMSD vs. pLDDT, RMSD distribution,
     and optional contact map) and export summary tables.

Author: Cristhian Canari-Chumpitaz
"""

from pathlib import Path
import numpy as np
import pandas as pd
import mdtraj as md
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import seaborn as sns
from sklearn.decomposition import PCA


# =============================================================================
# 1. CONFIGURATION (Edit paths and options for each construct)
# =============================================================================
CONSTRUCT_NAME = "CaE"

PDB_DIR = Path("C:/Users/ccana/Desktop/DNA Origami/AF-Cluster/CaE/output/content/output")
REF_PDB = Path(
    "C:/Users/ccana/Desktop/DNA Origami/AF-Cluster/CaE/CaE_d1f8c.result/"
    "CaE_d1f8c/CaE_d1f8c_unrelaxed_rank_001_alphafold2_ptm_model_3_seed_000.pdb"
)
OUTPUT_DIR = Path("C:/Users/ccana/Desktop/DNA Origami/AF-Cluster/CaE/analysis_v2")

# Optional: path to ClusterMSA.py metadata file (*_cluster_metadata.tsv) for MSA sizes
CLUSTER_METADATA_TSV = None  # e.g., Path(".../EX_cluster_metadata.tsv")

# Optional: path to contact map CSV for distance heatmap
CONTACT_MAP_CSV = None  # e.g., Path("C:/Users/ccana/Desktop/DNA Origami/CaE_contact_maps_table.csv")

# Model filtering options (AF-Cluster naming: EX_000.pdb, EX_U10-000.pdb, EX_REF.pdb)
EXCLUDE_UNIFORM_CONTROLS = True  # Exclude U10 / U100 random control MSAs
EXCLUDE_REF_MODEL = True         # Exclude full-MSA EX_REF.pdb from ensemble plots

# Plot styling and export
SAVE_FIGURES = True
FIG_DPI = 300
PCA_AXIS_LIMITS = None  # Set to (-100, 100) to enforce fixed axes, or None for auto-scaling


# =============================================================================
# 2. HELPER FUNCTIONS
# =============================================================================
def classify_afcluster_pdb(pdb_path: Path) -> str:
    """Classify AF-Cluster PDB filenames into 'REF', uniform controls ('U10'/'U100'), or 'Cluster'."""
    name = pdb_path.name
    stem_parts = pdb_path.stem.split("_")
    suffix = stem_parts[-1] if stem_parts else name

    if name.endswith("REF.pdb") or suffix == "REF":
        return "REF"
    if suffix.startswith("U") or name.startswith("EX_U"):
        return suffix.split("-")[0]
    return "Cluster"


def extract_cluster_id(pdb_path: Path) -> str:
    """Extract cluster identifier (e.g., '000', '001', 'REF') from an AF-Cluster PDB filename."""
    parts = pdb_path.stem.split("_")
    return parts[1] if len(parts) > 1 else pdb_path.stem


def read_ca_plddt(pdb_path: Path) -> np.ndarray:
    """Read per-residue C-alpha pLDDT scores from the B-factor column (cols 61-66) of a PDB file."""
    vals = []
    with open(pdb_path, "r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("ATOM") and line[12:16].strip() == "CA":
                vals.append(float(line[60:66]))
    return np.array(vals, dtype=float)


def calc_ca_rmsd(decoy_path: Path, ref_traj: md.Trajectory) -> float:
    """Compute C-alpha RMSD (in nm) between a decoy PDB and the reference structure."""
    decoy = md.load_pdb(str(decoy_path))
    ref_ca = ref_traj.topology.select("name CA")
    decoy_ca = decoy.topology.select("name CA")

    if len(ref_ca) != len(decoy_ca):
        # Fallback to matching overlapping residue indices if lengths differ
        n_common = min(len(ref_ca), len(decoy_ca))
        ref_ca = ref_ca[:n_common]
        decoy_ca = decoy_ca[:n_common]

    return float(md.rmsd(decoy, ref_traj, atom_indices=decoy_ca, ref_atom_indices=ref_ca)[0])


def make_confidence_cmap() -> LinearSegmentedColormap:
    """Create AlphaFold-style confidence colormap (red -> orange -> yellow -> blue)."""
    colors = ["red", "orange", "yellow", "cornflowerblue", "blue"]
    return LinearSegmentedColormap.from_list("confidence", colors, N=100)


# =============================================================================
# 3. PLOTTING FUNCTIONS
# =============================================================================
def plot_pca_landscape(
    df: pd.DataFrame,
    explained_var: np.ndarray,
    cmap: LinearSegmentedColormap,
    out_dir: Path,
    construct: str,
    axis_limits=None,
    save: bool = True,
) -> None:
    """Plot PC1 vs. PC2 conformational landscape colored by mean pLDDT."""
    df_plot = df.sort_values("mean_pLDDT")  # Plot higher-confidence models on top

    fig, ax = plt.subplots(figsize=(2.4, 1.8))
    sc = ax.scatter(
        df_plot["PC1"],
        df_plot["PC2"],
        c=df_plot["mean_pLDDT"],
        cmap=cmap,
        vmin=0,
        vmax=100,
        s=14,
        edgecolors="none",
        alpha=0.9,
    )
    ax.set_xlabel(f"PC1 ({100 * explained_var[0]:.1f}%)")
    ax.set_ylabel(f"PC2 ({100 * explained_var[1]:.1f}%)")
    if axis_limits is not None:
        ax.set_xlim(axis_limits)
        ax.set_ylim(axis_limits)

    cbar = fig.colorbar(sc, ax=ax)
    cbar.set_label("Mean pLDDT")
    sns.despine(ax=ax)
    fig.tight_layout()

    if save:
        fig.savefig(out_dir / f"{construct}_PCA_landscape.pdf", bbox_inches="tight")
        fig.savefig(out_dir / f"{construct}_PCA_landscape.png", dpi=FIG_DPI, bbox_inches="tight")
    plt.show()


def plot_rmsd_vs_plddt(
    df: pd.DataFrame,
    cmap: LinearSegmentedColormap,
    out_dir: Path,
    construct: str,
    save: bool = True,
) -> None:
    """Plot reference C-alpha RMSD (nm) vs. mean pLDDT."""
    df_plot = df.sort_values("mean_pLDDT")

    fig, ax = plt.subplots(figsize=(2.6, 1.6))
    ax.scatter(
        df_plot["rmsd_ref_nm"],
        df_plot["mean_pLDDT"],
        c=df_plot["mean_pLDDT"],
        cmap=cmap,
        vmin=0,
        vmax=100,
        s=14,
        edgecolors="none",
        alpha=0.9,
    )
    ax.set_xlabel("r.m.s.d. (nm)")
    ax.set_ylabel("Mean pLDDT")
    ax.set_xlim(0, max(2.0, df_plot["rmsd_ref_nm"].max() * 1.05))
    ax.set_ylim(40, 100)
    sns.despine(ax=ax)
    fig.tight_layout()

    if save:
        fig.savefig(out_dir / f"{construct}_RMSD_vs_pLDDT.pdf", bbox_inches="tight")
        fig.savefig(out_dir / f"{construct}_RMSD_vs_pLDDT.png", dpi=FIG_DPI, bbox_inches="tight")
    plt.show()


def plot_rmsd_distribution(
    df: pd.DataFrame,
    cmap: LinearSegmentedColormap,
    out_dir: Path,
    construct: str,
    save: bool = True,
) -> None:
    """Plot violin distribution of RMSD overlaid with pLDDT-colored jittered points."""
    fig, ax = plt.subplots(figsize=(1.0, 1.8))

    violin_parts = sns.violinplot(
        data=df,
        y="rmsd_ref_nm",
        inner=None,
        color="#bababa",
        linewidth=1.2,
        ax=ax,
    )
    for body in violin_parts.collections:
        body.set_facecolor("none")

    rng = np.random.default_rng(42)
    jitter_x = rng.uniform(-0.12, 0.12, size=len(df))
    ax.scatter(
        jitter_x,
        df["rmsd_ref_nm"],
        c=df["mean_pLDDT"],
        cmap=cmap,
        vmin=0,
        vmax=100,
        s=8,
        alpha=0.8,
        edgecolors="none",
        zorder=3,
    )

    ax.set_ylabel("r.m.s.d. (nm)")
    ax.set_xticks([])
    ax.set_ylim(0, max(2.0, df["rmsd_ref_nm"].max() * 1.05))
    sns.despine(ax=ax, bottom=True)
    fig.tight_layout()

    if save:
        fig.savefig(out_dir / f"{construct}_RMSD_violin.pdf", bbox_inches="tight")
        fig.savefig(out_dir / f"{construct}_RMSD_violin.png", dpi=FIG_DPI, bbox_inches="tight")
    plt.show()


def plot_contact_map(csv_path: Path, out_dir: Path, construct: str, save: bool = True) -> None:
    """Plot a precomputed residue-residue distance contact map (Angstroms)."""
    contact_df = pd.read_csv(csv_path, sep=",")

    fig, ax = plt.subplots(figsize=(3.0, 3.0))
    im = ax.imshow(contact_df, cmap="YlGnBu", vmin=0, vmax=20)
    cbar = fig.colorbar(im, ax=ax)
    cbar.set_label("Distance (Å)")
    ax.set_xlabel("Residue index")
    ax.set_ylabel("Residue index")
    fig.tight_layout()

    if save:
        fig.savefig(out_dir / f"{construct}_contact_map.pdf", bbox_inches="tight")
        fig.savefig(out_dir / f"{construct}_contact_map.png", dpi=FIG_DPI, bbox_inches="tight")
    plt.show()


# =============================================================================
# 4. MAIN ANALYSIS PIPELINE
# =============================================================================
def main() -> None:
    sns.set_style("ticks")
    sns.set_context("paper")
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    # --- Discover and filter PDB files ---
    all_pdbs = sorted(PDB_DIR.glob("*.pdb"))
    if not all_pdbs:
        raise FileNotFoundError(f"No .pdb files found in {PDB_DIR}")

    inventory = pd.DataFrame({
        "pdb_path": all_pdbs,
        "pdb_name": [p.name for p in all_pdbs],
        "model_type": [classify_afcluster_pdb(p) for p in all_pdbs],
        "cluster_id": [extract_cluster_id(p) for p in all_pdbs],
    })

    keep_mask = pd.Series(True, index=inventory.index)
    if EXCLUDE_UNIFORM_CONTROLS:
        keep_mask &= ~inventory["model_type"].str.startswith("U")
    if EXCLUDE_REF_MODEL:
        keep_mask &= inventory["model_type"] != "REF"

    df = inventory.loc[keep_mask].reset_index(drop=True)

    # --- Compute pLDDT and RMSD to reference ---
    ref_traj = md.load_pdb(str(REF_PDB))
    df["pLDDT_vector"] = [read_ca_plddt(p) for p in df["pdb_path"]]
    df["mean_pLDDT"] = [float(np.mean(v)) for v in df["pLDDT_vector"]]
    df["rmsd_ref_nm"] = [calc_ca_rmsd(p, ref_traj) for p in df["pdb_path"]]

    # --- Compute C-alpha contact distance matrix and PCA ---
    trajectory = md.load([str(p) for p in df["pdb_path"]])
    contact_distances, _ = md.compute_contacts(trajectory, contacts="all", scheme="ca")

    n_components = min(3, contact_distances.shape[0], contact_distances.shape[1])
    pca = PCA(n_components=n_components)
    pca_result = pca.fit_transform(contact_distances)
    explained_var = pca.explained_variance_ratio_

    for i in range(n_components):
        df[f"PC{i + 1}"] = pca_result[:, i]

    # --- Optional: merge MSA cluster sizes from ClusterMSA.py metadata ---
    if CLUSTER_METADATA_TSV is not None and Path(CLUSTER_METADATA_TSV).exists():
        meta_df = pd.read_csv(CLUSTER_METADATA_TSV, sep="\t")
        if "cluster_id" in meta_df.columns:
            meta_df["cluster_id"] = meta_df["cluster_id"].astype(str)
            df = df.merge(meta_df, on="cluster_id", how="left")

    # --- Print revision summary statistics ---
    plddt = df["mean_pLDDT"]
    print(f"=== AF-Cluster Summary: {CONSTRUCT_NAME} ===")
    print(f"Total generated PDBs : {len(inventory)}")
    print("Breakdown by type    :")
    for mtype, count in inventory["model_type"].value_counts().items():
        print(f"  - {mtype}: {count}")
    print(f"Retained PDBs        : {len(df)}")
    print(
        f"Mean pLDDT           : {plddt.mean():.2f} +/- {plddt.std():.2f} "
        f"(median: {plddt.median():.2f}, IQR: {plddt.quantile(0.25):.2f}-{plddt.quantile(0.75):.2f}, "
        f"range: {plddt.min():.2f}-{plddt.max():.2f})"
    )
    print(f"PC1 variance         : {100 * explained_var[0]:.2f}%")
    if n_components >= 2:
        print(f"PC2 variance         : {100 * explained_var[1]:.2f}%")
        print(f"PC1 + PC2 cumulative : {100 * (explained_var[0] + explained_var[1]):.2f}%")

    # --- Export data ---
    df.to_pickle(OUTPUT_DIR / f"{CONSTRUCT_NAME}_afcluster_data.pkl")
    export_cols = [c for c in df.columns if c not in ("pLDDT_vector", "pdb_path")]
    df[export_cols].to_csv(OUTPUT_DIR / f"{CONSTRUCT_NAME}_afcluster_summary.csv", index=False)

    # --- Generate figures ---
    cmap = make_confidence_cmap()
    plot_pca_landscape(
        df, explained_var, cmap, OUTPUT_DIR, CONSTRUCT_NAME,
        axis_limits=PCA_AXIS_LIMITS, save=SAVE_FIGURES,
    )
    plot_rmsd_vs_plddt(df, cmap, OUTPUT_DIR, CONSTRUCT_NAME, save=SAVE_FIGURES)
    plot_rmsd_distribution(df, cmap, OUTPUT_DIR, CONSTRUCT_NAME, save=SAVE_FIGURES)

    if CONTACT_MAP_CSV is not None and Path(CONTACT_MAP_CSV).exists():
        plot_contact_map(Path(CONTACT_MAP_CSV), OUTPUT_DIR, CONSTRUCT_NAME, save=SAVE_FIGURES)


if __name__ == "__main__":
    main()