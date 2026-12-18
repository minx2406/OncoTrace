import pandas as pd
import numpy as np
import gzip
import csv
from pathlib import Path

BASE_DIR = Path(__file__).parent
DATA_DIR = BASE_DIR / "data"
RESULTS_DIR = BASE_DIR / "results"

file_path = DATA_DIR / "GSE42568_series_matrix.txt.gz"

metadata = {}

with gzip.open(file_path, "rt") as file:
    for line in file:
        if line.startswith("!series_matrix_table_begin"):
            break

        if not line.strip():
            continue

        parts = next(csv.reader([line], delimiter="\t"))

        if parts:
            metadata[parts[0]] = parts[1:]

    expression = pd.read_csv(
        file,
        sep="\t",
        index_col=0,
        comment="!"
    )

print("\n===== ONCOTRACE DATASET =====")

print("Dataset: GSE42568")
print("Total probes:", expression.shape[0])
print("Total samples:", expression.shape[1])

print("\nFirst five rows:")
print(expression.iloc[:5, :5])

samples = pd.DataFrame({
    "Sample_ID": metadata["!Sample_geo_accession"],
    "Title": metadata["!Sample_title"],
    "Source": metadata["!Sample_source_name_ch1"]
})

print("\nSample Sources:")
print(samples["Source"].value_counts())

print("\nExpression Value Percentiles:")
print(np.nanpercentile(
    expression.to_numpy(),
    [0, 25, 50, 75, 100]
))

print("\nData Processing:")
print(metadata.get("!Sample_data_processing", ["Not specified"])[0])

RESULTS_DIR.mkdir(exist_ok=True)

samples.to_csv(
    RESULTS_DIR / "sample_metadata.csv",
    index=False
)

print("\nDataset imported successfully!")
# Step 6: Sample classification

samples["Group"] = samples["Source"].map({
    "Breast tissue, cancer": "Cancer",
    "Breast tissue, normal": "Normal"
})

# Verify that all samples are classified
assert samples["Group"].notna().all()
assert set(samples["Sample_ID"]) == set(expression.columns)

cancer_ids = samples.loc[
    samples["Group"] == "Cancer", "Sample_ID"
].tolist()

normal_ids = samples.loc[
    samples["Group"] == "Normal", "Sample_ID"
].tolist()

# Separate expression data
cancer_data = expression[cancer_ids]
normal_data = expression[normal_ids]

print("\n===== SAMPLE CLASSIFICATION =====")

print("Cancer samples:", len(cancer_ids))
print("Normal samples:", len(normal_ids))

print("Cancer data shape:", cancer_data.shape)
print("Normal data shape:", normal_data.shape)

print("\nMissing expression values:",
      expression.isna().sum().sum())

# Save classified metadata
samples.to_csv(
    RESULTS_DIR / "sample_metadata.csv",
    index=False
)

print("\nSample classification completed!")
# Step 7: Differential expression analysis

from scipy.stats import ttest_ind
from statsmodels.stats.multitest import multipletests

# Calculate average expression
cancer_mean = cancer_data.mean(axis=1)
normal_mean = normal_data.mean(axis=1)

# Calculate log2 fold change
log2fc = cancer_mean - normal_mean

# Welch's independent two-sample t-test
t_stat, p_values = ttest_ind(
    cancer_data.to_numpy(),
    normal_data.to_numpy(),
    axis=1,
    equal_var=False,
    nan_policy="omit"
)

# Handle undefined tests conservatively
p_values = np.where(
    np.isfinite(p_values), p_values, 1.0
)

# Benjamini-Hochberg FDR correction
adjusted_p = multipletests(
    p_values,
    method="fdr_bh"
)[1]

# Create results table
deg = pd.DataFrame({
    "Probe_ID": expression.index,
    "Cancer_Mean": cancer_mean.to_numpy(),
    "Normal_Mean": normal_mean.to_numpy(),
    "Log2FC": log2fc.to_numpy(),
    "P_Value": p_values,
    "Adjusted_P": adjusted_p
})

# Classify expression changes
deg["Regulation"] = "Not significant"

deg.loc[
    (deg["Log2FC"] >= 1) &
    (deg["Adjusted_P"] < 0.05),
    "Regulation"
] = "Upregulated"

deg.loc[
    (deg["Log2FC"] <= -1) &
    (deg["Adjusted_P"] < 0.05),
    "Regulation"
] = "Downregulated"

# Sort by statistical significance
deg = deg.sort_values("Adjusted_P")

# Save results
deg.to_csv(
    RESULTS_DIR / "differential_expression.csv",
    index=False
)

significant = deg[
    deg["Regulation"] != "Not significant"
]

significant.to_csv(
    RESULTS_DIR / "significant_probes.csv",
    index=False
)

print("\n===== DIFFERENTIAL EXPRESSION =====")

print("Total probes analysed:", len(deg))

print("\nExpression Classification:")
print(deg["Regulation"].value_counts())

print("\nTop 10 significant probes:")
print(significant.head(10).to_string(index=False))

print("\nDifferential expression analysis completed!")
# Step 8: Volcano plot

import matplotlib.pyplot as plt
import seaborn as sns

FIGURES_DIR = BASE_DIR / "figures"
FIGURES_DIR.mkdir(exist_ok=True)

# Convert adjusted p-values for visualisation
deg["Neg_Log10_FDR"] = -np.log10(
    deg["Adjusted_P"].clip(lower=1e-300)
)

colors = {
    "Upregulated": "#D1495B",
    "Downregulated": "#3478BD",
    "Not significant": "#B0B0B0"
}

fig, ax = plt.subplots(figsize=(12, 8))

for group, color in colors.items():

    subset = deg[deg["Regulation"] == group]

    ax.scatter(
        subset["Log2FC"],
        subset["Neg_Log10_FDR"],
        color=color,
        alpha=0.5,
        s=9,
        label=f"{group} ({len(subset)})"
    )

# Significance thresholds
ax.axvline(-1, color="black", linestyle="--")
ax.axvline(1, color="black", linestyle="--")

ax.axhline(
    -np.log10(0.05),
    color="black",
    linestyle="--"
)

ax.set_xlabel("Log2 Fold Change")
ax.set_ylabel("-Log10 Adjusted P-value")

ax.set_title(
    "OncoTrace: Breast Cancer Differential Expression",
    fontsize=16,
    fontweight="bold"
)

ax.legend()
fig.tight_layout()

fig.savefig(
    FIGURES_DIR / "volcano_plot.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close(fig)

print("\nVolcano plot saved successfully!")
# Step 9: Gene expression heatmap

top_up = deg[
    deg["Regulation"] == "Upregulated"
].nsmallest(15, "Adjusted_P")

top_down = deg[
    deg["Regulation"] == "Downregulated"
].nsmallest(15, "Adjusted_P")

top_probes = pd.concat([top_up, top_down])

# Arrange normal samples before cancer samples
sample_order = normal_ids + cancer_ids

heatmap_data = expression.loc[
    top_probes["Probe_ID"].tolist(),
    sample_order
]

# Standardise each probe using Z-scores
row_mean = heatmap_data.mean(axis=1)
row_std = heatmap_data.std(axis=1).replace(0, np.nan)

z_scores = heatmap_data.sub(
    row_mean, axis=0
).div(row_std, axis=0)

# Create heatmap
fig, ax = plt.subplots(figsize=(16, 10))

sns.heatmap(
    z_scores,
    cmap="RdBu_r",
    center=0,
    vmin=-3,
    vmax=3,
    xticklabels=False,
    yticklabels=True,
    cbar_kws={"label": "Expression Z-score"},
    ax=ax
)

# Separate normal and cancer tissues
ax.axvline(
    len(normal_ids),
    color="black",
    linewidth=2
)

ax.set_xticks([
    len(normal_ids) / 2,
    len(normal_ids) + len(cancer_ids) / 2
])

ax.set_xticklabels([
    "Normal Tissue",
    "Cancer Tissue"
], rotation=0)

ax.set_ylabel("Probe ID")
ax.set_title(
    "OncoTrace: Differential Expression Heatmap",
    fontsize=16,
    fontweight="bold"
)

fig.tight_layout()

fig.savefig(
    FIGURES_DIR / "expression_heatmap.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close(fig)

z_scores.to_csv(
    RESULTS_DIR / "heatmap_data.csv"
)

print("\nExpression heatmap saved successfully!")
# Step 10: Principal Component Analysis

from sklearn.decomposition import PCA

# Remove probes with missing values
clean_expression = expression.dropna(axis=0)

# Select 1000 most variable probes
probe_variance = clean_expression.var(axis=1)

variable_probes = probe_variance.nlargest(1000).index

# Transpose: samples as rows, probes as columns
pca_input = clean_expression.loc[variable_probes].T

# Perform PCA
pca = PCA(n_components=2)

components = pca.fit_transform(pca_input)

# Create PCA results table
pca_df = pd.DataFrame({
    "Sample_ID": pca_input.index,
    "PC1": components[:, 0],
    "PC2": components[:, 1]
})

pca_df = pca_df.merge(
    samples[["Sample_ID", "Group"]],
    on="Sample_ID",
    validate="one_to_one"
)

# Explained variance
pc1_var = pca.explained_variance_ratio_[0] * 100
pc2_var = pca.explained_variance_ratio_[1] * 100

print("\n===== PCA RESULTS =====")
print(f"PC1 explained variance: {pc1_var:.2f}%")
print(f"PC2 explained variance: {pc2_var:.2f}%")

# Create PCA plot
fig, ax = plt.subplots(figsize=(10, 7))

sns.scatterplot(
    data=pca_df,
    x="PC1",
    y="PC2",
    hue="Group",
    palette={
        "Cancer": "#D1495B",
        "Normal": "#3478BD"
    },
    s=80,
    alpha=0.8,
    ax=ax
)

ax.set_xlabel(f"PC1 ({pc1_var:.2f}%)")
ax.set_ylabel(f"PC2 ({pc2_var:.2f}%)")

ax.set_title(
    "OncoTrace: Principal Component Analysis",
    fontsize=16,
    fontweight="bold"
)

fig.tight_layout()

fig.savefig(
    FIGURES_DIR / "pca_plot.png",
    dpi=300,
    bbox_inches="tight"
)

plt.close(fig)

# Save PCA coordinates
pca_df.to_csv(
    RESULTS_DIR / "pca_results.csv",
    index=False
)

print("\nPCA analysis completed successfully!")
# Step 11: Probe-to-gene annotation

annotation_path = DATA_DIR / "GPL570.annot.gz"

# Locate the annotation table header
with gzip.open(annotation_path, "rt") as file:
    for line in file:
        headers = next(csv.reader([line], delimiter="\t"))

        if headers and headers[0] == "ID":
            break
    else:
        raise ValueError("Annotation header not found")

    annotation = pd.read_csv(
        file,
        sep="\t",
        names=headers,
        header=None,
        comment="!",
        dtype=str,
        low_memory=False
    )

# Extract relevant biological information
annotation = annotation[
    ["ID", "Gene symbol", "Gene title"]
].copy()

annotation = annotation.rename(columns={
    "ID": "Probe_ID",
    "Gene symbol": "Gene_Symbol",
    "Gene title": "Gene_Name"
})

annotation = annotation.drop_duplicates("Probe_ID")

# Merge expression results with annotation
annotated_deg = deg.merge(
    annotation,
    on="Probe_ID",
    how="left",
    validate="many_to_one"
)

annotated_deg["Gene_Symbol"] = (
    annotated_deg["Gene_Symbol"].fillna("Unannotated")
)

annotated_deg["Gene_Name"] = (
    annotated_deg["Gene_Name"].fillna("Unknown")
)

# Extract significant annotated results
annotated_significant = annotated_deg[
    annotated_deg["Regulation"] != "Not significant"
]

# Save annotation results
annotated_deg.to_csv(
    RESULTS_DIR / "annotated_expression.csv",
    index=False
)

annotated_significant.to_csv(
    RESULTS_DIR / "significant_genes.csv",
    index=False
)

print("\n===== GENE ANNOTATION =====")

print(
    annotated_significant[
        [
            "Probe_ID",
            "Gene_Symbol",
            "Log2FC",
            "Adjusted_P",
            "Regulation"
        ]
    ].head(20).to_string(index=False)
)

print("\nGene annotation completed successfully!")