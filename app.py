import streamlit as st
import pandas as pd
from pathlib import Path

BASE_DIR = Path(__file__).parent
RESULTS_DIR = BASE_DIR / "results"
FIGURES_DIR = BASE_DIR / "figures"

st.set_page_config(
    page_title="OncoTrace",
    page_icon="🔬",
    layout="wide"
)

# Load research results
@st.cache_data
def load_data():
    samples = pd.read_csv(
        RESULTS_DIR / "sample_metadata.csv"
    )

    results = pd.read_csv(
        RESULTS_DIR / "annotated_expression.csv"
    )

    return samples, results

samples, results = load_data()

# Website heading
st.title("🔬 OncoTrace")
st.subheader("Breast Cancer Transcriptomics Explorer")

st.write(
    "An exploratory computational analysis of breast "
    "cancer gene expression using the GSE42568 dataset."
)

# Calculate dashboard statistics
cancer_count = (
    samples["Group"] == "Cancer"
).sum()

normal_count = (
    samples["Group"] == "Normal"
).sum()

up_count = (
    results["Regulation"] == "Upregulated"
).sum()

down_count = (
    results["Regulation"] == "Downregulated"
).sum()

# Metric cards
c1, c2, c3, c4, c5 = st.columns(5)

c1.metric("Total Samples", len(samples))
c2.metric("Cancer Samples", int(cancer_count))
c3.metric("Normal Samples", int(normal_count))
c4.metric("Upregulated Probes", int(up_count))
c5.metric("Downregulated Probes", int(down_count))

st.divider()

# Dashboard navigation
tabs = st.tabs([
    "Overview",
    "Volcano Plot",
    "Heatmap",
    "PCA",
    "Gene Explorer",
    "Research Methodology"
])

# TAB 1: Overview
with tabs[0]:

    st.header("Dataset Overview")

    st.write("NCBI GEO accession: GSE42568")
    st.write("Platform: GPL570")
    st.write("Technology: Microarray")

    st.subheader("Sample Distribution")

    st.bar_chart(
        samples["Group"].value_counts()
    )

    st.subheader("Expression Classification")

    st.bar_chart(
        results["Regulation"].value_counts()
    )

    st.subheader("Sample Metadata")

    st.dataframe(samples, hide_index=True)

# TAB 2: Volcano plot
with tabs[1]:

    st.header("Differential Expression")

    st.image(
        str(FIGURES_DIR / "volcano_plot.png")
    )

    st.write(
        "Red points represent upregulated probes. "
        "Blue points represent downregulated probes."
    )

    st.caption(
        "Thresholds: absolute log2 fold change ≥ 1 "
        "and adjusted p-value < 0.05."
    )

# TAB 3: Heatmap
with tabs[2]:

    st.header("Expression Heatmap")

    st.image(
        str(FIGURES_DIR / "expression_heatmap.png")
    )

    st.write(
        "Relative expression patterns of selected "
        "significant probes across the samples."
    )

# TAB 4: PCA
with tabs[3]:

    st.header("Principal Component Analysis")

    st.image(
        str(FIGURES_DIR / "pca_plot.png")
    )

    st.write(
        "PCA visualises overall expression variation "
        "among cancer and normal tissue samples."
    )

# TAB 5: Interactive gene explorer
with tabs[4]:

    st.header("🔎 Gene Explorer")

    search = st.text_input(
        "Search gene symbol, gene name or probe ID"
    )

    regulation = st.selectbox(
        "Expression category",
        [
            "All",
            "Upregulated",
            "Downregulated",
            "Not significant"
        ]
    )

    filtered = results.copy()

    if search:
        mask = (
            filtered["Gene_Symbol"].astype(str)
            .str.contains(search, case=False, regex=False)
            |
            filtered["Gene_Name"].astype(str)
            .str.contains(search, case=False, regex=False)
            |
            filtered["Probe_ID"].astype(str)
            .str.contains(search, case=False, regex=False)
        )

        filtered = filtered[mask]

    if regulation != "All":
        filtered = filtered[
            filtered["Regulation"] == regulation
        ]

    filtered = filtered.sort_values("Adjusted_P")

    st.write(
        f"Matching probe records: {len(filtered):,}"
    )

    st.dataframe(
        filtered[
            [
                "Probe_ID",
                "Gene_Symbol",
                "Gene_Name",
                "Log2FC",
                "Adjusted_P",
                "Regulation"
            ]
        ],
        hide_index=True
    )

    st.download_button(
        "Download Filtered Results",
        data=filtered.to_csv(index=False),
        file_name="oncotrace_filtered_results.csv",
        mime="text/csv"
    )

# TAB 6: Methodology
with tabs[5]:

    st.header("Research Methodology")

    st.markdown("""
    1. Retrieve gene expression data from NCBI GEO.
    2. Import GCRMA-processed microarray data.
    3. Classify cancer and normal tissue samples.
    4. Calculate log2 fold changes.
    5. Perform Welch's independent t-tests.
    6. Apply Benjamini-Hochberg FDR correction.
    7. Generate volcano plots and heatmaps.
    8. Perform principal component analysis.
    9. Map probe identifiers to gene annotations.
    """)

    st.subheader("Scientific Limitations")

    st.markdown("""
    - This analysis uses a single research dataset.
    - Sample groups have unequal sizes.
    - Potential clinical confounders are not adjusted.
    - Multiple probes may correspond to one gene.
    - Significant differences do not establish
      clinically validated biomarkers.
    - This application is not a diagnostic tool.
    """)

    st.markdown(
        "[Original NCBI GEO Dataset]"
        "(https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
        "?acc=GSE42568)"
    )

    st.download_button(
        "Download Complete Analysis",
        data=results.to_csv(index=False),
        file_name="oncotrace_complete_analysis.csv",
        mime="text/csv"
    )

st.divider()

st.caption(
    "OncoTrace | Computational Biotechnology | "
    "Educational and Exploratory Research"
)