# 🔬 OncoTrace

### Breast Cancer Transcriptomics Explorer

OncoTrace is an exploratory computational biotechnology
project investigating differential gene expression in
breast cancer and normal breast tissue.

## Research Objective

To identify statistically significant expression changes
in breast cancer using publicly available microarray data
and computational bioinformatics methods.

## Dataset

- Source: NCBI Gene Expression Omnibus (GEO)
- Accession: GSE42568
- Platform: GPL570
- Organism: Homo sapiens
- Technology: Microarray
- Total samples: 121
- Breast cancer samples: 104
- Normal breast tissue samples: 17

## Research Methodology

1. Biological dataset retrieval from NCBI GEO
2. Import of GCRMA-processed expression data
3. Data inspection and sample classification
4. Log2 fold-change calculation
5. Welch's independent two-sample t-tests
6. Benjamini-Hochberg FDR correction
7. Differential expression classification
8. Volcano plot generation
9. Expression heatmap generation
10. Principal component analysis
11. Probe-to-gene annotation

## Research Results

| Parameter | Result |
|---|---:|
| Total biological samples | 121 |
| Cancer samples | 104 |
| Normal samples | 17 |
| Upregulated probes | 3409 |
| Downregulated probes | 3047 |
| Total significant probes | 6456 |

Significance thresholds:

- Absolute log2 fold change >= 1
- Adjusted p-value < 0.05

These results represent differential expression at
the probe level, not unique validated cancer biomarkers.

## Scientific Visualisations

### Volcano Plot

![Volcano Plot](figures/volcano_plot.png)

### Gene Expression Heatmap

![Heatmap](figures/expression_heatmap.png)

### Principal Component Analysis

![PCA](figures/pca_plot.png)

## Application Features

- Interactive research dashboard
- Cancer and normal sample comparison
- Differential expression analysis
- Statistical significance testing
- Searchable gene annotation results
- Expression category filters
- Downloadable research results

## Technologies Used

- Python
- Pandas
- NumPy
- SciPy
- Statsmodels
- Scikit-learn
- Matplotlib
- Seaborn
- Streamlit

## Installation

```bash
python3 -m pip install -r requirements.txt
```

## Data Retrieval

Run from the project directory if the data is absent:

```bash
mkdir -p data

curl -L --fail "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE42nnn/GSE42568/matrix/GSE42568_series_matrix.txt.gz" -o data/GSE42568_series_matrix.txt.gz

curl -L --fail "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz" -o data/GPL570.annot.gz
```

## Run Scientific Analysis

```bash
python3 analysis.py
```

## Run Application

```bash
python3 -m streamlit run app.py
```

## Scientific Limitations

- Analysis is based on a single dataset.
- Sample groups have unequal sizes.
- Clinical confounding factors are not adjusted.
- Multiple probes may represent the same gene.
- Independent validation is required.
- Intended for educational and exploratory research,
  not clinical diagnosis.

## Data Sources

- [GSE42568](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE42568)
- [GPL570](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570)

## Author

Muskan Bharti

B.Tech Biotechnology | JIIT Noida

Developed as a computational biology learning project
with AI-assisted coding.

## License

MIT License for the original project code.
External datasets retain their respective source terms.
## Live Application

[Launch OncoTrace](https://oncotrace-minx.streamlit.app)
