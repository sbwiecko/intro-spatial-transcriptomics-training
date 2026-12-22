# Spatial Statistics for Spatial Omics Data

## From Spatial Domains & Annotations to Spatial Statistics

In upstream modules, we built our Bioconductor spatial containers (`SpatialExperiment` and `SpatialFeatureExperiment`), removed technical artifacts (`SpotSweeper` and morphological QC gates), standardized expression via size-factor log-normalization (`scuttle::logNormCounts()`), prioritized informative features (HVGs and SVGs via Moran's $I$ and `nnSVG`), identified cell types and spatial domains (non-spatial Leiden, `BANKSY`, `BayesSpace`), and transferred cell-type annotations (`SingleR`, `RCTD`).

**Module 08 (Statistical Methods for Spatial Omics Data)** shifts focus from *building and annotating* spatial objects to **quantitatively testing spatial hypotheses** using classical spatial statistics and modern Bioconductor extensions.

```text
=============================================================================
                  SPATIAL TRANSCRIPTOMICS PIPELINE POSITION
=============================================================================

[01–03 Data]  [04–09 QC/Norm]  [10–15 Clust.]  [16–18 Annot.]   [19+ Stats]
┌──────────┐  ┌─────────────┐  ┌────────────┐  ┌────────────┐  ┌────────────┐
│SPE / SFE │─►│ Outliers &  │─►│ HVGs & SVGs│─►│ SingleR    │─►│Point Patt. │
│Geometries│  │ Size-Factor │  │ BANKSY /   │  │ RCTD       │  │Lattice/LISA│
│Matrices  │  │ Log-Norm    │  │ BayesSpace │  │ Deconvol.  │  │CCC & sosta │
└──────────┘  └─────────────┘  └────────────┘  └────────────┘  └────────────┘
=============================================================================
```

## Data Representations Determine Statistical Options

A central principle of the **`pasta`** framework (*Emons et al., Nucleic Acids Res, 2025*) is that **data representation—not merely the underlying instrument—dictates which statistical methods are valid**. While spatial omics technologies split into **imaging-based** (targeted, subcellular/single-cell, e.g., Xenium, CosMx, STARmap) and **high-throughput sequencing (HTS)-based** (untargeted, spot/bin-level, e.g., 10x Visium, Visium HD), both map onto two complementary statistical data modalities:

1. **Point Patterns (Event-Based View):** Locations $(x, y)$ are modeled as realizations of a stochastic *point process*, where the spatial arrangement of the events themselves is the primary object of study (e.g., subcellular transcript coordinates or annotated cell centroids).
2. **Lattice Data (Observation-Based View):** Spatial locations are fixed, non-overlapping areal units $D = \{A_1, \dots, A_n\}$—either a **regular lattice** (Visium hexagonal spots, Visium HD 16-µm square bins) or an **irregular lattice** (StarDist-segmented `cellSeg` polygons). Here, we study how features (**marks**) such as gene expression or cell-type labels vary across fixed neighborhoods defined by a spatial weight matrix $W$.

Depending on whether the associated mark is **categorical** (e.g., cell types, `BANKSY` spatial domains) or **numerical** (e.g., `logcounts` expression) and whether the hypothesis is **univariate**, **bivariate**, or **multivariate**, `pasta` organizes exploratory spatial statistics as follows:

| Mark Type | Dimensionality | Point Pattern Methods (Event-Based) | Lattice Data Methods (Observation-Based) |
| :--- | :--- | :--- | :--- |
| **Categorical** (e.g., cell types, domains) | **Univariate** | Spatial clustering/dispersion of one cell type across scales: **$K$, $L$, `pcf`, and $G$ functions** | *(Not common)* |
| | **Bivariate** | Co-localization or avoidance between two cell types: **Cross $K$, $L$, and $G$ functions** | Neighbor frequency of same-cluster units: **Join count statistics** |
| | **Multivariate** | Co-localization of one cell type to a set of others: **Dot functions** | Which clusters neighbor each other most often: **Multivariate join count statistics** |
| **Numerical** (e.g., gene expression) | **Univariate** | Scale of spatial expression correlation: **Mark correlation function** | Spatial autocorrelation of one gene: **Moran's $I$** and **Geary's $C$** |
| | **Bivariate** | *(Not common)* | Spatial correlation of two genes: **Bivariate Moran's $I$ / $R$**, **Lee's $L$** |
| | **Multivariate** | *(Not common)* | Spatial correlation of a gene set: **Multivariate Geary's $C$** |

---

## Point Pattern Analysis: Intensity, Clustering & Spacing

In point pattern analysis, we convert cell centroids and categorical labels into planar point pattern (`ppp`) objects (`spatstat`) and test whether points are **regularly spaced (inhibited)**, **spatially independent** (following **Complete Spatial Randomness (CSR)**, i.e., a homogeneous Poisson point process with constant intensity λ), or **spatially clustered**.

```text
=============================================================================
                  POINT PATTERN REGIMES & EMPIRICAL K-FUNCTION
=============================================================================

1. Regular (Inhibited)    2. Independent (CSR / Poisson)     3. Clustered
┌─────────────────────┐   ┌─────────────────────────────┐   ┌───────────────┐
│  •   •   •   •   •  │   │  •  •    •       •   •      │   │ •••     •••   │
│    •   •   •   •    │   │    •   •     •     •   •    │   │ ••   ••  •••  │
│  •   •   •   •   •  │   │  •   •   •     •      •     │   │    •••    ••  │
└─────────────────────┘   └─────────────────────────────┘   └───────────────┘
     K_hat(r) < πr²               K_hat(r) ≈ πr²              K_hat(r) > πr²
============================================================================
```

### Correlation & Spacing Functions Across $r$-Neighborhoods

Point pattern metrics quantify spatial dependence within a disk or annulus of radius $r$ around a typical point $u$:

1. **Ripley's $K$-function ($K(r)$):** Measures the cumulative average number of $r$-neighbors of a point $u$, normalized by the point process intensity $\lambda$:

    $$
    K(r) = \frac{1}{\lambda} \mathbb{E}\left[ t(u, r, \mathbf{X}) \mid u \in \mathbf{X} \right], \quad \text{where } t(u, r, \mathbf{x}) = \sum_{j=1}^{n(\mathbf{x})} \mathbf{1}\{0 < \|u - x_j\| \le r\}
    $$

    Values above the theoretical CSR curve ($\pi r^2$) indicate **spatial clustering** at scale $r$; values below indicate **regularity or spatial inhibition** (e.g., finite cell-body exclusion at $r \approx 5\text{–}10\ \mu\text{m}$).

2. **Besag's $L$-function ($L(r) = \sqrt{K(r)/\pi}$):** Variance-stabilized transformation of Ripley's $K$ that linearizes the CSR baseline to $L_{\text{pois}}(r) = r$ (or $L(r) - r = 0$ in centered form), making multi-scale deviations visually uniform across small and large radii.
3. **Pair Correlation Function (`pcf`, $g(r)$):** Evaluates point density within a thin *annulus* (ring) at radius $r$ via $g(r) = \frac{K'(r)}{2\pi r}$ rather than a cumulative disk, isolating the exact physical scales where clustering peaks without cumulative carryover from smaller radii ($g(r) > 1$ indicates attraction; $g(r) < 1$ indicates avoidance).
4. **Nearest-Neighbor Function ($G(r)$):** Measures **spacing**—the cumulative probability of finding the nearest neighbor of a point within distance $r$. Because two patterns can share identical second-moment $K(r)$ curves while differing in void structure, correlation ($K$/$L$/`pcf`) and spacing ($G$) functions are complementary and should be evaluated jointly.
5. **Cross-$K/L/G$ and Dot Functions:** Bivariate and multivariate extensions testing whether Cell Type $A$ (e.g., `CD8+` T cells) co-localizes with or avoids Cell Type $B$ (e.g., invasive adenocarcinoma epithelium) across physical scales $r$.

> **Edge Corrections in Bounded Tissue ROIs:** Points near the border of our cropped tissue window have fewer observed neighbors simply because cells outside the Field of View (FOV) are unobserved. Uncorrected estimators systematically underestimate $K(r)$ at larger radii $r$. Standard implementations (`spatstat::Kest()`, `Lest()`, `pcf()`) apply **border**, **isotropic (Ripley)**, or **translation** edge corrections to weight interior points accurately.

### The "Gotcha" of Spatial Statistics: Clustering vs. Inhomogeneity

A critical pitfall in tissue analysis is conflating **true spatial clustering** (cell–cell attraction or clonal expansion) with **inhomogeneous intensity** (an underlying anatomical boundary where cell density varies across compartments).

* **Homogeneous $K$-function:** Assumes constant intensity $\lambda$ across the entire FOV. In our CRC Patient P2 tissue, stromal fibroblasts and mononuclear immune cells are largely excluded from dense adenocarcinoma glands and normal crypt lumina. Evaluating a homogeneous $K$-function across the full ROI falsely reports strong clustering for almost every stromal cell type simply because its global intensity is zero inside epithelial compartments.
* **Inhomogeneous $K$-function ($K_{\text{inhom}}(r)$) & Window Restriction:** Weighting each point by the inverse of its local smoothed intensity $\lambda(u)$—or restricting the observation window (`owin`) to a specific histological compartment such as the desmoplastic stroma or invasive front—isolates whether cells genuinely aggregate *within* that niche or follow inhomogeneous CSR.

---

## Lattice Data Analysis: Weight Matrices & Spatial Autocorrelation

For regular grids (16-µm Visium HD bins) or irregular cell lattices (segmented `cellSeg` polygons), observations are not independent due to spatial autocorrelation. Spatial relationships are formalized via a **spatial weight matrix $W = (w_{ij})$**, constructed from:

* **Polygon Contiguity:** Queen (shared edge or vertex) or Rook (shared edge) adjacency on `sf` geometries.
* **$k$-Nearest Neighbors ($k$-NN):** Fixed neighbor count per unit (e.g., `k = 6` or `k = 36`), ensuring every cell has neighbors even across tissue tears or vascular lumina.
* **Distance Band:** All units within a physical radius (e.g., $r \le 50\ \mu\text{m}$).

Weights are typically **row-standardized** ($\sum_j w_{ij} = 1$) so that $\sum_j w_{ij} x_j$ represents the local neighborhood mean (the **spatial lag**).

### Global Spatial Autocorrelation

* **Global Moran's $I$:** Measures the average spatial autocorrelation of a numerical feature $X$ across all $N$ locations, assuming spatial stationarity:
  $$
  I = \frac{1}{\sum_{ij} w_{ij}} \frac{\sum_{ij} w_{ij}(X_i - \bar{X})(X_j - \bar{X})}{N^{-1} \sum_i (X_i - \bar{X})^2}
  $$
  Under CSR, $\mathbb{E}[I] = \frac{-1}{N - 1} \approx 0$. Values near $+1$ indicate strong spatial clustering of similar values (e.g., `PIGR` in normal colonic crypts or `CEACAM5` in tumor glands); values near $0$ indicate spatial randomness; values near $-1$ indicate checkerboard dispersion.
* **Geary's $C$:** An alternative global metric based on squared pairwise differences $(x_i - x_j)^2$ between neighbors, making it more sensitive to local boundary dissimilarity ($C \in [0, 2]$, where $C < 1$ indicates positive autocorrelation and $C = 1$ indicates CSR).

### Local Indicators of Spatial Association (LISA)

Global Moran's $I$ summarizes an entire tissue section in a single scalar, masking local pockets of non-stationarity. **Local Moran's $I_i$** (*Anselin, 1995*) decomposes the global statistic into location-specific contributions:

$$
I_i = \frac{x_i - \bar{x}}{\sum_{k=1}^n (x_k - \bar{x})^2 / (n - 1)} \sum_{j=1}^n w_{ij}(x_j - \bar{x})
$$

* **Moran Scatterplot Quadrants:** Plotting standardized expression $x_i$ against its spatially lagged neighbor average $\sum_j w_{ij} x_j$ classifies statistically significant locations into four local regimes:
  * **High–High (Hot Spots):** High expression surrounded by high-expressing neighbors (e.g., `OLFM4`+ crypt bases or `SPP1`+ tumor-associated macrophages at the invasive margin).
  * **Low–Low (Cold Spots):** Low expression surrounded by low-expressing neighbors.
  * **High–Low & Low–High (Spatial Outliers):** Focal single-cell expression spikes or dropouts discordant with their immediate microenvironment.
* **Multiple Testing & Weight Sensitivity:** Because $I_i$ is tested at every cell or bin ($N \approx 20\text{k–}35\text{k}$), conditional permutation $p$-values must be adjusted via **Benjamini–Hochberg FDR** (`p.adjust(..., method = "BH")`). Furthermore, local $I_i$ magnitude and significance depend directly on $W$ (e.g., direct contiguity vs. 10-NN vs. wide physical radius), so neighborhood scale should match the biological hypothesis.

### Bivariate Spatial Correlation: Lee's $L$

Whereas Global and Local Moran's $I$ test a single feature against its neighbors, **Lee's $L$** (*Lee, 2001*) integrates Pearson correlation with spatial lag smoothing to measure whether *two continuous variables* $X$ and $Y$ (e.g., ligand–receptor pairs such as `AREG` and `EGFR`) co-vary across neighborhoods $W = (w_{ij})$:

$$
L_{XY} = \frac{n}{\sum_{i=1}^n \left(\sum_{j=1}^n w_{ij}\right)^2} \cdot \frac{\sum_{i=1}^n \left(\sum_{j=1}^n w_{ij}(x_j - \bar{x})\right) \left(\sum_{j=1}^n w_{ij}(y_j - \bar{y})\right)}{\sqrt{\sum_{i=1}^n (x_i - \bar{x})^2} \sqrt{\sum_{i=1}^n (y_i - \bar{y})^2}}
$$

Under **row-standardized weights** ($\sum_j w_{ij} = 1$, so $\sum_i (\sum_j w_{ij})^2 = n$), the prefactor cancels and **Global Lee's $L_{XY}$** reduces to the tissue-wide mean of **Local Lee's $L_i$** (`spdep::lee()`):

$$
L_i = \frac{n \left(\sum_{j=1}^n w_{ij}(x_j - \bar{x})\right) \left(\sum_{j=1}^n w_{ij}(y_j - \bar{y})\right)}{\sqrt{\sum_{k=1}^n (x_k - \bar{x})^2} \sqrt{\sum_{k=1}^n (y_k - \bar{y})^2}}, \qquad L_{XY} = \frac{1}{n} \sum_{i=1}^n L_i
$$

Unlike Besag's point-pattern $L(r) = \sqrt{K(r)/\pi}$ (which evaluates spatial clustering of discrete point events across physical radii $r$), Lee's $L$ is a lattice correlation metric ($L_{XY} \in [-1, 1]$) for continuous numerical marks—where positive values indicate local co-expression and negative values indicate spatial segregation.

---

## Statistical Models in Downstream Spatial Omics

### 1. Spatially Variable Genes (SVGs)

* **Gaussian Process Models (`SpatialDE`, `nnSVG`):** `SpatialDE` models gene expression with a multivariate normal covariance combining a squared-exponential spatial kernel and non-spatial variance, tested via a Likelihood Ratio Test (LRT). `nnSVG` (*Weber et al., 2023*) uses Nearest-Neighbor Gaussian Processes (NNGPs) with an exponential covariance kernel to achieve **linear $O(n)$ scalability** while fitting a **gene-specific length scale $l_g$**—capturing both broad mucosal/tumor compartments and focal microvascular or immune niches (`HBB`, `IGKC`).
* **Domain-Based Testing (`DESpace`):** Models spot- or cell-level counts with a Negative Binomial GLM conditioned on spatial clusters (*Cai et al., 2024*), testing for differential expression across spatial domains to identify domain-marker SVGs.

### 2. Spot Deconvolution & Spatially-Aware Embeddings

* **Low-Resolution Deconvolution (`RCTD`, `Cell2location`):** Use Negative Binomial or Poisson count regression with matched sc/snRNA-seq reference signatures (such as our `P2CRC` 10x FLEX reference in Modules 16–18) to decompose capture units into estimated cell-type proportions or doublet mixtures.
* **Spatial Embeddings & Homogeneity (`BANKSY`, `SpatialPCA`, `concordex`):** Combine transcriptional profiles with spatial neighborhood structure (`BANKSY` neighbor-augmented PCA, `SpatialPCA` kernel latent factors, and `concordex` neighborhood consolidation) to delineate spatially homogeneous regions (SHRs).

### 3. Cell–Cell Communication (CCC) & Co-Localization

Cells communicate via **autocrine**, **juxtacrine** (direct contact), **paracrine** (soluble factors/vesicles), and **endocrine** signaling. While dissociated scRNA-seq tools (`CellPhoneDB`, `CellChat`, `NicheNet`, `Liana(+)`) infer ligand–receptor interactions between clusters without physical coordinates, spatial transcriptomics restricts candidate interactions to physically proximal neighbors:

* **`SpatialDM` (*Li et al., Nat Commun, 2023*):** Extends Moran's $I$ to a **bivariate spatial correlation metric (Global and Local Moran's $R$)** to detect spatially co-expressed ligand–receptor pairs (e.g., `AREG–EGFR`, `HBEGF–EGFR/ERBB2`):
  $$
  \text{Global Moran's } R = \frac{\sum_i \sum_j w_{ij} (x_i - \bar{x})(y_j - \bar{y})}{\sqrt{\sum_i (x_i - \bar{x})^2} \sqrt{\sum_i (y_i - \bar{y})^2}}
  $$

---

## Ongoing Research, Multi-Sample Extensions & Limitations

Recent Bioconductor packages extend classical spatial statistics to multi-sample, multi-condition, and multi-cellular structure analyses:

* **`spatialFDA` (*Emons et al., 2026*):** Quantifies differential cellular co-localization (CCoL) across experimental conditions by treating point pattern summary curves ($K(r)$, $L(r)$, $G(r)$) as functional data analyzed with **functional Generalized Additive Mixed Models (fGAMM)** and cluster-robust sandwich covariance estimators to account for spatially correlated residuals.
* **`sosta` (*Gunz et al., 2025*):** Reconstructs multi-cellular anatomical structures (e.g., tertiary lymphoid structures, colonic crypts, or invasive tumor nests) via Gaussian kernel density estimation and automated intensity thresholding, storing structures as `sf` polygons for scale-aware morphometric and expression analysis.
* **`DESpace2` & `SpaceHack`:** Extend differential expression to *differential spatial patterns* across conditions (`DESpace2`) and consolidate spatial domain detection via consensus clustering (`SpaceHack`), integrated within the **OSTA** (*Orchestrating Spatial Transcriptomics Analysis with Bioconductor*) framework.

### Key Methodological Limitations

1. **2D Projections of 3D Tissue:** Standard analyses evaluate 2D tissue sections (5–10 µm thick), missing contiguous neighbors along the $z$-axis and introducing tangential sectioning artifacts.
2. **Isotropy & Stationarity Assumptions:** Classical point pattern summaries typically assume directional invariance (isotropy), which breaks down in anisotropic, layered organs such as colonic mucosa or cerebral cortex.
3. **High Dimensionality & Upstream Sensitivity:** Classical spatial statistics were designed for low-dimensional GIS variables rather than 18,000+ genes; biological conclusions remain sensitive to upstream cell segmentation, size-factor normalization, and spatial weight matrix $W$ specification.

---

## Roadmap for Hands-On Jupyter Notebook Exercises

In the spatial statistics notebooks (`19-statistics_VisiumHD_segmented.ipynb`, `day3-1_spatial_stats.ipynb`, and `day3-2_differential_spatial_pattern.ipynb`), we apply these frameworks to our `SpatialExperiment` and `SpatialFeatureExperiment` objects in R/Bioconductor:

```text
=================================================================================
                   SPATIAL STATISTICS NOTEBOOK ROADMAP
=================================================================================

  1. Point Pattern Analysis (spatstat / spatialFDA)
  ├── Convert annotated cell centroids into planar point pattern (ppp) objects
  ├── Compute Ripley's K, Besag's L, pcf, and nearest-neighbor G functions
  └── Contrast homogeneous vs. inhomogeneous K-functions across CRC tissue ROIs

  2. Lattice Autocorrelation & LISA (Voyager / spdep)
  ├── Construct spatial weight matrices W (k-NN, contiguous polygons, distance)
  ├── Compute Global Moran's I / Geary's C and Local Moran's I_i (LISA)
  └── Classify High–High, Low–Low, and outlier spots for key CRC marker genes

  3. Co-Localization & Structure Analysis (SpatialDM / sosta)
  ├── Test bivariate spatial correlation (Moran's R) for ligand–receptor pairs
  └── Reconstruct multi-cellular anatomical structures with density thresholding
=================================================================================
```
