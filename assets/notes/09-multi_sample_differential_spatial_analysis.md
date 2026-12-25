# Multi-Sample & Differential Spatial Analysis

## From Single-Section Spatial Statistics to Multi-Condition Cohorts

In Modules 01–18, we constructed Bioconductor spatial containers (`SpatialExperiment` and `SpatialFeatureExperiment`), removed technical artifacts (`SpotSweeper` and morphological QC gates), normalized library depth (`scuttle::logNormCounts()`), prioritized HVGs and SVGs (Moran's $I$ and `nnSVG`), delineated spatial domains (`BANKSY` and `BayesSpace`), and transferred cell-type annotations (`SingleR` and `RCTD`). In Modules 19–21, we then quantified **single-section, multi-scale spatial architecture** on Human Colorectal Adenocarcinoma (CRC) Patient P2 across all three representations—combining lattice autocorrelation (`Voyager`/`spdep`, LISA, Lee's $L$), point-pattern neighborhood curves (`spatialFDA` `Lcross` vs. `Lcross.inhom` across $r$ = 0–100 µm), and density-based multicellular tumor-nest reconstruction (`sosta`, signed boundary distances, `RCTD` purity auditing, and threshold bracketing).

Every statistical test in Modules 19–21 answered a **within-slide** question: *Is this gene spatially patterned inside Patient P2? Do T cells avoid tumor nests inside this ROI?* Yet biomedical discovery almost never rests on a single tissue slice. Clinical and experimental studies compare **multiple biological replicates across conditions**—such as colorectal carcinoma (`CRC`) versus normal adjacent tissue (`NAT`), onset versus long-duration autoimmunity, or sequential post-injury regeneration stages.

**Module 09 (Multi-Sample & Differential Spatial Analysis)**—accompanying lecture `09_multi_scale_multi_sample_analysis.pdf` and preparing our capstone notebook `22-differential_analysis_VisiumHD_binned_multisamples.ipynb`—bridges single-section spatial description and **cross-condition statistical inference**.

> **Scope & Curriculum Alignment:** Although the original SIB lecture deck is titled *Multi-Scale and Multi-Sample Analysis*, our practical curriculum already introduced the single-section multi-scale foundations (`spatialFDA` radius curves and `sosta` polygon reconstruction) in Modules 19–21. This guide focuses on what changes mathematically and experimentally when moving to **replicated multi-sample cohorts**—specifically nested mixed-effects modeling in `spatialFDA` and `sosta`, and cross-condition **Differential Spatial Pattern (DSP)** testing with `BANKSY + Harmony + DESpace2`.

```text
====================================================================================
                    SPATIAL TRANSCRIPTOMICS PIPELINE POSITION
====================================================================================

[01–18 Core Pipeline]    [19–21 Single-Section Stats]   [22 Multi-Sample Capstone]
┌────────────────────┐   ┌──────────────────────────┐   ┌──────────────────────────┐
│ SPE/SFE, QC, Norm, │──►│ Lattice: Moran's I, LISA,│   │ 1. Diff. Co-localisation │
│ HVGs/SVGs, BANKSY, │   │ Lee's L (Voyager/spdep)  │   │    (spatialFDA / fGAMM)  │
│ BayesSpace, SingleR│   │ Multi-scale (Patient P2):│──►│ 2. Nested Structures     │
│ RCTD Deconvolution │   │ spatialFDA Lcross &      │   │    (sosta / LMMs)        │
└────────────────────┘   │ sosta tumor nests        │   │ 3. Diff. Spatial Patterns│
                         └──────────────────────────┘   │    (BANKSY + Harmony +   │
                                                        │     DESpace2 on CRC/NAT) │
                                                        └──────────────────────────┘
====================================================================================
```

---

## Core Conceptual Shift: Why Multi-Sample Spatial Analysis Is Hard

Moving from one slide to a multi-patient cohort introduces **three fundamental statistical challenges** that standard single-cell or single-slide spatial tools do not solve automatically:

```text
====================================================================================
           THREE STATISTICAL CHALLENGES IN MULTI-SAMPLE SPATIAL COHORTS
====================================================================================

1. Pseudoreplication        2. Unaligned Coordinates    3. Abundance vs. Space
┌─────────────────────────┐ ┌─────────────────────────┐ ┌─────────────────────────┐
│ 40,000 bins ≠ 40,000    │ │ (x, y) pixels on Slide 1│ │ Gene 3× higher everywher│
│ independent samples!    │ │ have NO physical link   │ │ in CRC is globally DE,  │
│ Bins/FOVs/nests inside  │ │ to (x, y) on Slide 2.   │ │ NOT spatially remodeled.│
│ one donor share genetics│ │ Must align histological │ │ Must separate global    │
│ & tissue prep effects.  │ │ DOMAINS, not raw (x, y).│ │ shift from domain shift.│
└────────────┬────────────┘ └────────────┬────────────┘ └────────────┬────────────┘
             ▼                           ▼                           ▼
 Mixed Models / Pseudo-Bulk  Per-Slide BANKSY + Harmony    Domain × Condition GLM
====================================================================================
```

1. **Hierarchical Nesting & Pseudoreplication:** A 4-slide Visium HD cohort may contain ≈ 50,000 16-µm bins, hundreds of tumor glands, or dozens of Fields of View (FOVs), but **the true unit of biological replication is the patient/slide ($N = 4$)**, not the bin ($N = 50,000$). Bins, FOVs, or anatomical structures drawn from the same donor share host genetics, fixation quality, and microenvironment baselines. Treating sub-slide units as independent observations severely underestimates variance and inflates false-positive rates.
2. **No Shared Physical Coordinate System:** Unlike brain atlases registered to a rigid stereotaxic template, human tumor resections and mucosal folds have arbitrary physical orientations and morphologies. Raw `(x, y)` coordinates cannot be overlaid across patients. Cross-sample spatial inference must first translate physical coordinates into **comparable spatial summaries**—either scale-invariant distance curves $y_i(r)$ (`spatialFDA`), geometric structure descriptors (`sosta`), or batch-harmonized histological domains $d = 1, \dots, D$ (`BANKSY + Harmony`).
3. **Global Differential Expression (DE) vs. Spatial Redistribution (DSP):** Standard bulk or pseudo-bulk DE asks whether a gene's overall abundance changes between conditions. Spatial cohorts ask a sharper question: *Does the gene's anatomical location or relative enrichment across tissue compartments change between conditions?* Answering this requires statistical interaction models (`DESpace2`) rather than simple condition main effects.

---

## 1. Multi-Sample Differential Co-Localisation with `spatialFDA`

Cellular co-localisation (CCoL) asks whether two cell lineages (e.g., helper T cells and pancreatic islet cells, or `T cells` and `Tumor` glands) cluster together or avoid one another across physical distance $r$. In Modules 19–21, we plotted `Lcross` and `Lcross.inhom` curves descriptively for Patient P2 across $r$ = 0–100 µm. **`spatialFDA`** ([Emons et al., *bioRxiv*, 2026](https://doi.org/10.1101/2025.02.04.636399)) turns those descriptive curves into a **replicated, multi-condition hypothesis test**.

### The Intuition: Why Compare Entire Curves Instead of Picking One Radius?

Suppose we want to test whether immune infiltration around target cells increases in disease compared to healthy tissue. If we pick a single arbitrary distance cutoff—say $r$ = 20 µm—we risk missing paracrine recruitment occurring at $r$ = 45 µm; conversely, testing 100 separate radii independently triggers massive multiple-testing penalties on strongly correlated points along the same curve.

`spatialFDA` borrows **Functional Data Analysis (FDA)**—the statistical framework where each data point is an *entire smooth curve* $y_i(r)$ rather than a single scalar number—and combines it with mixed-effects regression (`fGAMM`, Functional Generalized Additive Mixed Model).

```text
====================================================================================
                          SPATIALFDA MULTI-SAMPLE WORKFLOW
====================================================================================

  1. Marked Point Patterns     2. Nested Cohort Hierarchy   3. One Curve per FOV
  ┌─────────────────────────┐  ┌─────────────────────────┐  ┌──────────────────────┐
  │ Cell centroids (x, y)   │─►│ Condition (Control/Dis.)│─►│ Edge-corrected       │
  │ + cell-type mark → ppp  │  │  └─ Donor g(i)          │  │ K(r), L(r), or G(r)  │
  └─────────────────────────┘  │      └─ FOV i = 1, 2, … │  │ across r ∈ [0, 100]  │
                               └─────────────────────────┘  └──────────┬───────────┘
                                                                       │
  4. Function-on-Scalar Regression (fGAMM) + Global F-Test             ▼
  ┌────────────────────────────────────────────────────────────────────────────────┐
  │  Observed FOV curve y_i(r)  =  Baseline curve α(r)                             │
  │                              + Donor random-offset curve β_{0,g(i)}(r)         │
  │                              + Condition shift curve β_cond(r)                 │
  │  ──► Global F-test asks: Is β_cond(r) ≠ 0 anywhere across [r_min, r_max]?      │
  └────────────────────────────────────────────────────────────────────────────────┘
====================================================================================
```

### Step-by-Step Mathematical Formulation

1. **Marked Point Pattern (`ppp`) per FOV:** Each segmented cell is represented by its `(x, y)` centroid and categorical lineage label, yielding one planar point pattern per FOV $i$.
2. **Continuous Spatial Summary Curve $y_i(r)$:** For each FOV $i$, an edge-corrected summary function—Ripley's $K(r)$, Besag's variance-stabilized $L(r)$, or nearest-neighbor spacing $G(r)$ (see Note 08)—is evaluated across a grid of physical radii $r \in [r_{\min}, r_{\max}]$.
3. **Functional Generalized Additive Mixed Model (`fGAMM`):** Treating the curve $y_i(r)$ as the response for FOV $i$ belonging to donor $g(i)$ with covariates $X_i$ (e.g., disease stage), `spatialFDA` fits:

   $$
   \mathbb{E}\left[y_i(r) \mid X_i, g(i)\right] = g^{-1}\!\left(\alpha(r) + \beta_{0,g(i)}(r) + \sum_{j=1}^{J} f_j(X_{ji}, r)\right)
   $$

   Each term in this equation has a direct biological meaning:

   * **$\alpha(r)$ (Smooth Population Baseline):** The average co-localisation curve across radius $r$ in the reference/healthy control group.
   * **$\beta_{0,g(i)}(r)$ (Functional Random Intercept per Donor):** Every donor $g(i)$ contributes multiple FOVs (e.g., Healthy Controls `HC1`–`HC3`, Ulcerative Colitis `UC1`–`UC3`, Crohn's Disease `CD1`–`CD3`, each with `fov 1, 2, 3, …`). If Donor `UC1` naturally has denser immune baseline counts across all of their FOVs, $\beta_{0,g(i)}(r)$ absorbs that donor-specific curve offset so correlated FOVs from one patient are never mistaken for independent biological replicates (the functional equivalent of a random intercept `(1 | patient_id)` in [linear mixed-effects models](https://uoftcoders.github.io/rcourse/lec08-linear-mixed-effects-models.html)).
   * **$f_j(X_{ji}, r)$ (Condition Effect Curve, denoted $\beta(r)$ for a categorical contrast):** A smooth curve showing **how much higher or lower** co-localisation is in the disease condition relative to the reference baseline at every physical distance $r$. Where $\beta(r) > 0$, the disease group shows stronger co-localisation at scale $r$; where $\beta(r) \approx 0$, there is no difference from control.
   * **$g^{-1}(\cdot)$:** Optional inverse link function matching the response scale (typically identity for variance-stabilized $L(r)$ or logit/probit transformations for bounded probabilities $G(r)$).

4. **Global Functional $F$-Test:** Rather than testing radius by radius, `spatialFDA` tests the entire condition effect curve at once:

$$
H_0: \beta(r) = 0, \quad \forall r \in [r_{\min}, r_{\max}] \qquad \text{vs.} \qquad H_1: \exists\, r \in [r_{\min}, r_{\max}] \text{ s.t. } \beta(r) \neq 0
$$

> **How to Read `spatialFDA` Output Plots (Global Test vs. Pointwise Bands):** Formal statistical significance comes strictly from the **global $F$-test $p$-value** across the entire radius domain $[r_{\min}, r_{\max}]$ (adjusted via BH-FDR when screening many cell-type pairs). Once a cell-type pair is globally significant, we inspect the plotted $\beta(r)$ curve and its shaded pointwise confidence band as an **exploratory guide** to see *which physical distances* (e.g., direct juxtacrine contact at 10–25 µm vs. broader neighborhood enrichment at 50–100 µm) drive the biological shift.

### Biological Case Study: Type 1 Diabetes (T1D) Islet Infiltration

Applied to **845 imaging mass cytometry (IMC) FOVs nested within 12 human pancreas donors** ([Damond et al., *Cell Metab*, 2019](https://doi.org/10.1016/j.cmet.2018.11.014); 4 non-diabetic controls, 4 onset T1D, 4 long-duration T1D):

* **Pre-Filtering Missing Cell Populations:** If a cell lineage has been biologically destroyed in one condition—such as autoimmune loss of insulin-producing `beta` cells in long-duration T1D, or ultra-sparse `naiveTc` cells—cross-distance curves become undefined or noisy. `spatialFDA` explicitly screens minimum cell intensities first and masks untestable pairs (`×`).
* **Scale-Resolved $\delta$–Th Co-Localisation:** Modeling border-corrected cross-$G(r)$ spacing curves ($r$ = 0–100 µm) between pancreatic somatostatin-producing `delta` cells and helper T (`Th`) cells reveals a sharp positive `Onset` effect curve $\beta_{\text{Onset}}(r)$ peaking at ≈ 1.4 across short radii (10–30 µm) and tapering to ≈ 0.5 by $r$ = 100 µm (entirely above 0), whereas the `Long-Duration` curve $\beta_{\text{Long}}(r)$ hovers flat near ≈ 0.25 with confidence bands straddling 0. Biologically, `Th` cells actively crowd around islet endocrine cells specifically during acute T1D onset before receding in chronic disease.

---

## 2. Multicellular Anatomical Structures Across Cohorts with `sosta`

Cells in solid organs organize into higher-order **multicellular anatomical units** whose geometry directly governs physiological function ("form reflects function"—such as absorptive villi and crypts in the ileum, white-pulp lymphoid follicles in the spleen, or invasive glandular nests in colorectal carcinoma). **`sosta`** ([Gunz et al., *bioRxiv*, 2025](https://doi.org/10.1101/2025.10.07.680906)) shifts the unit of comparison from individual cells to **reconstructed `sf` tissue structures** across multi-patient cohorts.

### Recap & Extension: From Reconstructed Polygons to Cohort Features

In Modules 19–21, we used `sosta` on single-section Patient P2 (`SingleR_level1 == "Tumor"`) by smoothing point locations with an edge-corrected Gaussian kernel $\hat{\lambda}(u) = e(u) \sum_i k(x_i - u)$ and slicing above an intensity threshold to extract contiguous `sf` polygons. Across a multi-sample cohort, every reconstructed structure yields quantitative readouts at two levels:

1. **Structure-Level Morphometrics:** Physical area, perimeter, compactness, gland/crypt wall thickness (`fibreWidth`), and intrinsic polarity axes.
2. **Cell-to-Structure Relationships:** Internal lineage proportions, infiltration densities, and signed boundary distances (negative inside the structure, positive outside).

> **Practical Bottleneck — Consistent Structure Definition Across Slides:** As we proved empirically on Patient P2 (Modules 19–21), `sosta` polygon boundaries are highly sensitive to the density cutoff (e.g., shifting Xenium thresholds across 2.500e-03 → 5.433e-03 → 9.500e-03 traded `Tumor` recall from 99.7% down to 62.1% while lifting purity from 85.7% to 98.0%). In a multi-sample study, applying erratic per-slide thresholds would confound biological morphological change with segmentation drift, making calibrated, consistent density estimation essential.

### Biological Case Studies

1. **Colorectal Adenoma-to-Carcinoma Progression ([Crowell et al., *bioRxiv*, 2025](https://doi.org/10.1101/2025.06.23.660674)):** Directly paralleling our CRC model system, `sosta` reconstructs epithelial glands across human colorectal tumorigenesis and measures `fibreWidth` (epithelial wall/cord thickness). Instead of relying on qualitative pathology grading alone, `fibreWidth` tracks architectural dysplasia continuously: thin, single-layered healthy colonic crypts (`110_REF`, median ≈ 120) thicken progressively across premalignant tubulovillous adenomas (`110_TVA1` ≈ 175 → `110_TVA2` ≈ 205 → `110_TVA3` ≈ 240) and peak in fused, cribriform invasive colorectal carcinoma sheets (`110_CRC` ≈ 270).
2. **Intrinsic Polarity Axes in Tonsil Germinal Centers (10x Genomics, 2025):** Inside reconstructed germinal center polygons, `sosta` defines a continuous normalized anatomical axis running from the dark zone (`DZ` = 0.00) to the light zone (`LZ` = 1.00). Projecting expression along this internal coordinate recovers classic B-cell maturation without manual sub-clustering: mitotic centroblast and immunoglobulin transcripts peak at the `DZ` pole (`MKI67`, `TOP2A`, `TUBB`, `JCHAIN`, `IGKC`, `IGHG1`) and transition smoothly into antigen-presentation and activation programs at the `LZ` pole (`IGHD`, `CIITA`, `CD83`, `IGIP`).

### Multi-Sample Inference: Why Linear Mixed-Effects Models (LMMs) Are Mandatory

Suppose we reconstruct 40 colonic crypts or pancreatic islets per slide across 12 patients ($12 \times 40 = 480$ structures total) and want to test whether `fibreWidth` or islet area differs between disease and control.

```text
====================================================================================
             HIERARCHICAL NESTING OF ANATOMICAL STRUCTURES IN SOSTA
====================================================================================

Condition (CRC vs. NAT)
 └── Patient / Donor (e.g., P1, P3, P5)        ◄── True biological replicate level
      └── Slide / Tissue Section               ◄── Shared sectioning & staining
           └── Structure Polygon (1, 2, …, M)  ◄── Correlated sub-observations!

Naive t-test / Wilcoxon across all M structures:
  Treats 480 structures as 480 independent patients
            └──► Empirical FDR balloons to ~20%!

Linear Mixed-Effects Model: feature ~ condition + (1 | patient_id / slide_id)
  Accounts for within-donor & within-slide variance
            └──► Restores nominal 5% FDR control
====================================================================================
```

> **Empirical Proof of Type I Error Inflation:** In semi-synthetic benchmarks on the Damond et al. T1D cohort (Gunz et al., *bioRxiv*, 2025*), testing structure-level features across conditions without accounting for patient/slide nesting inflated the **False Discovery Rate (FDR) up to ≈ 20%** at a nominal α = 0.05 cutoff. Fitting **Linear Mixed-Effects Models (LMMs)** with hierarchical random intercepts for donor and tissue section absorbed within-patient correlation and restored exact **5% FDR** calibration.

---

## 3. Differential Spatial Pattern (DSP) Analysis with `DESpace2` (Focus of Notebook 22)

While `spatialFDA` compares cell-type point patterns and `sosta` compares multicellular polygon geometry, **`DESpace`** (v2.0.0+, implementing **`DESpace2`**; [Cai, Robinson & Tiberi, *bioRxiv*, 2025](https://doi.org/10.1101/2025.03.14.643272)) answers the central **gene-discovery question** of our capstone notebook (`22-differential_analysis_VisiumHD_binned_multisamples.ipynb`): *Which genes change their spatial expression pattern across experimental conditions?*

### Intuition: SVG vs. Global DE vs. Differential Spatial Pattern (DSP)

Students transitioning from scRNA-seq or single-slide spatial analysis frequently confuse **Spatially Variable Genes (SVGs)**, **globally Differentially Expressed (DE) genes**, and **Differential Spatial Pattern (DSP) genes**. Contrasting a simple two-domain tissue (Epithelium vs. Stroma) across two conditions (`NAT` vs. `CRC`) makes the distinction completely transparent:

```text
===================================================================================
    INTUITIVE DISTINCTION: SVG vs. GLOBAL DE vs. DIFFERENTIAL SPATIAL PATTERN
===================================================================================

                  NAT (Normal Control)        CRC (Colorectal Tumor)
               ┌────────────┬──────────┐   ┌────────────┬───────────┐
Gene Category  │ Epithelium │  Stroma  │   │ Epithelium │  Stroma   │ DSP?
───────────────┼────────────┼──────────┼   ┼────────────┼───────────┼──────────────
1. Pure SVG    │    HIGH    │   low    │──►│    HIGH    │   low     │ NO
 (e.g. PIGR)   │    (100)   │   (10)   │   │    (100)   │   (10)    │ (Same ratio)
───────────────┼────────────┼──────────┼   ┼────────────┼───────────┼──────────────
2. Global DE   │  moderate  │   low    │──►│    HIGH    │ moderate  │ NO
 (3× uniform)  │    (30)    │   (10)   │   │    (90)    │   (30)    │ (3× in both!)
───────────────┼────────────┼──────────┼   ┼────────────┼───────────┼──────────────
3. True DSP    │    low     │   low    │──►│    low     │ VERY HIGH │ YES!
 (e.g. COL12A1)│    (10)    │   (15)   │   │    (10)    │  (180)    │ (Niche shift)
───────────────┼────────────┼──────────┼   ┼────────────┼───────────┼──────────────
4. True DSP    │    HIGH    │   low    │──►│  moderate  │ moderate  │ YES!
(Loss/invasion)│    (120)   │   (10)   │   │    (60)    │   (65)    │ (Relocated)
===================================================================================
```

* **Case 1 — Pure SVG, Not DSP:** The gene is strongly enriched in Epithelium over Stroma (10:1 ratio) in `NAT`, and maintains that exact same 10:1 Epithelium-to-Stroma enrichment in `CRC`. It is spatially variable *within* each slide, so there is a **Domain main effect ($\beta_d \neq 0$)**, but its spatial pattern did not change across conditions ($\beta_{c_i d} = 0$).
* **Case 2 — Pure Global DE, Not DSP:** Expression triples uniformly in `CRC` across *every* compartment (Epithelium 30 → 90; Stroma 10 → 30). On a log scale, both domains shifted up by $+\log(3)$, so the relative Epithelium-to-Stroma ratio remains 3:1 in both conditions. There is a **Condition main effect ($\beta_{c_i} \neq 0$)**, **not** a spatial pattern change ($\beta_{c_i d} = 0$).
* **Cases 3 & 4 — True DSP Genes ($\beta_{c_i d} \neq 0$):** A gene surges specifically inside one histological niche in `CRC` while staying baseline elsewhere (Case 3, e.g., desmoplastic matrix gene `COL12A1` activating specifically inside `CRC` stroma), loses its compartment restriction and spreads ectopically across boundaries (Case 4), or flips domain enrichment entirely. **DSP equals a statistically significant Domain × Condition interaction.**

---

### Step 1: Building Shared Spatial Domains Across Slides (`BANKSY + Harmony`)

To test a Domain × Condition interaction, **Domain 1 on a `CRC` slide must represent the same biological compartment as Domain 1 on a `NAT` slide**. If we simply concatenated four slides and ran spatial clustering naively, two bugs would occur: (1) spatial neighbor search could draw edges between separate slides if coordinates overlap, and (2) patient-specific batch effects would cause each slide to form its own private clusters (`Cluster 1` = Patient 1, `Cluster 2` = Patient 5), making cross-condition domain comparison impossible.

In Notebook 22, we build **aligned, batch-harmonized spatial domains** through a strict five-step sequence:

```text
====================================================================================
         MULTI-SAMPLE SHARED DOMAIN PIPELINE (NOTEBOOK 22, SECTION 4)
====================================================================================
Slide 1 (Cancer_P1) ──► computeBanksy(k_geom=20) ─┐
Slide 2 (Cancer_P5) ──► computeBanksy(k_geom=20) ─┼─► cbind() ─► runBanksyPCA(λ=0.8,
Slide 3 (Normal_P3) ──► computeBanksy(k_geom=20) ─┤              group="sample_id")
Slide 4 (Normal_P5) ──► computeBanksy(k_geom=20) ─┘                     │
       ▲                                                                ▼
(Isolated per-slide                                           Harmony::RunHarmony(
 physical neighbors!)                                         vars_use="sample_id")
                                                                        │
Shared Domains ("cluster", d = 1..D) ◄── Leiden (res=0.25) + SNN ◄──────┘
      │
      ▼
Validate Domain Biology via scrapper::scoreMarkers.se() + Local FLEX SingleR
====================================================================================
```

1. **Sample-Blocked HVG Selection:** `scran::modelGeneVarByPoisson(..., block = sample_id)` models mean–variance trends within each slide separately before pooling variance estimates, ensuring top 1,000 HVGs reflect genuine intra-tissue biology rather than slide-to-slide baseline offsets.
2. **Isolated Per-Slide `BANKSY` Neighborhood Aggregation (`k_geom` = 20):** Running `Banksy::computeBanksy()` inside a per-slide loop guarantees that every bin's neighborhood expression vector averages *only* physical neighbors on that exact tissue section (mirroring how `colGraph(sfe_mult, "knn5", sample_id = s_id)` isolates spatial graphs per slide).
3. **Group-Scaled Spatio-Molecular PCA (λ = 0.8):** After recombining slides with `cbind()`, `Banksy::runBanksyPCA(..., lambda = 0.8, npcs = 15, group = "sample_id")` uses the domain-segmentation regime (λ = 0.8, weighting local microenvironment heavily as established in Note 06 & Note 07) while centering/scaling features within each `sample_id` prior to SVD.
4. **`Harmony` Batch Correction on `PCA_banksy`:** `harmony::RunHarmony(..., vars_use = "sample_id")` iteratively aligns slide- and donor-specific technical shifts in the 15-dimensional `BANKSY` PCA embedding so homologous tissue niches (e.g., colonic crypt epithelium, smooth muscle, desmoplastic/lamina propria stroma) co-embed across `CRC` and `NAT` without erasing disease-driven domain expansion.
5. **Leiden Partitioning & Independent Biological Naming:** Clustering the top 10 harmonized dimensions (`makeSNNGraph(..., k = 20)` + `cluster_leiden(..., resolution = 0.25)`) yields shared domain IDs (`sfe_mult[["cluster"]]`). Because Leiden assigns arbitrary integers (`1`, `2`, `3`, …), Notebook 22 objectively names each shared domain by cross-checking `scrapper::scoreMarkers.se()` against **`SingleR` label transfer from patient-matched 10x Chromium FLEX scRNA-seq (`GSE280311`)** staged locally in `data/FLEX/`.

> **Critical Prerequisite — Compartment-Balanced ROI Selection:** If a `CRC` crop contained 100% solid tumor with zero stroma while a `NAT` crop contained 100% submucosa with zero epithelium, certain domains would have zero counts in an entire condition, breaking interaction estimation. In Notebook 22, landmark-guided 2,000 × 2,000 µm ROIs are deliberately placed across epithelial/tumor and stromal/muscular interfaces on all four slides so shared tissue compartments are populated across both `CRC` and `NAT`.

---

### Step 2: Strict Cross-Sample Gene Filtering

Before fitting `DESpace2`, we exclude lowly expressed genes using an **"ALL-samples" intersection rule** rather than a pooled total-count sum. Specifically, Notebook 22 computes per-slide total UMI counts and non-zero bin counts via sparse matrix multiplication (`gene_counts %*% sample_mat`) and retains only genes achieving:

* **Total UMI counts ≥ 50** *and* **≥ 20 non-zero bins in EVERY slide** (`colMeans(sel_matrix) == 1`), after stripping mitochondrial transcripts (`^MT-`).

Why require the floor in *all four* slides? If a gene has 400 counts in `Cancer_P5` purely from a donor-specific clonal burst, 0 counts in `Cancer_P1`, and 1–2 stray background counts in `NAT`, domain-level pseudo-bulk cells collapse to all-zeros in multiple replicates, causing unstable Negative Binomial dispersion estimates and boundary log-fold-change artifacts. Requiring consistent detectability across all four slides focuses statistical power (and BH-FDR correction) on reliably measured transcripts.

---

### Step 3: Domain-Level Pseudo-Bulk Aggregation & Negative Binomial GLM

Remember Challenge #1 (Pseudoreplication): fitting a regression directly across 50,000 spatially autocorrelated 16-µm bins as if they were 50,000 independent observations would massively inflate $p$-values. **`DESpace2` solves pseudoreplication by aggregating raw integer bin counts into domain-level pseudo-bulk profiles.**

```text
================================================================================
        HOW DESPACE2 COLLAPSES BINS INTO PSEUDO-BULK OBSERVATIONS (X_id)
================================================================================

50,000+ Bins across 4 Slides              4 Slides × D Shared Domains (e.g. D=5)
┌──────────────────────────┐              ┌───────────┬──────┬──────┬───┬──────┐
│ Slide i ∈ {              │ Sum raw UMIs │ Sample i  │ Dom1 │ Dom2 │ … │ Dom5 │
│ P1CRC,P5CRC,P3NAT,P5NAT} │ ───────────► ├───────────┼──────┼──────┼───┼──────┤
│ Shared Domain d ∈ 1..D   │  per (i, d)  │ Normal_P3 │ X_11 │ X_12 │ … │ X_15 │
│ Raw integer counts       │              │ Normal_P5 │ X_21 │ X_22 │ … │ X_25 │
└──────────────────────────┘              │ Cancer_P1 │ X_31 │ X_32 │ … │ X_35 │
                                          │ Cancer_P5 │ X_41 │ X_42 │ … │ X_45 │
                                          └───────────┴──────┴──────┴───┴──────┘
                                                             │
                                                             ▼
                                          20 Pseudo-Bulk Count Profiles per Gene
                                         Modeled via edgeR Negative Binomial GLM
================================================================================
```

For each retained gene, let $X_{id}$ be the summed raw integer UMI count in **sample $i$** ($i = 1, \dots, N$) and **shared spatial domain $d$** ($d = 1, \dots, D$), where sample $i$ belongs to experimental condition $c_i \in \{\text{NAT}, \text{CRC}\}$. `DESpace2` models $X_{id}$ via `edgeR`'s Negative Binomial Generalized Linear Model:

$$
X_{id} \sim \text{NB}(\mu_{id}, \phi)
$$

$$
\log(\mu_{id}) = \log(M_{id}) + \beta_d + \beta_{c_i} + \beta_{c_i d}
$$

Every piece of this log-linear equation plays a distinct protective role:

* **$\phi$ (Gene-Wise NB Dispersion):** Captures biological replicate variability (overdispersion above Poisson sampling noise) between patients within the same condition and domain.
* **$\log(M_{id})$ (Effective Library-Size Offset):** If `Cancer_P5` has 3,500 bins in Domain 3 (or deeper sequencing) while `Normal_P3` has only 600 bins in Domain 3, $X_{id}$ will naturally be much larger in `Cancer_P5` simply because more bins/UMIs were summed. The TMM-adjusted effective library size $M_{id}$ enters as a fixed offset so $\mu_{id} / M_{id}$ compares **relative transcript concentration** inside Domain $d$, completely correcting for differences in domain area (bin count) and sequencing depth! *(This is also why `DESpace` requires raw integer `counts`, never pre-logged `logcounts`.)*
* **$\beta_d$ (Spatial Domain Main Effect):** Baseline expression profile across domains in the reference condition (`NAT`). Absorbs pure within-slide spatial structure (Case 1 in our table above).
* **$\beta_{c_i}$ (Condition Main Effect):** Tissue-wide up- or down-regulation in `CRC` vs. `NAT` shared equally across domains. Absorbs pure global DE (Case 2 in our table above).
* **$\beta_{c_i d}$ (Domain × Condition Interaction — The DSP Target):** Measures whether the *difference between domains* changes between `CRC` and `NAT` (equivalently, whether the `CRC` vs. `NAT` log-fold-change inside Domain $d$ differs from the rest of the tissue). Testing $\beta_{c_i d} = 0$ isolates **true spatial remodeling** (Cases 3 & 4).

---

### Step 4: Global (`dsp_test`) vs. Domain-Specific (`individual_dsp`) Testing

`DESpace2` provides two complementary ways to interrogate the interaction terms $\beta_{c_i d}$:

```text
=======================================================================================
           TWO COMPLEMENTARY HYPOTHESIS TESTS IN DESPACE2 (NOTEBOOK 22)
=======================================================================================

1. Global Multi-Domain Test: dsp_test()
   • Design: Retains all D shared domains simultaneously (1, 2, …, D)
   • Null Hypothesis H_0: β_{c_i, 1} = β_{c_i, 2} = … = β_{c_i, D} = 0
     (Omnibus test across D - 1 interaction degrees of freedom)
   • Answers: "Does this gene's spatial distribution shift ANYWHERE across the tissue?"
   • Limitation: Flags that a shift occurred, NOT which specific domain drove it.

2. Individual Target-Domain Test: individual_dsp()
   • Design: Collapses cluster labels into Binary Target ("1") vs. Rest of Tissue ("0")
     (e.g., Fibroblast-enriched Stromal Domain = "1" vs. all other compartments = "0")
   • Null Hypothesis H_0: β_{CRC, Target=1} = 0  (Focused 1-df interaction contrast!)
   • Answers: "Does CRC vs. NAT expression shift SPECIFICALLY inside this niche
     more (or less) than across the surrounding tissue?"
   • Bonus: Runs much faster when binarized to a single biologically chosen domain,
     and pairs directly with DESpace::FeaturePlot() contour overlays.
=======================================================================================
```

### Understanding the `QLF` vs. `LRT` Sensitivity Audit in Small Cohorts

In Sections 5 and 6 of Notebook 22, we run both `test = "QLF"` (default) and `test = "LRT"` side-by-side and compare their significant gene counts at `FDR` ≤ 0.05. Why do these two `edgeR` tests behave so differently on our 4-slide (`2 CRC` vs. `2 NAT`) cohort?

| Test Option | Statistical Mechanism | Residual Degrees of Freedom (2 vs. 2 Cohort) | Practical Behavior in Small Spatial Cohorts |
| :--- | :--- | :--- | :--- |
| **`test = "QLF"`** *(Default)* | **Quasi-Likelihood $F$-Test:** Estimates an extra gene-specific quasi-dispersion parameter with empirical Bayes shrinkage and accounts for dispersion estimation uncertainty via an $F$-distribution. | Very small residual df: with 4 slides × $D$ domains (e.g., $4 \times 2 = 8$ pseudo-bulk rows in a binary domain test minus 4 model parameters = **only 4 residual df** before empirical Bayes prior df moderation!). | **Highly conservative (strict FDR control):** Protects strongly against false positives in noisy genes, but can have low discovery power when $N = 2$ slides per group—sometimes yielding very few hits at `FDR` ≤ 0.05. |
| **`test = "LRT"`** | **Likelihood Ratio Test:** Compares the full NB GLM (with $\beta_{c_i d}$) against the reduced NB GLM (without $\beta_{c_i d}$) treating the trended/tagwise NB dispersion $\phi$ as known, evaluated against a $\chi^2$ reference distribution. | Asymptotic $\chi^2$ test (`df` = $D - 1$ for global test; `df` = 1 for binary `individual_dsp()`), bypassing the small-denominator $F$-distribution penalty. | **Higher sensitivity (exploratory power):** Substantially increases candidate recovery in pilot 2 vs. 2 cohorts (recovering canonical stromal remodeling hits like `COL12A1`), at the trade-off of slightly more permissive false-positive rates. |

> **Practical Takeaway for Notebook 22:** Always treat `QLF` hits as your highest-confidence, dispersion-moderated core discoveries, and use the `QLF` vs. `LRT` audit in small pilot cohorts ($N = 2$ vs. $2$) to understand whether modest hit counts reflect true absence of biology or limited replicate degrees of freedom—verifying top `LRT` candidates visually across all four slides with `plotCoords()` and `DESpace::FeaturePlot()`.

### Biological Case Studies (DSP)

1. **Axolotl Brain Regeneration (`ARTISTA` Stereo-seq, *Wei et al., Science, 2022*):** Across **16 sections spanning 5 post-injury time points** (`2`, `5`, `10`, `15`, and `20 DPI`, 3–4 replicates per stage) integrated via `BANKSY + Harmony`, `DESpace2` pinpoints time-resolved DSP trajectories such as **`TNC`** (Tenascin-C, a pro-regenerative extracellular matrix glycoprotein), which transiently concentrates along the wound/neurogenic niche during early injury phases before redistributing as cortical architecture heals.
2. **Human Colorectal Carcinoma vs. Normal Adjacent Tissue (`GSE280318` Visium HD Cohort, [de Oliveira et al., *Nat Genet*, 2025](https://doi.org/10.1038/s41588-025-02193-3)):** Comparing **2 `CRC` resections (`Cancer_P1`, `Cancer_P5`) against 2 `NAT` controls (`Normal_P3`, `Normal_P5`)**, global `dsp_test()` flags compartment-remodeled transcriptional programs across the malignant mucosa–stroma axis, while binarized stromal `individual_dsp(..., test = "LRT")` highlights **`COL12A1`** (Collagen Type XII Alpha 1, a canonical cancer-associated fibroblast fibril-associated collagen that cross-links collagen I fibrils during desmoplasia). Visualizing `COL12A1` inside the stromal domain contour via `DESpace::FeaturePlot()` confirms intense, spatially expanded upregulation throughout the reactive `CRC` desmoplastic stroma compared to faint, restricted lamina propria/submucosal expression in `NAT`.

---

## Summary Comparison: Multi-Sample Spatial Frameworks

| Framework | Analytical Unit | Spatial Input Representation | Core Multi-Sample Model | How Nested Replicates Are Handled | Primary Biological Question |
| :--- | :--- | :--- | :--- | :--- | :--- |
| **`spatialFDA`** | Continuous distance scales $r \in [r_{\min}, r_{\max}]$ | Marked cell centroids (`ppp`) → summary curve $K(r)$, $L(r)$, or $G(r)$ per FOV | Functional GAMM (`fGAMM`) + global functional $F$-test | Functional random intercept curve $\beta_{0,g(i)}(r)$ per donor | Does cell–cell co-localisation or immune infiltration across physical radii change between conditions? |
| **`sosta`** | Multicellular anatomical structures | Cross-validated KDE + density cutoff → `sf` polygons | Linear Mixed-Effects Models (LMMs) on polygon features | Hierarchical random intercepts `(1 \| patient / slide)` | Do gland/islet geometry (`fibreWidth`, area), internal polarity, or border infiltration shift across stages? |
| **`DESpace2`** | Shared histological domains ($d = 1, \dots, D$) | Raw counts + per-slide `BANKSY` + `Harmony` domains → `Sample × Domain` pseudo-bulk | `edgeR` Negative Binomial GLM (`QLF` or `LRT`) on $\beta_{c_i d}$ | Collapses correlated bins into 1 pseudo-bulk sum $X_{id}$ per `(sample, domain)` | Which genes exhibit **Differential Spatial Patterns (DSP)**—changing domain enrichment across conditions? |

---

## Capstone Practical Guide: Notebook 22 (`Visium HD` 16-µm Multi-Sample Cohort)

### Why Notebook 22 Focuses Exclusively on the Visium HD Binned Cohort

In Modules 01–21, we systematically executed every analytical step across three parallel spatial architectures (**Visium HD 16-µm binned**, **Visium HD StarDist-segmented cells**, and **Xenium In Situ imaging**) on Patient P2. For the multi-sample differential capstone (`22-differential_analysis_VisiumHD_binned_multisamples.ipynb`), auditing the public [de Oliveira et al. (*Nature Genetics*, 2025)](https://doi.org/10.1038/s41588-025-02193-3) SuperSeries (`GSE280318`) and 10x Genomics CloudFront repositories reveals why **Visium HD 16-µm binned** is the sole architecture supporting a lightweight, self-contained `CRC` vs. `NAT` differential workflow:

| Spatial Architecture | Public Cohort Reality (`GSE280318` / 10x Genomics) | Capstone Decision |
| :--- | :--- | :--- |
| **Visium HD Segmented Cells** (`cellSeg`/`nucSeg`) | Pre-computed Space Ranger v4+ `segmented_outputs.tar.gz` polygons were released by 10x Genomics **only for showcase slide `P2CRC`**. Segmenting `P1CRC`, `P5CRC`, `P3NAT`, and `P5NAT` from scratch would require downloading 47.67 GB of 2-µm tarballs + ≈ 15–20 GB of `.btf` whole-slide scans and running external Python StarDist/Bin2Cell pipelines. | **Omitted:** Whole-slide Python image segmentation across 65+ GB of raw archives lies outside a reproducible Bioconductor R course. |
| **Xenium In Situ Imaging** | Both GEO (`GSE280314`: `P1CRC`, `P2CRC`, `P5CRC`) and 10x CloudFront (`P1CRC` 12.11 GB, `P5CRC` 12.86 GB) profile **CRC tumors only**—neither `P3NAT` nor `P5NAT` was ever assayed on Xenium. | **Omitted:** Without `NAT` control sections, a `CRC` vs. `NAT` differential contrast cannot be formulated. |
| **Visium HD Binned Cohort** (`8 µm` → `16 µm` grid) | All four slides (`P1CRC`, `P5CRC`, `P3NAT`, `P5NAT`) are archived on GEO (`GSE280315`) as compact 8-µm matrices (0.59 GB total) and on 10x CloudFront as `_spatial.tar.gz` H&E image bundles (0.26 GB total), bypassing the 47.67 GB full v3.0 tarballs. | **Adopted (0.85 GB Hybrid Strategy):** Exact 2 × 2 sparse pooling of cropped 8-µm ROIs reproduces native 16-µm Space Ranger UMI counts in < 2% of the raw download footprint. |

---

### Technical Nuances & Design Choices to Watch For in Notebook 22

To make every code block in `22-differential_analysis_VisiumHD_binned_multisamples.ipynb` intuitive before running it, keep five practical implementation details in mind:

1. **Exact 2 × 2 Sparse Matrix Pooling (`8 µm` → `16 µm`) & Image Scale Factors:**
   * *How 2 × 2 pooling works:* Space Ranger tiles Visium HD slides on a regular integer array `(array_row, array_col)`. Integer division by 2 (`array_row %/% 2L`, `array_col %/% 2L`) maps every block of four adjacent 8-µm bins (64 µm² each) to their exact parent 16-µm square (256 µm²). Multiplying the sparse 8-µm count matrix by a binary indicator matrix (`cnt8 %*% agg_mat`) sums UMI counts losslessly in milliseconds while averaging full-resolution pixel centroids.
   * *Protecting `scalefactors_json.json`:* When staging GEO 8-µm matrices alongside 10x `_spatial.tar.gz` H&E images, we copy **only** the `.png`/`.jpg` image files from the 10x bundle and **never overwrite** GEO's 8-µm `scalefactors_json.json` or `tissue_positions.parquet`, ensuring `microns_per_pixel` and `lowres`/`hires` image alignment remain exact.

2. **Partial Donor Pairing (`P5CRC` & `P5NAT` Share Patient P5):**
   * Inspecting `cohort_manifest` shows four slides drawn from **three donors**: `Cancer_P1` (`P1`), `Normal_P3` (`P3`), and a matched tumor/normal pair `Cancer_P5` + `Normal_P5` (`P5`).
   * Because only one donor is paired across this tiny 4-slide cohort, adding a fixed patient blocking term (`~ patient_id + domain * condition`) would consume degrees of freedom and leave unpaired donors confounded with condition. Notebook 22 therefore tracks `patient_id` explicitly in `colData` while fitting the standard unpaired `DESpace2` contrast (`condition` = `NAT` reference vs. `CRC`), noting that larger clinical cohorts with matched tumor–normal pairs should incorporate donor blocking or mixed-effects structures.

3. **Landmark-Guided 2,000 × 2,000 µm ROIs & Replacing Degraded Tissue in `Normal_P3`:**
   * Rather than guessing pixel coordinates blindly, Section 2 renders full-slide H&E images overlaid with `pxl_col_in_fullres` (X) and `pxl_row_in_fullres` (Y) axes at 5,000-pixel intervals so square 2,000 × 2,000 µm windows (`round(2000 / mpp)`) can be placed directly over viable epithelial–stromal interfaces.
   * Notably, in `Normal_P3` (`P3NAT`), the legacy workshop crop overlapped necrotic/degraded mucosa and empty luminal space; selecting an intact, well-preserved colonic mucosal fold ensures clean `NAT` crypt and lamina propria baselines for `BANKSY + Harmony` and `DESpace2`.

4. **Independent Domain Validation Using Local Matched `FLEX` scRNA-seq (`data/FLEX/`):**
   * Instead of guessing which `BANKSY + Harmony + Leiden` integer cluster represents desmoplastic stroma for Section 6 (`individual_dsp()`), Section 4 loads Lane 1 of the **same patients' matched 10x FLEX FFPE scRNA-seq profiles (`GSE280311`: `P1CRC`, `P5CRC`, `P3NAT`, `P5NAT`)** already present locally in `data/FLEX/`.
   * Cross-tabulating `cluster` against `SingleR_level1` proportions (alongside `scrapper::scoreMarkers.se()`) allows the code to **programmatically select the shared domain with maximum `Fibroblast` enrichment** present across all four slides (`dom_slide_counts >= 20`), making the workflow completely self-documenting and resilient to cluster-ID permutations.

5. **Coordinate Convention & `sf_dim = 400` in `DESpace::FeaturePlot()`:**
   * `ggspavis::plotCoords()` reads `spatialCoords(sfe)` (`pxl_col_in_fullres`, `pxl_row_in_fullres`) and defaults to `y_reverse = TRUE` so plots match top-to-bottom microscope H&E images.
   * By contrast, `DESpace::FeaturePlot()` draws polygon outlines around the target binarized domain (`cluster = "1"`) using `colData` columns named `row` and `col` without automatic Y-inversion, and scales Visium HD bin geometry via `platform = "VisiumHD"` and `sf_dim = 400` (matching our 16-µm bin pitch). Mapping `row = pxl_col_in_fullres` and `col = -pxl_row_in_fullres` into `colData(sfe_dsp)` aligns `FeaturePlot()` upright in the exact same orientation as `plotCoords()` and the H&E overviews.

---

### End-to-End Execution Roadmap for Notebook 22

```text
===================================================================================
       NOTEBOOK 22: MULTI-SAMPLE VISIUM HD DSP EXECUTION ROADMAP
===================================================================================

Section 1: Lightweight Hybrid Staging (0.85 GB Total)
├── Download GSE280315 8-µm HDF5 matrices, parquet coordinates & JSON scale factors
├── Merge 10x _spatial.tar.gz hires H&E images without overwriting 8-µm JSONs
└── Stage Cancer_P1, Cancer_P5, Normal_P3, Normal_P5 in Space Ranger folder layout

Section 2: Full-Slide Ingestion & 2,000 × 2,000 µm ROI Selection
├── Import 8-µm slides via VisiumIO::TENxVisiumHD(), filter in_tissue == 1
├── Render full-slide H&E pixel-grid overviews & place compartment-balanced ROIs
└── Export reproducible pixel/µm bounds to visiumhd_roi_table.csv

Section 3: Exact 2 × 2 Pooling (8 µm → 16 µm), QC Floor & SFE Upgrade
├── Pool 2 × 2 8-µm blocks (cnt8 %*% agg_mat) into exact 16-µm Space Ranger bins
├── Apply Module 05 QC floor (sum ≥ 125, detected ≥ 125, Mito ≤ 15%) & drop ^MT-
├── Normalize logcounts via scrapper (preserving raw integer counts for edgeR)
└── Convert to SpatialFeatureExperiment & build isolated per-slide knn5 graphs

Section 4: Harmonized Spatial Domains & Matched FLEX Validation
├── Select 1,000 sample-blocked HVGs; run computeBanksy(k_geom = 20) per slide
├── Run group-scaled BANKSY PCA (λ = 0.8) + Harmony batch alignment + Leiden
├── Validate shared domains via scrapper markers & local FLEX SingleR_level1
└── Serialize checkpoint to output/sfe_multisample_visiumhd_binned/

Section 5: Cross-Sample Filtering & Global DSP Discovery (dsp_test)
├── Retain genes with total counts ≥ 50 AND ≥ 20 nonzero bins in ALL 4 slides
├── Fit Domain × Condition NB GLM via dsp_test() (comparing QLF vs. LRT)
└── Map top 3 global DSP genes side-by-side with shared domains across all slides

Section 6: Stromal Niche DSP & FeaturePlot Contours (individual_dsp)
├── Programmatically binarize the Fibroblast-enriched stromal domain ("1" vs. "0")
├── Audit LRT vs. QLF discovery power in 2 vs. 2 replicates & inspect COL12A1
└── Render upright stromal contour overlays via DESpace::FeaturePlot(sf_dim = 400)
===================================================================================
```
