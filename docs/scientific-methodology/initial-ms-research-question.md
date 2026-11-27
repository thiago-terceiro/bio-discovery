# BIO-002: Scientific Scope and Initial Multiple Sclerosis Research Question

**Status:** Baseline (`BIO-002`, refined in `BIO-002.1`)  
**Ticket:** `BIO-002` — Scientific scope and initial MS research question  
**Dependencies:** `BIO-001` (Repository and project foundations)  
**Downstream Gate:** Guides `BIO-003` (`GSE138614` assessment) and `BIO-004` (`GSE279181` assessment)

---

## 1. Executive Summary

BioDiscovery's initial scientific phase investigates **human multiple sclerosis (MS) central nervous system (CNS) tissue transcriptomics** to identify gene-expression changes and biological pathways associated with MS white matter (WM) pathology, establishing a transparent hypothesis-generation foundation for downstream pathway analysis, target prioritisation, and perturbation-signature exploration.

To prevent over-constraining downstream work before dataset inspection, this specification separates a **dataset-agnostic Core Research Question** from **Conditional Analytical Modules**:
- **Core Research Question:** Investigates which gene-expression changes and biological pathways are associated with MS WM tissue pathology relative to appropriate reference tissue, respecting donor-level biological replication and documented limitations. It remains valid even if candidate cohorts lack granular histological lesion staging, paired normal-appearing white matter (NAWM), cell-resolved assays, or independent validation cohorts. The **exact primary comparison** will be finalised only after verified dataset suitability assessment in `BIO-003` and `BIO-004`.
- **Conditional Analytical Modules:** Lesion-stage contrasts, paired lesion–NAWM contrasts, non-neurological control WM contrasts, cell-type-specific expression analysis, cell-composition estimation/adjustment, independent cross-cohort replication, and cross-dataset synthesis are **optional modules** activated only where verified dataset modality, metadata, and statistical identifiability support them. None is a mandatory condition for project success.

Key methodological guardrails established in this document:
- **Distinct replication units & screening heuristics:** Donors, tissue samples/blocks, individual lesions, cells/nuclei, and technical replicates are distinct units and must never be conflated. The **human donor (`donor_id`)** is the unit of biological replication for inter-donor inference (Lazic, 2010; Zimmerman et al., 2021; Squair et al., 2021). Proposed donor-count minimums serve strictly as **preliminary feasibility screening heuristics**—not statistical power guarantees—and small-donor analyses may be framed as exploratory.
- **Modality-gated lineage claims:** Bulk RNA-seq differences alone cannot establish cell-intrinsic transcriptional regulation; cell-composition deconvolution is method-dependent and uncertain; and cell-type-specific inference requires suitable cell-resolved or spatial modalities analyzed with donor-aware statistical models.
- **Zero dataset assumptions:** Candidate datasets (`GSE138614`, `GSE279181`) have **not** been inspected or assumed suitable; `BIO-003` and `BIO-004` remain strictly dataset-assessment tickets rather than inferential analyses.
- **Hypothesis-generation boundary:** Observational post-mortem RNA measurements establish **associative hypotheses only**—never causal mechanisms, protein activity, clinical utility, or therapeutic efficacy.

---

## 2. Scientific Background

### 2.1 Multiple Sclerosis Pathology and Clinical-Pathological Heterogeneity
Multiple sclerosis is a chronic inflammatory, demyelinating, and neurodegenerative disorder of the human CNS affecting both white matter (WM) and gray matter (GM) (Kutzelnigg et al., 2005; Lassmann, 2018). Clinically, relapsing-remitting MS (RRMS) is driven primarily by blood–brain barrier (BBB) disruption and acute focal inflammatory demyelination underlying relapse-associated worsening (RAW), whereas secondary progressive MS (SPMS) and primary progressive MS (PPMS) are dominated by progression independent of relapse activity (PIRA), compartmentalized CNS inflammation behind a closed or repaired BBB, diffuse NAWM axonal injury, and extensive cortical demyelination (Kutzelnigg et al., 2005; Lassmann, 2018; Kuhlmann et al., 2023).

Rather than representing two mutually exclusive diseases, inflammatory and neurodegenerative processes overlap across the MS continuum from onset (Kuhlmann et al., 2023). Crucially, large autopsy series demonstrate that progressive MS is not immunologically quiescent: in a Netherlands Brain Bank cohort (*n* = 182 MS donors, mean disease duration ~28.6 years), 57% of sampled WM lesions remained active or mixed active/inactive, and 78% of donors harbored at least one mixed active/inactive lesion, with higher mixed active/inactive lesion proportions correlating with faster progression to severe disability and male sex (Luchetti et al., 2018; Frischer et al., 2015).

### 2.2 Inflammatory vs. Neurodegenerative Components, Demyelination, and Remyelination
MS tissue damage arises from intertwined adaptive/innate immune activity and cell-intrinsic CNS vulnerability:
- **Inflammation and demyelination:** Perivascular and parenchymal immune infiltration alongside resident microglial activation mediate myelin stripping, oligodendrocyte injury, and acute axonal transection in early active plaques (Kuhlmann et al., 2017; Lassmann, 2018).
- **Compartmentalized smoldering injury:** In progressive disease, meningeal lymphoid aggregates and chronic active plaque borders sustain microglia–lymphocyte–astrocyte circuits behind an intact BBB; soluble inflammatory mediators, reactive oxygen/nitrogen species, and mitochondrial dysfunction are hypothesized to cause energy failure ("virtual hypoxia") and slow neuroaxonal degeneration (Magliozzi et al., 2007; Lassmann, 2018; Absinta et al., 2021).
- **Remyelination heterogeneity:** Endogenous remyelination produces thin-sheathed "shadow plaques" and can be extensive (60–96% of global lesion area) in roughly 20% of autopsied MS patients, yet fails or arrests in the majority of chronic lesions due to oligodendrocyte precursor cell (OPC) differentiation blocks, hostile inflammatory niches, or axonal loss (Patrikios et al., 2006; Kuhlmann et al., 2017; Jäkel et al., 2019).

### 2.3 Immune and CNS Glial Roles
Single-cell, spatial, and immunohistochemical studies of human MS brain tissue implicate distinct cellular compartments:
- **Microglia and monocyte-derived macrophages:** Principal innate effectors driving myelin phagocytosis in active plaques and iron-laden inflammatory activity at chronic active lesion edges, including specialized *microglia inflamed in MS* (MIMS) states (Kuhlmann et al., 2017; Schirmer et al., 2019; Absinta et al., 2021).
- **Tissue-resident CD8+ T cells and B/plasma cells:** Compartmentalized infiltrates across disease stages are numerically dominated by tissue-resident memory CD8+ T lymphocytes and CD20+ B/plasma-lineage cells rather than CD4+ T cells (Machado-Santos et al., 2018), with ectopic meningeal B-cell follicles in SPMS associating with severe subpial cortical injury (Magliozzi et al., 2007).
- **Astrocytes:** Transition from homeostatic support to reactive scar-forming states in inactive cores and pro-inflammatory phenotypes at chronic active rims—including complement-coupled *astrocytes inflamed in MS* (AIMS), *MAFG*-driven inflammatory astrocytes that suppress NRF2 antioxidant signaling, and niche-specific scar states (Schirmer et al., 2019; Wheeler et al., 2020; Absinta et al., 2021; Lerma-Martín et al., 2024).
- **Oligodendrocyte lineage and cortical neurons:** Mature oligodendrocyte subclusters are depleted or stressed in lesions and altered even in NAWM (Jäkel et al., 2019), while upper-layer *CUX2*+ cortical excitatory projection neurons show selective stress and loss adjacent to meningeal inflammation (Schirmer et al., 2019).

### 2.4 Lesion Taxonomy and Normal-Appearing White Matter (NAWM)
Standardized histological criteria (Kuhlmann et al., 2017) classify MS WM pathology by macrophage/microglia density, spatial distribution, and myelin degradation products:
1. **Active lesions:** Hypercellular plaques containing lipid-laden macrophages/activated microglia throughout the lesion (subdivided into actively demyelinating vs. post-demyelinating).
2. **Mixed active/inactive lesions (chronic active / smoldering):** Hypocellular, demyelinated inactive core largely devoid of macrophages/microglia, bordered by a dense rim of activated microglia/macrophages; corresponds *in vivo* to paramagnetic rim lesions (PRLs) that expand longitudinally and associate with disability (Absinta et al., 2019).
3. **Inactive lesions:** Sharply demarcated demyelinated glial scars nearly devoid of macrophages/microglia in both center and border.
4. **Remyelinating lesions (shadow plaques):** Partially or completely remyelinated areas with disproportionately thin myelin sheaths relative to axon caliber.
5. **Normal-Appearing White Matter (NAWM) and Gray Matter (GM):** Macroscopically non-lesional MS WM exhibits diffuse microglial activation, Wallerian axonal degeneration, and altered oligodendrocyte transcriptional states, and therefore **cannot** be treated as equivalent to healthy control WM (Kutzelnigg et al., 2005; Jäkel et al., 2019). Cortical/GM lesions differ markedly from WM plaques in cellular composition and lower parenchymal macrophage density, requiring strict anatomical separation (Kutzelnigg et al., 2005; Schirmer et al., 2019).

### 2.5 Biological and Technical Limits of Post-Mortem CNS Molecular Measurements
Human post-mortem CNS transcriptomics faces inherent measurement constraints that govern study design:
- **Cell-composition confounding in bulk tissue:** Bulk RNA measurements mix shifts in cellular abundance (oligodendrocyte depletion, myeloid/astrocyte expansion, lymphoid infiltration) with per-cell transcriptional regulation, and bulk blocks often blend lesion core, rim, and periplaque NAWM (Avila Cobos et al., 2020; Lerma-Martín et al., 2024).
- **Nuclear RNA capture bias in snRNA-seq:** Single-nucleus RNA-seq enables profiling of archived frozen brain tissue but omits cytoplasmic/axonal transcripts and systematically under-detects human microglial activation genes (including *APOE*, *CST3*, *SPP1*, and *CD74*) relative to whole-cell microglia (Thrupp et al., 2020).
- **mRNA–protein–function decoupling:** Steady-state transcript abundance correlates only moderately with protein levels and pathway flux due to translational buffering, protein turnover, myelin protein longevity, and post-translational regulation (Buccitelli & Selbach, 2020).
- **Agonal state, PMI, and RNA degradation:** Pre-mortem agonal factors (hypoxia, coma, acidosis) and post-mortem interval (PMI) trigger active, tissue-specific transcriptional cascades and uneven RNA degradation that distort differential expression unless explicitly modeled (Tomita et al., 2004; Jaffe et al., 2017; Ferreira et al., 2018).
- **End-stage brain-bank bias:** Autopsy cohorts skew heavily toward older donors with decades of progressive disease, heterogeneous comorbidities, and variable lifetime exposure to disease-modifying therapies (DMTs), yielding cross-sectional snapshots rather than longitudinal lesion trajectories (Frischer et al., 2015; Luchetti et al., 2018).

---

## 3. Candidate Research Questions and Comparison

Five candidate research questions were evaluated on a **1 (poor / high risk) to 5 (strong / optimal)** scale across nine criteria (maximum score = 45), based solely on general properties of public post-mortem human MS CNS transcriptomic cohorts without inspecting `GSE138614` or `GSE279181`:

- **RQ1 (Broad Case–Control WM):** Which genes and pathways differ between pooled MS WM samples and non-neurological control WM?
- **RQ2 (Lesion-Stage Stratified Contrasts):** Which transcriptional signatures distinguish active and mixed active/inactive (chronic active) MS WM lesions from inactive lesions, paired intra-donor NAWM, and matched non-neurological control WM?
- **RQ3 (Cross-Cohort Conserved MS Signatures):** Which WM MS-associated pathways and gene programs show consistent directional replication across independent post-mortem MS cohorts?
- **RQ4 (Cell-Type-Resolved Immune–Glial Dysregulation):** Which cell-lineage-attributed (myeloid, astrocyte, oligodendrocyte/OPC, lymphocyte) transcriptional programs and ligand–receptor/pathway axes drive lesion activity after controlling for cell-type composition?
- **RQ5 (Remyelination Competence):** Which molecular programs distinguish remyelinating shadow plaques from inactive or chronic active lesions that fail to repair?

| Evaluation Criterion | RQ1: Broad MS vs. Control WM | RQ2: Lesion-Stage Stratified Contrasts | RQ3: Cross-Cohort Replicated Signatures | RQ4: Cell-Type-Resolved Immune–Glial Programs | RQ5: Remyelination vs. Repair Failure |
| :--- | :---: | :---: | :---: | :---: | :---: |
| **1. Scientific relevance** | 3 | **5** | 4 | **5** | **5** |
| **2. Specificity** | 2 | **5** | 3 | **5** | **5** |
| **3. Feasibility with public datasets** | **5** | 4 | **5** | 4 | 2 |
| **4. Comparison groups** | 3 | **5** | 4 | 4 | 4 |
| **5. Biological replication** | 4 | 3 | **5** | 3 | 1 |
| **6. Confounding manageability** | 2 | 4 | 4 | 4 | 3 |
| **7. Reproducibility** | 3 | 4 | **5** | 4 | 2 |
| **8. Interpretability** | 2 | **5** | 4 | **5** | 4 |
| **9. Target prioritisation value** | 2 | **5** | 4 | **5** | **5** |
| **Total Score ( / 45)** | **24** | **40** | **38** | **39** | **31** |

### Candidate Selection Rationale
- **Rejected as primary — RQ1 (24/45):** Pooling heterogeneous lesion stages with NAWM averages opposing inflammatory, gliotic, and repair biology, while purely inter-donor case–control comparisons remain maximally exposed to donor-level confounding (PMI, agonal state, age, DMTs).
- **Rejected as primary — RQ5 (31/45):** Although biologically compelling for pro-remyelination discovery, histologically verified shadow plaques are scarce in post-mortem collections and typically have too few independent donors, creating severe statistical power deficits and pseudoreplication risk (Button et al., 2013; Schurch et al., 2016).
- **Core Question Anchor + Conditional Module Architecture:** Rather than forcing all candidate dimensions into a single mandatory requirement, the **Core Research Question** anchors the project on MS white-matter pathology-associated expression and pathway programs relative to appropriate reference tissue (finalised after `BIO-003`/`BIO-004`), while **RQ2** (lesion-stage contrasts), **RQ4** (cell-type-resolved or composition-sensitivity modules), and **RQ3** (cross-cohort replication/synthesis) operate as **conditional analytical modules** activated only where verified dataset characteristics support them.

---

## 4. Selected Core Research Question and Conditional Analytical Modules

### 4.1 Core Research Question and Study Design Elements

The core question is intentionally formulated to remain scientifically meaningful even if candidate cohorts do not support all lesion stages, paired samples, cell-resolved assays, or independent external replication:

1. **Core Research Question:**  
   *In human post-mortem multiple sclerosis (MS) white matter, which gene-expression changes and biological pathways are associated with MS tissue pathology compared with appropriate reference tissue, after respecting donor-level biological replication and documented methodological limitations?*  
   **Primary Comparison Selection Rule:** The **exact primary comparison** (e.g., stage-stratified lesion contrast, paired lesion-vs-NAWM contrast, or MS-vs-control WM contrast) will be finalised only after verified dataset suitability assessment in `BIO-003` and `BIO-004`.
2. **Biological Hypothesis / Exploratory Framing:**  
   **Dual hypothesis-guided and exploratory framing.** *Targeted hypothesis (conditional on verified comparison groups):* MS WM lesional tissue exhibits altered expression of innate immune/inflammatory, astrocyte-reactivity, and oligodendrocyte/myelin-associated gene programs relative to appropriate reference WM tissue. Cell-type-specific or cell-intrinsic hypotheses apply **only** where verified single-cell, single-nucleus, or spatial modalities support cell-level attribution. *Exploratory component:* Exact gene-level rankings, pathway boundaries, and exploratory small-donor patterns are investigated without forcing pre-selected candidate hits.
3. **Population / Samples:**  
   Archived human post-mortem CNS donors with neuropathologically or clinically confirmed MS (RRMS, SPMS, or PPMS) and, where available, non-neurological control donors.
4. **Tissue / Biological Context:**  
   Human CNS **white matter** strictly separated by anatomical compartment (WM analyzed separately from GM/cortical tissue) and, where available, standardized histological lesion classification (Kuhlmann et al., 2017).
5. **Measurement Type:**  
   Genome-wide mRNA transcriptomic profiles from human CNS tissue (bulk RNA-seq, single-nucleus/single-cell RNA-seq, spatial transcriptomics, or microarray cohorts, determined during `BIO-003`/`BIO-004`).
6. **Comparison Groups & Paired-Design Boundaries (Exact Primary Contrast Finalised in `BIO-003` / `BIO-004`):**  
   Candidate comparison architectures—each **conditional** on verified metadata and cohort structure—include:
   - *Lesion-stage contrasts (conditional):* Active and/or mixed active/inactive MS WM lesions vs. inactive lesions.
   - *Paired intra-donor contrast (conditional):* MS WM lesions vs. paired intra-donor NAWM. **Strict paired-design interpretation:** Pairing controls shared donor-level factors that are constant across paired blocks from the same individual (germline genetics, age at death, biological sex, overall donor PMI, and systemic donor-level treatment history). However, pairing **does not automatically control**: (a) anatomical sub-region differences, (b) tissue dissection and sampling differences (e.g., lesion core/rim vs. periplaque WM inclusion), (c) local tissue quality (block-level RIN, local degradation, or storage history), (d) lesion-specific cellular composition, (e) technical processing differences across paired blocks (extraction, library batch, sequencing lane), or (f) selection effects (macroscopic plaque selection and donor inclusion into paired subsets). These non-constant factors still require explicit measurement, QC, sensitivity analysis, or covariate modelling. Furthermore, within-donor fixed-effects paired models **cannot estimate main effects of donor-level covariates that are constant within donor** (such as sex, age, MS subtype, or systemic DMT exposure).
   - *External reference contrasts (conditional):* MS lesions vs. non-neurological control WM, and MS NAWM vs. non-neurological control WM (where unconfounded control WM is available).
7. **Primary Outcome:**  
   Contrast-specific differential expression statistics (estimated $\log_2$ fold change with uncertainty, test statistic, nominal *p*-value, and Benjamini–Hochberg FDR-adjusted *q*-value) for the primary comparison finalised after `BIO-003`/`BIO-004`, estimated using donor-respecting statistical models. Outcomes from conditional modules (composition sensitivity, cell-type-specific DE, cross-cohort concordance) are reported only when those modules are activated.
8. **Secondary Outcomes:**  
   - Biological pathway and functional module enrichment scores with multiple-testing correction across tested gene sets.
   - Variance partitioning or covariate sensitivity profiles quantifying sensitivity to donor, anatomical, post-mortem, and technical factors.
   - Where conditional modules apply: cell-type-resolved or deconvolved cellular abundance shifts, cell-lineage-attributed pathway patterns, and cross-cohort replication metrics.
   - Documented negative, inconclusive, or non-replicating findings.
9. **Unit of Biological Replication:**  
   **Donors, tissue samples/blocks, individual lesions, cells/nuclei, and technical replicates are distinct hierarchical units and must never be conflated.** The **unique human donor (`donor_id`)** is the independent unit of biological replication for inter-donor and donor-level inference; multiple blocks, lesions, spatial spots, nuclei, or technical replicates from the same donor are correlated observations requiring donor-level aggregation or hierarchical modeling (Lazic, 2010; Zimmerman et al., 2021; Squair et al., 2021). Every analysis must report counts separately for each applicable unit ($N_{\text{donors}}$, $N_{\text{samples/blocks}}$, $N_{\text{lesions}}$, and $N_{\text{cells/nuclei}}$).
10. **Relevant Confounders:**  
    Donor age, biological sex, MS clinical subtype and disease duration, lifetime/terminal DMT exposure, post-mortem interval (PMI), agonal state/brain pH, block-level RNA integrity (RIN/DV200 or degradation surrogates), anatomical sub-region, dissection/sampling boundaries, cellular composition, and technical processing batch/sequencing depth.
11. **Inclusion Criteria:**  
    - Confirmed MS diagnosis or verified non-neurological control free of primary CNS inflammatory, neurodegenerative, infectious, or acute hypoxic-ischemic pathology.
    - Explicit link from every sample/nucleus/spot to a unique `donor_id`.
    - Unambiguous anatomical compartment annotation (WM vs. GM) and tissue-state classification supporting the finalised comparison.
    - Availability of raw or transparently documented minimally processed counts/intensities and core metadata (`donor_id`, `disease_status`, `tissue_state`, plus available covariates).
    - Sample passes pre-specified unsupervised QC thresholds.
12. **Exclusion Criteria:**  
    - Ambiguous clinical diagnosis, non-MS CNS pathology in controls, or unannotated tissue compartment (mixed/unspecified WM vs. GM).
    - Missing donor linkage (`donor_id` absent or unrecoverable), preventing pseudoreplication control.
    - Complete or near-complete collinearity between technical batch/platform and biological condition.
    - Aggressively pre-corrected or opaque matrices lacking raw counts or transformation provenance.
    - Duplicated donors across discovery and independent validation cohorts (must be de-duplicated before any replication module).
13. **Analysis Boundaries:**  
    - Strictly limited to human CNS WM transcriptomic associations within Phase 0–2 scope; no GM-vs-WM pooling, no animal-model extrapolation as primary evidence, no causal graph claims, and no therapeutic or clinical recommendations.
    - `BIO-003` and `BIO-004` are strictly dataset-assessment tickets (not inferential analyses); no software package selection or pipeline implementation is performed in `BIO-002`.

### 4.2 Conditional Analytical Modules (Optional — Contingent on `BIO-003` / `BIO-004`)

None of the modules below is mandatory for project success; each is activated only if `BIO-003`/`BIO-004` verify the required data characteristics:

| Conditional Module | Minimum Data Prerequisite Verified in `BIO-003` / `BIO-004` | Action if Prerequisite Is Not Met |
| :--- | :--- | :--- |
| **1. Lesion-stage comparisons** | Standardized histological staging (e.g., active, mixed active/inactive, inactive) with adequate donor representation per stage. | Omit stage-level contrasts or collapse to verified binary lesion-vs-reference contrasts (Fallback A/B). |
| **2. Paired lesion–NAWM analysis** | Explicit donor linkage for matched lesion and NAWM WM blocks within the same donors, plus block-level QC/batch audit. | Use unpaired inter-donor lesion-vs-control comparisons (if unconfounded controls exist) or halt/pivot. |
| **3. Non-neurological control WM comparison** | Anatomically matched non-neurological control WM donors without batch-by-diagnosis collinearity. | Restrict primary contrasts to intra-MS comparisons (if paired NAWM/stages exist) and note absence of healthy baseline. |
| **4. Cell-type-specific expression analysis** | Verified scRNA-seq, snRNA-seq, or cell-resolved spatial data with explicit `donor_id` linkage and donor-aware statistical models. | Do not claim cell-type-specific DE; confine inference to tissue-level expression. |
| **5. Cell-composition estimation or adjustment** | Suitable bulk expression + validated external CNS reference profiles passing deconvolution QC/identifiability checks (or cell-resolved counts). | Report bulk tissue-level expression only and flag compositional vs. cell-intrinsic ambiguity explicitly. |
| **6. Independent cross-cohort replication** | At least two compatible, donor-de-duplicated cohorts with aligned anatomical compartments and compatible biological contrasts. | Frame single-cohort findings as un-replicated exploratory hypotheses until an independent cohort is verified. |
| **7. Cross-dataset synthesis** | Compatible assay modalities/contrasts and explicit harmonisation strategy avoiding incompatible batch/normalization pooling. | Keep cohorts analyzed separately and synthesize qualitatively with explicit modality caveats. |

### 4.3 Modality-Specific Inference Boundaries (Cell-Lineage and Composition Claims)

Cell-lineage contextualisation is strictly conditional on verified data modality and methodological suitability:

| Data Modality | What Can Be Inferred | What Cannot Be Inferred & Required Guardrails |
| :--- | :--- | :--- |
| **Bulk RNA-seq** | Aggregate tissue-level gene-expression and pathway differences across compared tissue blocks. | **Cannot** by itself distinguish cell-intrinsic transcriptional regulation from shifts in cellular proportions (e.g., oligodendrocyte loss or macrophage influx). |
| **Bulk RNA-seq + Reference-Based Deconvolution** | Method-dependent, model-derived estimates of major cell-class proportions and sensitivity checks for compositional confounding. | **Cannot** prove cell-intrinsic regulation; estimates are sensitive to reference-profile mismatch in diseased/demyelinated CNS, marker collinearity/identifiability limits, rare-cell instability, and propagation of estimation uncertainty (Avila Cobos et al., 2020). |
| **Single-Cell RNA-seq (scRNA-seq)** | Whole-cell cytoplasmic + nuclear gene expression within annotated cell clusters when modeled with donor-aware methods (pseudobulk or donor random effects). | Individual cells are **not** independent biological replicates (Zimmerman et al., 2021; Squair et al., 2021). Rarely feasible on archived frozen post-mortem brain; dissociation can induce *ex vivo* stress artifacts. |
| **Single-Nucleus RNA-seq (snRNA-seq)** | Cell-type-attributed nuclear transcriptional differences in archived frozen CNS tissue under donor-aware statistical modeling. | Individual nuclei are **not** independent replicates. Omits cytoplasmic/axonal transcripts and systematically under-detects human microglial activation signatures (Thrupp et al., 2020), so absence of a microglial activation signal in snRNA-seq is not proof of biological absence. |
| **Spatial Transcriptomics** | Anatomically localized expression across histological niches (lesion core, active rim, periplaque NAWM) linked to tissue morphology. | Spot/capture-area assays frequently aggregate multiple cells (requiring uncertain deconvolution), while targeted probe panels limit transcriptome coverage; spatially proximate spots/regions within a donor are non-independent and require donor-aware modeling. |

---

## 5. Hypothesis vs. Exploratory Framing

To preserve scientific rigor, the conceptual components of this project are partitioned into five epistemic categories:

| Category | Explicit Content in `BIO-002` |
| :--- | :--- |
| **1. Established Knowledge** | MS involves both focal WM/GM demyelination and diffuse neuroaxonal injury; progressive MS retains substantial compartmentalized and chronic active lesion activity; NAWM is molecularly abnormal rather than healthy baseline; multiple samples/nuclei per donor are statistically non-independent; post-mortem RNA reflects cell-composition shifts, agonal/PMI cascades, and mRNA–protein decoupling. |
| **2. Published Hypotheses** | Compartmentalized meningeal and rim-localized lymphocyte–microglia–astrocyte circuits sustain PIRA behind an intact BBB via soluble mediators, complement signaling, oxidative stress, and "virtual hypoxia"; replacing rigid RRMS/SPMS/PPMS boundaries with overlapping mechanism-driven dimensions better reflects MS biology. |
| **3. Evidence from Specific Studies** | Histological staging separates active, mixed active/inactive, inactive, and shadow plaques (Kuhlmann et al., 2017); mixed active/inactive lesions correlate with faster progression and expand *in vivo* as PRLs (Luchetti et al., 2018; Absinta et al., 2019); snRNA-seq/spatial studies report MIMS/AIMS rim states (Absinta et al., 2021), *MAFG* astrocytes (Wheeler et al., 2020), *CUX2*+ neuronal vulnerability (Schirmer et al., 2019), oligodendrocyte subcluster shifts (Jäkel et al., 2019), lesion-type transcriptomic divergence (Elkjær et al., 2019), and niche interactions (Lerma-Martín et al., 2024), while nuclear RNA under-captures microglial activation genes (Thrupp et al., 2020). |
| **4. Proposed Question** | BioDiscovery asks which gene-expression changes and biological pathways are associated with MS WM pathology relative to appropriate reference tissue under donor-respecting statistical modeling, with lesion-stage contrasts, paired lesion–NAWM designs, cell-lineage resolution/deconvolution, and cross-cohort replication activated as conditional modules based on `BIO-003`/`BIO-004`. |
| **5. Unverified Assumptions** | (a) Whether candidate public cohorts possess sufficient donor counts, lesion-stage annotations, and unconfounded metadata for any given module (assessed in `BIO-003`/`BIO-004`); (b) whether sample sizes provide adequate statistical power for subtle effects; (c) whether reference-based bulk deconvolution is identifiable and accurate in demyelinated tissue; (d) whether sample-level anatomical/dissection/quality/batch variation remains balanced within paired designs; (e) whether RNA changes reflect protein or functional flux; and (f) whether any downstream target is pharmacologically tractable across the BBB. |

---

## 6. Study Design & Potential Dataset Requirements

### 6.1 Accession-Independent Dataset Suitability Requirements
Any public dataset evaluated in `BIO-003`, `BIO-004`, or `BIO-027` should be assessed against the following methodological criteria:

1. **Preliminary Donor Feasibility Screening Criteria (Not Statistical Power Requirements):**  
   - *Case–control (inter-donor) screening heuristic:* At least **~6 independent donors per primary comparison arm** as a preliminary feasibility screen (noting that $\ge 12$ donors/group was required in yeast benchmarking to recover most true positives at lower fold changes; Schurch et al., 2016; Button et al., 2013).  
   - *Paired intra-donor screening heuristic:* At least **~5–6 independent paired donors** contributing matched tissue states with explicit donor linkage.  
   - **Mandatory statistical caveats:**
     - These screening numbers are **not universal statistical power requirements**, and meeting them **does not establish sufficient statistical power**.
     - Statistical adequacy depends on true effect sizes, biological variability, count dispersion, study design, covariate structure, number of contrasts, and multiple-testing burden.
     - Datasets or subgroups with limited donor counts may still be analyzed if scientifically justified, provided they are explicitly framed as **exploratory** rather than confirmatory.
     - **Donors, tissue samples, lesions, cells/nuclei, and technical replicates** are distinct units and must never be conflated when evaluating sample size.
2. **Comparison Groups & Staging (Aligned with Conditional Modules):** Clear annotation distinguishing available MS tissue states (ideally staged per Kuhlmann et al., 2017 if lesion-stage contrasts are targeted), MS NAWM, and/or anatomically matched non-neurological controls. Lack of one arm deactivates only the corresponding conditional module rather than invalidating the core question automatically.
3. **Anatomical Consistency:** Explicit WM vs. GM labeling enabling single-compartment analysis or stratified modeling.
4. **Covariate & Technical Metadata:** Availability of `donor_id`, `disease_status`, `tissue_state`, `sex`, and `age`, plus technical batch/run identifiers and `PMI` and/or `RIN` (or raw data supporting degradation surrogate estimation).
5. **Statistical Identifiability:** No complete collinearity between technical batch/platform and biological group (e.g., all MS samples processed in one batch and all controls in another).
6. **Data Provenance & Processing State:** Raw or minimally processed gene-by-sample/cell counts (or raw array intensities) with transparent documentation, avoiding opaque pre-corrected matrices.
7. **Cohort Independence:** Verifiable brain-bank and publication provenance permitting donor de-duplication across discovery and validation cohorts.

### 6.2 Separation from Phase 0 Candidate Dataset Placeholders
Per BioDiscovery governance (`README.md`, `docs/limitations/scientific-limitations.md`), **`GSE138614`** (primary candidate) and **`GSE279181`** (secondary candidate) are listed solely as **unverified candidate identifiers** scheduled for formal inspection in **`BIO-003`** and **`BIO-004`**. This `BIO-002` document makes **zero assumptions** regarding their assay platforms, donor sample sizes, lesion-stage annotations, anatomical compartments, metadata completeness, or fitness for discovery vs. validation.

---

## 7. Outcomes

- **Core Primary Outcomes:**
  1. **Contrast-specific differential expression results** (effect size / $\log_2$ fold change, uncertainty interval or standard error, test statistic, raw *p*-value, and Benjamini–Hochberg FDR-adjusted *q*-value) for the primary comparison finalised after `BIO-003`/`BIO-004`, estimated under donor-respecting statistical models.
  2. **Explicit unit & exploratory accounting** reporting $N_{\text{donors}}$, $N_{\text{samples/blocks}}$, $N_{\text{lesions}}$, and $N_{\text{cells/nuclei}}$ separately and marking limited-donor analyses as exploratory.
- **Conditional Module Primary/Secondary Outcomes (Reported Only Where Activated):**
  1. **Composition-sensitivity or cell-type-specific DE results** (contrasting unadjusted vs. deconvolved bulk models where deconvolution passes QC, or donor-aware cell-type-specific DE where sc/snRNA-seq or spatial data are available).
  2. **Cross-cohort replication concordance** (directional sign agreement, ranked effect-size correlation, or synthesis consistency where an independent de-duplicated validation cohort is verified).
- **General Secondary Outcomes:**
  1. **Functional pathway and gene-module enrichment** with multiple-testing correction across tested gene sets and explicit attribution to tissue-level vs. modality-verified cell-lineage context.
  2. **Variance partitioning and covariate sensitivity profiles** quantifying sensitivity to biological, post-mortem, and technical covariates.
  3. **Documented null, discordant, exploratory, or non-replicating findings** explicitly preserved for downstream `BIO-016` and `BIO-030` reporting.

---

## 8. Confounders and Threats to Scientific Validity

| # | Validity Threat | Mechanism & Interpretation Impact in MS CNS Transcriptomics | Required Mitigation |
| :---: | :--- | :--- | :--- |
| 1 | **Confounding (Age, Sex, PMI, Agonal State, RNA Quality)** | Age, sex, terminal hypoxia/coma, PMI-induced ischemic transcription, and RNA degradation systematically shift CNS expression independently of MS pathology (Tomita et al., 2004; Jaffe et al., 2017; Ferreira et al., 2018). Intra-donor pairing controls constant donor factors only, not block-level RNA quality, anatomical, dissection, or batch differences—and cannot estimate constant donor-level main effects. | Audit covariates across all groups and within paired blocks; adjust for unconfounded covariates and RNA-degradation surrogates (qSVA concept); run sensitivity checks on matched subsets. |
| 2 | **Batch Effects & Over-Correction** | Dissection, library preparation, flow-cell, or platform batches introduce systematic bias (Leek et al., 2010). Aggressive pre-correction that "preserves group" under partial confounding inflates false positives (Nygaard et al., 2016). | Audit batch $\times$ condition cross-tabulation first; include batch as a model covariate rather than pre-mutating matrices; flag fully confounded batch-group pairs as non-identifiable. |
| 3 | **Tissue Heterogeneity** | Mixing WM and GM or blending lesion core, active rim, and periplaque NAWM averages distinct microenvironments and creates regional artifacts (Schirmer et al., 2019; Lerma-Martín et al., 2024). | Strict WM/GM compartment separation; explicit histological/anatomical stratification; interpret bulk blocks as regional mixtures. |
| 4 | **Cell Composition** | Bulk lesion DE signals frequently reflect oligodendrocyte loss and myeloid/lymphocyte influx rather than per-cell transcriptional regulation. Bulk expression alone cannot establish cell-intrinsic regulation, and reference-based deconvolution is method-dependent, reference-sensitive, and subject to identifiability limits and uncertainty (Avila Cobos et al., 2020). | Gate cell-intrinsic claims on verified scRNA-seq/snRNA-seq/spatial modalities analyzed with donor-aware models; where bulk deconvolution passes QC, treat it strictly as a sensitivity aid rather than proof of cell-intrinsic regulation. |
| 5 | **Disease Subtype (RRMS vs. SPMS/PPMS)** | Acute BBB-open RRMS lesions differ immunopathologically from compartmentalized SPMS/PPMS lesions (Lassmann, 2018; Kuhlmann et al., 2023). | Record and stratify/adjust for clinical subtype where available; avoid pooling acute RRMS and late progressive cases without subtype sensitivity checks. |
| 6 | **Disease Stage & Duration** | Early vs. decades-long disease exhibits shifting active-to-smoldering-to-inactive lesion ratios and cumulative axonal loss (Frischer et al., 2015; Luchetti et al., 2018). | Model or document disease duration and donor age; restrict generalizations to the sampled disease-stage spectrum. |
| 7 | **Treatment Exposure** | Lifetime and pre-terminal DMTs, corticosteroids, or immunosuppressants alter peripheral and CNS immune transcriptomes unevenly across MS donors and are absent in controls. | Document available treatment metadata; note that intra-donor pairing controls shared systemic donor-level exposure constant across paired blocks (not local tissue penetration or non-constant block factors) and cannot estimate donor-level treatment main effects in a purely within-donor fixed-effects model. |
| 8 | **Sample Selection Bias** | Brain bank cohorts over-represent terminal, older, long-duration progressive MS donors and macroscopically targeted plaques, differing systematically from controls in comorbidities and cause of death (Luchetti et al., 2018). | Explicitly report donor demographics, cause-of-death/agonal context, and sampling strategy; avoid extrapolating post-mortem findings to early living RRMS cohorts. |
| 9 | **Small Sample Sizes & Pseudoreplication** | Low donor *N* reduces power (depending on effect size, dispersion, covariates, and multiple-testing burden) and inflates effect sizes ("winner's curse"; Button et al., 2013), while conflating donors, blocks, lesions, cells/nuclei, or technical replicates inflates Type I error (Lazic, 2010; Zimmerman et al., 2021; Squair et al., 2021). | Apply preliminary donor screening heuristics without claiming adequate power; report $N_{\text{donors}}$, $N_{\text{samples}}$, $N_{\text{lesions}}$, and $N_{\text{cells/nuclei}}$ separately; frame limited-donor analyses as exploratory; use donor-aware models (pseudobulk or random effects). |
| 10 | **Multiple Testing** | Simultaneous testing of ~15,000–25,000 genes across multiple lesion contrasts and pathway databases produces high false-positive counts under nominal thresholds. | Pre-specify primary contrasts; apply Benjamini–Hochberg FDR control (Benjamini & Hochberg, 1995) within each contrast and pathway family; report full distributions and exact *q*-values. |
| 11 | **Dataset-Specific Effects** | Platform biases (microarray vs. bulk RNA-seq vs. snRNA-seq nuclear depletion; Thrupp et al., 2020), dissection conventions, and lab-specific protocols limit portability. | Require multi-cohort validation across independent laboratories/assays; distinguish cross-assay technical misses (e.g., snRNA-seq microglial dropout) from biological absence. |
| 12 | **Data Leakage** | Computing normalization factors, feature filters, surrogate variables, or supervised signatures on merged discovery + validation data optimistically biases validation metrics (Ambroise & McLachlan, 2002; Simon et al., 2003). | Enforce a strict discovery/validation firewall: lock all preprocessing parameters, feature lists, and signatures inside discovery before single-pass evaluation on validation data. |
| 13 | **Non-Independence of Validation Datasets** | Distinct GEO accessions or multi-center publications may share archived donors from the same brain bank (e.g., Netherlands Brain Bank or UK MS Tissue Bank), creating hidden circular validation. | Audit brain-bank provenance, publication overlap, and donor demographic fingerprints (`age`, `sex`, `PMI`, `donor_id`) before declaring any validation dataset independent. |
| 14 | **Association vs. Causation** | Cross-sectional post-mortem differential expression cannot distinguish upstream pathogenic drivers from downstream tissue damage, clearance, or compensatory repair. | Label all transcriptomic findings as observational associations; require multi-modal triangulation (human genetics, spatial/protein data, experimental perturbation) before causal claims. |

---

## 9. Fallback Research Questions and `BIO-003` / `BIO-004` Trigger Conditions

Because dataset suitability is unverified prior to `BIO-003` and `BIO-004`, fallback questions are pre-registered with explicit activation triggers:

| Fallback Option | Exact Trigger Condition (Evaluated in `BIO-003` / `BIO-004`) | Revised Scientific Scope | Methodological Trade-Off & Disclosure |
| :--- | :--- | :--- | :--- |
| **Fallback A: Paired Intra-Donor Lesion-vs-NAWM Contrast** | Cohorts have **$< 5$–$6$ donors** per stratified Kuhlmann lesion stage **OR** lack standardized lesion-stage labels, **WHILE** retaining paired donors with both MS WM lesions and intra-donor NAWM passing QC/batch checks. | Collapse focal demyelinated WM lesions into a paired **MS WM Lesion vs. Intra-Donor NAWM** contrast (preserving available stage labels as descriptive sensitivity metadata), activating cell-lineage modules only if modality permits. | Controls shared donor-level constants (genetics, age, sex, overall PMI, systemic DMT history) but **does not** automatically control anatomical, dissection, local block quality, lesion cell-composition, technical batch, or selection differences—and cannot estimate constant donor-level main effects. |
| **Fallback B: Broad MS-vs-Control / Cross-Cohort Pathway Synthesis** | Discovery cohort exhibits **(i)** batch-by-diagnosis collinearity in subset arms, **(ii)** limited donor *N* without paired NAWM, **OR** **(iii)** bulk-only profiles where cell-type deconvolution fails stability/reference-fit QC. | Pivot primary inference to **MS-vs-control WM differential expression (framed as exploratory if donor *N* is limited)** and/or **cross-cohort directional pathway concordance** across independent MS WM cohorts (when $\ge 2$ compatible cohorts are verified). | Preserves honest tissue-level inference without overclaiming cell-intrinsic mechanisms or statistical power, explicitly disclosing compositional ambiguity and exploratory status. |
| **Fallback C: Candidate Dataset Rejection & Alternative Cohort Search** | Assessed candidate cohorts fail minimum metadata completeness (`donor_id` missing), anatomical WM/GM separation, raw/minimally processed data availability, or exhibit unresolvable batch-by-group confounding. | Halt inferential MS analysis on unsuitable accessions; document exact failure reasons in `BIO-003`/`BIO-004` and identify/assess alternative public MS CNS cohorts before Phase 1 ingestion (`BIO-006`). | Prevents wasted engineering effort and false discoveries on unidentifiable or confounded data, upholding BioDiscovery's failure-handling convention. |

---

## 10. Conceptual Analysis Plan

The following ten software-agnostic stages govern downstream execution from dataset assessment through interpretation (specific tools and libraries remain deferred to `BIO-005`):

1. **Stage 1 — Dataset Assessment (`BIO-003` / `BIO-004`, Assessment-Only):** Inspect candidate cohort provenance, assay modality, raw data availability, anatomical compartments, histological annotations, separate unit counts ($N_{\text{donors}}$, $N_{\text{samples}}$, $N_{\text{lesions}}$, $N_{\text{cells/nuclei}}$), and donor overlap across cohorts; finalise the exact primary comparison, select confirmatory vs. exploratory framing, and determine which conditional analytical modules can be activated—without running inferential analyses.
2. **Stage 2 — Metadata Validation (`BIO-007`):** Standardize sample-to-donor mappings, clinical diagnosis, anatomical compartment (WM vs. GM), lesion taxonomy, sex, age, PMI, RNA quality metrics, and batch identifiers; audit cross-tabulations of biological groups against technical batches and covariates (including within paired blocks) to detect unresolvable collinearity.
3. **Stage 3 — Quality Control (`BIO-008`):** Apply unsupervised, cohort-internal sample/nucleus/feature QC (library depth, alignment/detection rate, mitochondrial/degradation flags, duplicate/outlier detection, and unexpressed-gene filtering) strictly without using group outcome labels for feature selection.
4. **Stage 4 — Assay-Appropriate Preprocessing (`BIO-009`):** Execute modality-appropriate normalization, transformation, and (for single-cell/single-nucleus/spatial data) donor-level pseudobulk aggregation or hierarchical structure preparation strictly within each cohort to prevent cross-cohort data leakage; where bulk deconvolution is activated as a conditional module, evaluate reference fit, identifiability, and uncertainty explicitly.
5. **Stage 5 — Differential Expression & Statistical Analysis (`BIO-010`):** Fit pre-specified contrast models respecting the donor as the independent unit of biological replication (donor-aware pseudobulk, hierarchical mixed-effects, or within-donor paired models—recognizing that purely within-donor fixed-effects models cannot estimate constant donor-level covariates) adjusting for validated non-constant covariates and batch without destructive over-correction (Nygaard et al., 2016).
6. **Stage 6 — Multiple-Testing Correction (`BIO-010` / `BIO-011`):** Control false discoveries using the Benjamini–Hochberg false discovery rate (FDR) procedure (Benjamini & Hochberg, 1995) within each pre-specified contrast and report full effect-size distributions, uncertainty estimates, and exact adjusted *q*-values rather than binary threshold lists alone.
7. **Stage 7 — Pathway Investigation (`BIO-012`–`BIO-016`):** Map validated gene identifiers cleanly and perform rank-based and over-representation pathway/ontology analyses, restricting cell-lineage attribution to modalities that support it and distinguishing tissue-level abundance shifts from cell-intrinsic hypotheses.
8. **Stage 8 — Conditional Independent Replication (`BIO-027`):** Where an independent, donor-de-duplicated external cohort is verified, evaluate locked discovery gene signatures and pathway rankings once on untouched validation data using directional concordance, effect-size correlation, and cross-assay consistency (accounting for modality-specific limits such as snRNA-seq microglial activation dropout; Thrupp et al., 2020).
9. **Stage 9 — Sensitivity Analysis (`BIO-029`):** Quantify robustness of findings across key methodological axes: (a) composition-sensitivity models (where applicable), (b) leave-one-donor-out influence checks, (c) inclusion/exclusion of anatomical, dissection, PMI/RIN/qSVA, and batch covariates, (d) subtype-restricted subsets, and (e) alternative statistical thresholds.
10. **Stage 10 — Interpretation & Reporting (`BIO-016`, `BIO-030`):** Synthesize findings alongside null, exploratory, contradictory, and non-replicating results in structured scientific reports that explicitly separate quantitative observations from biological interpretation and observational limitations.

---

## 11. Success Criteria

`BIO-002` and downstream scientific execution are evaluated by **methodological rigor, reproducibility, and epistemic honesty**, not by positive biological outcomes:

### Scientific and Reproducibility Criteria
- Every downstream analysis explicitly distinguishes donors, samples/blocks, lesions, cells/nuclei, and technical replicates, models the **donor** as the unit of biological replication, and reports counts for each unit separately.
- The exact primary comparison, confirmatory vs. exploratory framing, conditional modules, inclusion/exclusion rules, and confounders are finalised from `BIO-003`/`BIO-004` assessments before inspecting outcome statistics.
- Where independent replication is activated, discovery and validation cohorts remain strictly isolated against data leakage and verified free of hidden donor overlap.
- All outputs include full provenance (dataset version, retrieval date, parameter settings, software environment) and pass sensitivity checks showing whether findings are robust or fragile to covariates, pairing limitations, and composition effects.
- Interpretation strictly distinguishes observations from causal, functional, or clinical claims, and project success does **not** require activating every conditional analytical module.

### What Success Is **NOT**
Success is explicitly **NOT** defined by:
- Obtaining statistically significant differentially expressed genes or low *p*-values;
- Confirming the initial biological hypothesis;
- Producing high classification/prediction scores; or
- Nominating a therapeutic target or drug-repurposing candidate.

### Affirmation of Informative Negative or Inconclusive Results
A well-executed evaluation that demonstrates **no reproducible lesion-stage signal**, **high sensitivity to cell-composition or PMI confounding**, **failure of external cohort replication**, or **unsuitability of a candidate public dataset** is a **scientifically valid, high-value outcome** that prevents false discoveries from propagating into downstream target prioritisation and drug-repurposing phases.

---

## 12. Limitations

This research framing operates under five explicit foundational boundaries (extending [docs/limitations/scientific-limitations.md](../limitations/scientific-limitations.md)):

1. **Association vs. Causation:** Cross-sectional transcriptomic differences between lesions, NAWM, and control tissue represent observational correlations; they cannot establish whether a gene change initiates demyelination/progression or reflects secondary immune recruitment, Wallerian degeneration, or failed repair.
2. **Molecular Observations vs. Functional Mechanisms:** Steady-state mRNA levels (whether bulk or nuclear) do not linearly reflect protein abundance, splice/isoform specificity, post-translational modification, subcellular localization, or metabolic/electrophysiological pathway flux (Buccitelli & Selbach, 2020; Thrupp et al., 2020).
3. **Computational Prioritisation vs. Experimental Validation:** Pathway enrichment, network centrality, and multi-cohort concordance prioritize hypotheses *in silico* only; functional necessity and sufficiency require wet-lab perturbation in validated human or animal CNS model systems.
4. **Target Prioritisation vs. Clinical Usefulness:** A reproducible lesion-associated target may lack genetic causal support, safety margins, CNS selectivity, or druggability, and late-stage post-mortem signatures may not reflect modifiable pathways in earlier clinical disease.
5. **Drug-Repurposing Hypotheses vs. Therapeutic Efficacy:** Any future perturbation-signature reversal analysis measures transcriptomic opposition in specific *in vitro* reference cell lines under acute dosing; it provides no evidence of blood–brain barrier penetration, *in vivo* CNS target engagement, clinical efficacy, or safety in patients with MS.

---

## 13. References

All primary literature cited in this document was verified against PubMed (`pubmed.ncbi.nlm.nih.gov`) and/or publisher DOI records (`doi.org`). Note that Benjamini & Hochberg (1995) was published in a statistical journal not indexed in MEDLINE/PubMed and therefore carries a verified DOI without a PMID.

| # | Authors & Year | Title | Journal | PMID / DOI | Stable URL |
| :---: | :--- | :--- | :--- | :--- | :--- |
| 1 | Absinta M, Sati P, Masuzzo F, et al. (2019) | Association of Chronic Active Multiple Sclerosis Lesions With Disability In Vivo | *JAMA Neurology* | PMID: `31403674` · DOI: `10.1001/jamaneurol.2019.2399` | https://pubmed.ncbi.nlm.nih.gov/31403674/ |
| 2 | Absinta M, Maric D, Gharagozloo M, et al. (2021) | A lymphocyte–microglia–astrocyte axis in chronic active multiple sclerosis | *Nature* | PMID: `34497421` · DOI: `10.1038/s41586-021-03892-7` | https://pubmed.ncbi.nlm.nih.gov/34497421/ |
| 3 | Ambroise C, McLachlan GJ (2002) | Selection bias in gene extraction on the basis of microarray gene-expression data | *Proceedings of the National Academy of Sciences (PNAS)* | PMID: `11983868` · DOI: `10.1073/pnas.102102699` | https://pubmed.ncbi.nlm.nih.gov/11983868/ |
| 4 | Avila Cobos F, Alquicira-Hernandez J, Powell JE, Mestdagh P, De Preter K (2020) | Benchmarking of cell type deconvolution pipelines for transcriptomics data | *Nature Communications* | PMID: `33159064` · DOI: `10.1038/s41467-020-19015-1` | https://pubmed.ncbi.nlm.nih.gov/33159064/ |
| 5 | Benjamini Y, Hochberg Y (1995) | Controlling the False Discovery Rate: A Practical and Powerful Approach to Multiple Testing | *Journal of the Royal Statistical Society: Series B (Methodological)* | PMID: N/A (non-MEDLINE) · DOI: `10.1111/j.2517-6161.1995.tb02031.x` | https://doi.org/10.1111/j.2517-6161.1995.tb02031.x |
| 6 | Buccitelli C, Selbach M (2020) | mRNAs, proteins and the emerging principles of gene expression control | *Nature Reviews Genetics* | PMID: `32709985` · DOI: `10.1038/s41576-020-0258-4` | https://pubmed.ncbi.nlm.nih.gov/32709985/ |
| 7 | Button KS, Ioannidis JPA, Mokrysz C, et al. (2013) | Power failure: why small sample size undermines the reliability of neuroscience | *Nature Reviews Neuroscience* | PMID: `23571845` · DOI: `10.1038/nrn3475` | https://pubmed.ncbi.nlm.nih.gov/23571845/ |
| 8 | Elkjær ML, Frisch T, Reynolds R, et al. (2019) | Molecular signature of different lesion types in the brain white matter of patients with progressive multiple sclerosis | *Acta Neuropathologica Communications* | PMID: `31829262` · DOI: `10.1186/s40478-019-0855-7` | https://pubmed.ncbi.nlm.nih.gov/31829262/ |
| 9 | Ferreira PG, Muñoz-Aguirre M, Reverter F, et al. (2018) | The effects of death and post-mortem cold ischemia on human tissue transcriptomes | *Nature Communications* | PMID: `29440659` · DOI: `10.1038/s41467-017-02772-x` | https://pubmed.ncbi.nlm.nih.gov/29440659/ |
| 10 | Frischer JM, Weigand SD, Guo Y, et al. (2015) | Clinical and pathological insights into the dynamic nature of the white matter multiple sclerosis plaque | *Annals of Neurology* | PMID: `26239536` · DOI: `10.1002/ana.24497` | https://pubmed.ncbi.nlm.nih.gov/26239536/ |
| 11 | Jaffe AE, Tao R, Norris AL, et al. (2017) | qSVA framework for RNA quality correction in differential expression analysis | *Proceedings of the National Academy of Sciences (PNAS)* | PMID: `28634288` · DOI: `10.1073/pnas.1617384114` | https://pubmed.ncbi.nlm.nih.gov/28634288/ |
| 12 | Jäkel S, Agirre E, Mendanha Falcão A, et al. (2019) | Altered human oligodendrocyte heterogeneity in multiple sclerosis | *Nature* | PMID: `30747918` · DOI: `10.1038/s41586-019-0903-2` | https://pubmed.ncbi.nlm.nih.gov/30747918/ |
| 13 | Kuhlmann T, Ludwin S, Prat A, et al. (2017) | An updated histological classification system for multiple sclerosis lesions | *Acta Neuropathologica* | PMID: `27988845` · DOI: `10.1007/s00401-016-1653-y` | https://pubmed.ncbi.nlm.nih.gov/27988845/ |
| 14 | Kuhlmann T, Moccia M, Coetzee T, et al. (2023) | Multiple sclerosis progression: time for a new mechanism-driven framework | *The Lancet Neurology* | PMID: `36410373` · DOI: `10.1016/S1474-4422(22)00289-7` | https://pubmed.ncbi.nlm.nih.gov/36410373/ |
| 15 | Kutzelnigg A, Lucchinetti CF, Stadelmann C, et al. (2005) | Cortical demyelination and diffuse white matter injury in multiple sclerosis | *Brain* | PMID: `16230320` · DOI: `10.1093/brain/awh641` | https://pubmed.ncbi.nlm.nih.gov/16230320/ |
| 16 | Lassmann H (2018) | Multiple Sclerosis Pathology | *Cold Spring Harbor Perspectives in Medicine* | PMID: `29358320` · DOI: `10.1101/cshperspect.a028936` | https://pubmed.ncbi.nlm.nih.gov/29358320/ |
| 17 | Lazic SE (2010) | The problem of pseudoreplication in neuroscientific studies: is it affecting your analysis? | *BMC Neuroscience* | PMID: `20074371` · DOI: `10.1186/1471-2202-11-5` | https://pubmed.ncbi.nlm.nih.gov/20074371/ |
| 18 | Leek JT, Scharpf RB, Corrada Bravo H, et al. (2010) | Tackling the widespread and critical impact of batch effects in high-throughput data | *Nature Reviews Genetics* | PMID: `20838408` · DOI: `10.1038/nrg2825` | https://pubmed.ncbi.nlm.nih.gov/20838408/ |
| 19 | Lerma-Martín C, Badia-i-Mompel P, Ramirez Flores RO, et al. (2024) | Cell type mapping reveals tissue niches and interactions in subcortical multiple sclerosis lesions | *Nature Neuroscience* | PMID: `39501036` · DOI: `10.1038/s41593-024-01796-z` | https://pubmed.ncbi.nlm.nih.gov/39501036/ |
| 20 | Luchetti S, Fransen NL, van Eden CG, et al. (2018) | Progressive multiple sclerosis patients show substantial lesion activity that correlates with clinical disease severity and sex: a retrospective autopsy cohort analysis | *Acta Neuropathologica* | PMID: `29441412` · DOI: `10.1007/s00401-018-1818-y` | https://pubmed.ncbi.nlm.nih.gov/29441412/ |
| 21 | Machado-Santos J, Saji E, Tröscher AR, et al. (2018) | The compartmentalized inflammatory response in the multiple sclerosis brain is composed of tissue-resident CD8+ T lymphocytes and B cells | *Brain* | PMID: `29873694` · DOI: `10.1093/brain/awy151` | https://pubmed.ncbi.nlm.nih.gov/29873694/ |
| 22 | Magliozzi R, Howell O, Vora A, et al. (2007) | Meningeal B-cell follicles in secondary progressive multiple sclerosis associate with early onset of disease and severe cortical pathology | *Brain* | PMID: `17438020` · DOI: `10.1093/brain/awm038` | https://pubmed.ncbi.nlm.nih.gov/17438020/ |
| 23 | Nygaard V, Rødland EA, Hovig E (2016) | Methods that remove batch effects while retaining group differences may lead to exaggerated confidence in downstream analyses | *Biostatistics* | PMID: `26272994` · DOI: `10.1093/biostatistics/kxv027` | https://pubmed.ncbi.nlm.nih.gov/26272994/ |
| 24 | Patrikios P, Stadelmann C, Kutzelnigg A, et al. (2006) | Remyelination is extensive in a subset of multiple sclerosis patients | *Brain* | PMID: `16921173` · DOI: `10.1093/brain/awl217` | https://pubmed.ncbi.nlm.nih.gov/16921173/ |
| 25 | Schirmer L, Velmeshev D, Holmqvist S, et al. (2019) | Neuronal vulnerability and multilineage diversity in multiple sclerosis | *Nature* | PMID: `31316211` · DOI: `10.1038/s41586-019-1404-z` | https://pubmed.ncbi.nlm.nih.gov/31316211/ |
| 26 | Schurch NJ, Schofield P, Gierliński M, et al. (2016) | How many biological replicates are needed in an RNA-seq experiment and which differential expression tool should you use? | *RNA* | PMID: `27022035` · DOI: `10.1261/rna.053959.115` | https://pubmed.ncbi.nlm.nih.gov/27022035/ |
| 27 | Simon R, Radmacher MD, Dobbin K, McShane LM (2003) | Pitfalls in the use of DNA microarray data for diagnostic and prognostic classification | *Journal of the National Cancer Institute (JNCI)* | PMID: `12509396` · DOI: `10.1093/jnci/95.1.14` | https://pubmed.ncbi.nlm.nih.gov/12509396/ |
| 28 | Squair JW, Gautier M, Kathe C, et al. (2021) | Confronting false discoveries in single-cell differential expression | *Nature Communications* | PMID: `34584091` · DOI: `10.1038/s41467-021-25960-2` | https://pubmed.ncbi.nlm.nih.gov/34584091/ |
| 29 | Thrupp N, Sala Frigerio C, Wolfs L, et al. (2020) | Single-Nucleus RNA-Seq Is Not Suitable for Detection of Microglial Activation Genes in Humans | *Cell Reports* | PMID: `32997994` · DOI: `10.1016/j.celrep.2020.108189` | https://pubmed.ncbi.nlm.nih.gov/32997994/ |
| 30 | Tomita H, Vawter MP, Walsh DM, et al. (2004) | Effect of agonal and postmortem factors on gene expression profile: quality control in microarray analyses of postmortem human brain | *Biological Psychiatry* | PMID: `14960286` · DOI: `10.1016/j.biopsych.2003.10.013` | https://pubmed.ncbi.nlm.nih.gov/14960286/ |
| 31 | Wheeler MA, Clark IC, Tjon EC, et al. (2020) | MAFG-driven astrocytes promote CNS inflammation | *Nature* | PMID: `32051591` · DOI: `10.1038/s41586-020-1999-0` | https://pubmed.ncbi.nlm.nih.gov/32051591/ |
| 32 | Zimmerman KD, Espeland MA, Langefeld CD (2021) | A practical solution to pseudoreplication bias in single-cell studies | *Nature Communications* | PMID: `33531494` · DOI: `10.1038/s41467-021-21038-1` | https://pubmed.ncbi.nlm.nih.gov/33531494/ |
