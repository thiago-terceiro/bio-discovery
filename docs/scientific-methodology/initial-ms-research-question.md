# BIO-002: Scientific Scope and Initial Multiple Sclerosis Research Question

**Status:** Baseline (`BIO-002`)  
**Ticket:** `BIO-002` — Scientific scope and initial MS research question  
**Dependencies:** `BIO-001` (Repository and project foundations)  
**Downstream Gate:** Guides `BIO-003` (`GSE138614` assessment) and `BIO-004` (`GSE279181` assessment)

---

## 1. Executive Summary

BioDiscovery's initial scientific phase investigates **human multiple sclerosis (MS) central nervous system (CNS) tissue transcriptomics** to identify reproducible, cell-lineage-contextualized molecular programs underlying focal white matter (WM) lesion activity and progression, providing a rigorous hypothesis-generation foundation for downstream pathway analysis, target prioritisation, and perturbation-signature exploration.

After evaluating five candidate research questions across nine methodological criteria, this specification selects a **primary composite research question** anchored on **stage-stratified MS WM lesion contrasts (active and mixed active/inactive [chronic active] lesions versus inactive lesions, paired normal-appearing white matter [NAWM], and anatomically matched non-neurological control WM)** paired with **cell-type-resolved / composition-controlled immune–glial–oligodendroglial transcriptional profiling** and **cross-cohort directional replication**.

Key methodological guardrails established in this document:
- **Unit of biological replication:** The **human donor (subject)** is the sole independent unit of biological replication for all case-control and donor-level inferences; multiple tissue blocks, lesions, spatial regions, or single nuclei/cells from the same donor are correlated repeated measures that must be modeled via donor-level aggregation or hierarchical mixed-effects structures (Lazic, 2010; Zimmerman et al., 2021; Squair et al., 2021).
- **Zero dataset assumptions:** Candidate datasets listed in Phase 0 planning (`GSE138614`, `GSE279181`) have **not** been inspected or assumed feasible; explicit accession-independent dataset requirements and quantitative `BIO-003`/`BIO-004` fallback triggers govern scope adjustments if public cohorts lack lesion-stage stratification, donor replication, or unconfounded metadata.
- **Hypothesis-generation boundary:** Differential expression, pathway enrichment, target rankings, and perturbation-reversal hypotheses derived from observational post-mortem RNA measurements establish **associative hypotheses only**—never causal mechanisms, protein activity, clinical utility, or therapeutic efficacy.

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
- **Selected composite primary question — RQ2 + RQ4 anchored, RQ3 replication-backed:** Combining **RQ2** (stage-stratified lesion contrasts against paired intra-donor NAWM, inactive lesions, and control WM) with **RQ4** (cell-type resolution or composition-adjusted modeling) directly addresses both MS lesion heterogeneity and bulk cellular-composition confounding, while **RQ3** provides the cross-cohort directional replication discipline required to filter out single-cohort artifacts.

---

## 4. Selected Primary Research Question

All thirteen scope elements for BioDiscovery's initial MS investigation are defined below:

1. **Primary Research Question:**  
   *In human post-mortem MS white matter, which reproducible, cell-lineage-contextualized gene-expression and pathway programs distinguish active and mixed active/inactive (chronic active) lesions from inactive lesions, paired intra-donor NAWM, and anatomically matched non-neurological control WM—after accounting for donor-level replication, technical/post-mortem covariates, and cellular composition shifts?*
2. **Biological Hypothesis / Exploratory Framing:**  
   **Dual hypothesis-guided and exploratory framing.** *Targeted hypothesis:* Active and chronic active MS WM lesions exhibit sustained upregulation of innate myeloid/complement activation, antigen presentation, and reactive astrocyte stress modules alongside repression of mature oligodendrocyte myelin/metabolic programs relative to paired NAWM, inactive scars, and control WM, even after adjusting for estimated/resolved cell proportions. *Exploratory component:* The exact gene-level ranking, pathway boundaries, and directionality of cell-intrinsic vs. abundance-driven shifts across lesion stages are explored systematically without forcing pre-selected candidate hits.
3. **Population / Samples:**  
   Archived human post-mortem CNS donors with neuropathologically or clinically confirmed MS (RRMS, SPMS, or PPMS) and non-neurological control donors.
4. **Tissue / Biological Context:**  
   Human CNS **white matter** strictly stratified by anatomical compartment (WM analyzed separately from GM/cortical tissue) and standardized histological lesion classification where annotated (active, mixed active/inactive, inactive, NAWM, control WM; Kuhlmann et al., 2017).
5. **Measurement Type:**  
   Genome-wide mRNA transcriptomic profiles from human CNS tissue (bulk RNA-seq, single-nucleus/single-cell RNA-seq, or microarray cohorts, contingent on `BIO-003`/`BIO-004` suitability assessment).
6. **Comparison Groups (Triangulated Architecture):**  
   - *Primary focal contrast:* Active / mixed active/inactive MS WM lesions vs. paired intra-donor NAWM (isolates focal lesion biology while controlling donor genetics, age, sex, systemic DMTs, and donor PMI).
   - *Lesion-state contrast:* Active / mixed active/inactive lesions vs. inactive lesions (separates ongoing smoldering/acute inflammation from quiescent gliotic scar).
   - *Disease-background contrasts:* MS lesions vs. non-neurological control WM, and MS NAWM vs. non-neurological control WM (distinguishes focal lesion changes from diffuse field-effect pathology).
7. **Primary Outcome:**  
   Reproducible gene-level differential expression statistics (estimated log fold change with uncertainty, nominal *p*-value, and Benjamini–Hochberg FDR-adjusted *q*-value) and directional concordance across discovery and independent validation cohorts for the primary lesion contrasts under both composition-unadjusted and composition-controlled models.
8. **Secondary Outcomes:**  
   - Cell-lineage-attributed pathway and functional module enrichment scores (e.g., myeloid activation, complement, cytokine signaling, astrocyte reactivity, oligodendrocyte maturation/stress).
   - Estimated cell-type proportion shifts (in bulk cohorts) or cell-state abundance changes (in snRNA-seq cohorts).
   - Variance partitioning estimates quantifying relative variance attributable to donor, lesion stage, anatomical region, RNA quality/PMI, and technical batch.
   - Cross-cohort replication metrics (effect-size correlation, directional agreement, and leave-one-donor-out stability).
9. **Unit of Biological Replication:**  
   The **unique human donor (`donor_id`)**. Multiple tissue blocks, plaques, core/rim subregions, or individual nuclei/cells from one donor are correlated intra-donor repeated measures and must never be treated as independent biological replicates in statistical inference (Lazic, 2010; Zimmerman et al., 2021; Squair et al., 2021).
10. **Relevant Confounders:**  
    Donor age, biological sex, MS clinical subtype and disease duration, lifetime/terminal DMT exposure, post-mortem interval (PMI), agonal state/brain pH, RNA integrity (RIN/DV200 or degradation surrogates), anatomical sub-region, cellular composition, and technical processing batch/sequencing depth.
11. **Inclusion Criteria:**  
    - Confirmed MS diagnosis or verified non-neurological control free of primary CNS inflammatory, neurodegenerative, infectious, or acute hypoxic-ischemic pathology.
    - Explicit link from every sample/nucleus/spot to a unique `donor_id`.
    - Unambiguous anatomical compartment annotation (WM vs. GM) and lesion/tissue-state classification.
    - Availability of raw or minimally processed counts/intensities and core metadata (`donor_id`, `disease_status`, `tissue_state`, and ideally `sex`, `age`, `batch`, `PMI`/`RIN`).
    - Sample passes pre-specified unsupervised QC thresholds (library size, alignment/detection rate, degradation/mitochondrial metrics, and non-outlier structure).
12. **Exclusion Criteria:**  
    - Ambiguous clinical diagnosis, non-MS CNS pathology in controls, or unannotated tissue compartment (mixed/unspecified WM vs. GM).
    - Missing donor linkage (`donor_id` absent or unrecoverable), preventing pseudoreplication control.
    - Complete or near-complete collinearity between technical batch/platform and biological condition.
    - Pre-normalized or aggressively pre-batch-corrected matrices lacking raw counts or provenance of prior transformations.
    - Donor duplication across discovery and validation datasets (must be excluded from the validation cohort or merged cleanly).
13. **Analysis Boundaries:**  
    - Strictly limited to human CNS WM transcriptomic associations within Phase 0–2 scope; no GM-vs-WM pooling, no animal-model extrapolation as primary evidence, no causal graph claims, and no therapeutic or clinical recommendations.
    - No software package selection, pipeline code, or dataset-specific parameter tuning is performed in `BIO-002`.

---

## 5. Hypothesis vs. Exploratory Framing

To preserve scientific rigor, the conceptual components of this project are partitioned into five epistemic categories:

| Category | Explicit Content in `BIO-002` |
| :--- | :--- |
| **1. Established Knowledge** | MS involves both focal WM/GM demyelination and diffuse neuroaxonal injury; progressive MS retains substantial compartmentalized and chronic active lesion activity; NAWM is molecularly abnormal rather than healthy baseline; multiple samples/nuclei per donor are statistically non-independent; post-mortem RNA reflects cell-composition shifts, agonal/PMI cascades, and mRNA–protein decoupling. |
| **2. Published Hypotheses** | Compartmentalized meningeal and rim-localized lymphocyte–microglia–astrocyte circuits sustain PIRA behind an intact BBB via soluble mediators, complement signaling, oxidative stress, and "virtual hypoxia"; replacing rigid RRMS/SPMS/PPMS boundaries with overlapping mechanism-driven dimensions better reflects MS biology. |
| **3. Evidence from Specific Studies** | Histological staging separates active, mixed active/inactive, inactive, and shadow plaques (Kuhlmann et al., 2017); mixed active/inactive lesions correlate with faster progression and expand *in vivo* as PRLs (Luchetti et al., 2018; Absinta et al., 2019); snRNA-seq/spatial studies report MIMS/AIMS rim states (Absinta et al., 2021), *MAFG* astrocytes (Wheeler et al., 2020), *CUX2*+ neuronal vulnerability (Schirmer et al., 2019), oligodendrocyte subcluster shifts (Jäkel et al., 2019), lesion-type transcriptomic divergence (Elkjær et al., 2019), and niche interactions (Lerma-Martín et al., 2024), while nuclear RNA under-captures microglial activation genes (Thrupp et al., 2020). |
| **4. Proposed Question** | BioDiscovery asks which cell-lineage-contextualized gene and pathway signatures reproducibly differentiate active/chronic active WM lesions from inactive lesions, paired NAWM, and control WM across human cohorts when donor-level replication, technical/post-mortem covariates, and cell-type composition are rigorously modeled. |
| **5. Unverified Assumptions** | (a) Whether candidate public cohorts possess sufficient donor counts, Kuhlmann-compatible staging, and unconfounded metadata (to be tested in `BIO-003`/`BIO-004`); (b) whether reference-based bulk deconvolution accurately recovers rare immune/glial states in demyelinated tissue; (c) whether replicated mRNA signatures reflect corresponding protein or functional pathway perturbations; and (d) whether any downstream nominated target is pharmacologically tractable across the BBB. |

---

## 6. Study Design & Potential Dataset Requirements

### 6.1 Accession-Independent Dataset Suitability Requirements
Any public dataset evaluated in `BIO-003`, `BIO-004`, or `BIO-027` must meet the following minimum methodological standards before inclusion:

1. **Donor-Level Replication Floor:**  
   - *Case–control (inter-donor) comparisons:* At least **6 independent donors per primary comparison arm** as a minimum baseline (acknowledging that $\ge 12$ donors per group is preferable for subtle fold changes; Schurch et al., 2016; Button et al., 2013).  
   - *Paired intra-donor comparisons (lesion vs. NAWM):* At least **5–6 independent paired donors** contributing both matched compartments, with explicit donor linkage for every sample/nucleus.
2. **Valid Comparison Groups & Staging:** Clear distinction among MS lesion states (ideally staged per Kuhlmann et al., 2017), MS NAWM, and/or anatomically matched non-neurological controls.
3. **Anatomical Consistency:** Explicit WM vs. GM labeling enabling single-compartment analysis or stratified modeling.
4. **Covariate & Technical Metadata:** Availability of `donor_id`, `disease_status`, `tissue_state`, `sex`, and `age`, plus technical batch/run identifiers and `PMI` and/or `RIN` (or raw data supporting degradation surrogate estimation).
5. **Statistical Identifiability:** No complete collinearity between technical batch/platform and biological group (e.g., all MS samples processed in one batch and all controls in another).
6. **Data Provenance & Processing State:** Raw or minimally processed gene-by-sample/cell counts (or raw array intensities) with transparent documentation, avoiding opaque pre-corrected matrices.
7. **Cohort Independence:** Verifiable brain-bank and publication provenance permitting donor de-duplication across discovery and validation cohorts.

### 6.2 Separation from Phase 0 Candidate Dataset Placeholders
Per BioDiscovery governance (`README.md`, `docs/limitations/scientific-limitations.md`), **`GSE138614`** (primary candidate) and **`GSE279181`** (secondary candidate) are listed solely as **unverified candidate identifiers** scheduled for formal inspection in **`BIO-003`** and **`BIO-004`**. This `BIO-002` document makes **zero assumptions** regarding their assay platforms, donor sample sizes, lesion-stage annotations, anatomical compartments, metadata completeness, or fitness for discovery vs. validation.

---

## 7. Outcomes

- **Primary Outcomes:**
  1. **Contrast-specific differential expression results** (effect size / $\log_2$ fold change, uncertainty interval or standard error, test statistic, raw *p*-value, and Benjamini–Hochberg FDR-adjusted *q*-value) for each pre-specified primary contrast under donor-respecting statistical models.
  2. **Composition-sensitivity comparison** contrasting unadjusted lesion-vs-baseline effects against cell-composition-adjusted (or cell-type-stratified) effects to classify hits as composition-driven, cell-intrinsic, or dual.
  3. **Cross-cohort replication concordance** measured on held-out independent validation cohorts via directional sign agreement, ranked effect-size correlation, and meta-analytic consistency rather than arbitrary single-threshold overlap alone.
- **Secondary Outcomes:**
  1. **Functional pathway and gene-module enrichment** mapped to biological processes and cell lineages with multiple-testing correction across tested gene sets.
  2. **Deconvolved or single-nucleus cellular proportion shifts** across lesion stages and NAWM/control baselines.
  3. **Variance partitioning profiles** quantifying explanatory variance from biological factors versus technical/post-mortem covariates.
  4. **Documented null, discordant, or non-replicating findings** explicitly preserved for downstream `BIO-016` and `BIO-030` reporting.

---

## 8. Confounders and Threats to Scientific Validity

| # | Validity Threat | Mechanism & Interpretation Impact in MS CNS Transcriptomics | Required Mitigation |
| :---: | :--- | :--- | :--- |
| 1 | **Confounding (Age, Sex, PMI, Agonal State, RNA Quality)** | Age, sex, terminal hypoxia/coma, PMI-induced ischemic transcription, and RNA degradation systematically shift CNS expression independently of MS pathology (Tomita et al., 2004; Jaffe et al., 2017; Ferreira et al., 2018). | Paired intra-donor contrasts where valid; explicit covariate adjustment; RNA-degradation latent surrogates (qSVA concept); sensitivity checks on matched subsets. |
| 2 | **Batch Effects & Over-Correction** | Dissection, library preparation, flow-cell, or platform batches introduce systematic bias (Leek et al., 2010). Aggressive pre-correction that "preserves group" under partial confounding inflates false positives (Nygaard et al., 2016). | Audit batch $\times$ condition cross-tabulation first; include batch as a model covariate rather than pre-mutating matrices; flag fully confounded batch-group pairs as non-identifiable. |
| 3 | **Tissue Heterogeneity** | Mixing WM and GM or blending lesion core, active rim, and periplaque NAWM averages distinct microenvironments and creates regional artifacts (Schirmer et al., 2019; Lerma-Martín et al., 2024). | Strict WM/GM compartment separation; explicit histological/anatomical stratification; interpret bulk blocks as regional mixtures. |
| 4 | **Cell Composition** | Bulk lesion DE signals frequently reflect oligodendrocyte loss and myeloid/lymphocyte influx rather than per-cell transcriptional regulation (Avila Cobos et al., 2020). | Use cell-type-resolved data where available; apply reference-based deconvolution in bulk data and run parallel composition-adjusted vs. unadjusted sensitivity models. |
| 5 | **Disease Subtype (RRMS vs. SPMS/PPMS)** | Acute BBB-open RRMS lesions differ immunopathologically from compartmentalized SPMS/PPMS lesions (Lassmann, 2018; Kuhlmann et al., 2023). | Record and stratify/adjust for clinical subtype where available; avoid pooling acute RRMS and late progressive cases without subtype sensitivity checks. |
| 6 | **Disease Stage & Duration** | Early vs. decades-long disease exhibits shifting active-to-smoldering-to-inactive lesion ratios and cumulative axonal loss (Frischer et al., 2015; Luchetti et al., 2018). | Model or document disease duration and donor age; restrict generalizations to the sampled disease-stage spectrum. |
| 7 | **Treatment Exposure** | Lifetime and pre-terminal DMTs, corticosteroids, or immunosuppressants alter peripheral and CNS immune transcriptomes unevenly across MS donors and are absent in controls. | Document available treatment metadata; leverage intra-donor lesion-vs-NAWM pairing to cancel systemic donor-level drug exposure; treat unrecorded DMT history as a residual confounder. |
| 8 | **Sample Selection Bias** | Brain bank cohorts over-represent terminal, older, long-duration progressive MS donors and macroscopically targeted plaques, differing systematically from controls in comorbidities and cause of death (Luchetti et al., 2018). | Explicitly report donor demographics, cause-of-death/agonal context, and sampling strategy; avoid extrapolating post-mortem findings to early living RRMS cohorts. |
| 9 | **Small Sample Sizes & Pseudoreplication** | Low donor *N* reduces power and inflates effect-size estimates ("winner's curse"; Button et al., 2013), while treating multiple blocks or nuclei per donor as independent severely inflates Type I error (Lazic, 2010; Zimmerman et al., 2021; Squair et al., 2021). | Enforce donor-level biological replication floors ($\ge 5$–$6$ donors/arm); use pseudobulk or donor random-effects models; prioritize cross-cohort effect concordance over single-study *p*-values. |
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
| **Fallback A: Paired Intra-Donor Lesion-vs-NAWM Consensus Program** | Discovery or validation cohorts have **$< 5$ independent donors** per stratified Kuhlmann lesion stage (e.g., chronic active vs. inactive), **OR** lack standardized histological lesion-stage labels, **WHILE** retaining $\ge 5$ paired donors with both MS WM lesions and intra-donor NAWM. | Collapse focal demyelinated WM lesions into a unified paired **MS WM Lesion vs. Intra-Donor NAWM** contrast (retaining partial stage labels as descriptive sensitivity covariates where available), paired with lineage deconvolution/stratification. | Preserves donor-matched control of age, sex, PMI, and systemic DMTs and maintains statistical power, at the cost of blending active, chronic active, and inactive lesion biology into an average focal lesion signature. |
| **Fallback B: Cross-Cohort Conserved MS White-Matter Pathway & Signature Analysis** | Discovery cohort exhibits **(i)** severe/unresolvable batch-by-diagnosis collinearity, **(ii)** $< 6$ donors per case–control arm without paired NAWM, **OR** **(iii)** bulk-only profiles where cell-type deconvolution fails stability/reference-fit QC. | Pivot primary inference from single-cohort gene-level cell-intrinsic DE to **cross-cohort directional concordance and rank-based pathway/module meta-analysis** across multiple independent MS WM datasets. | Mitigates single-cohort power limits and technical batch artifacts, while explicitly reporting that compositional vs. cell-intrinsic mechanisms remain unresolved without cell-resolved data. |
| **Fallback C: Metadata-Limited Exploratory Feasibility & Hypothesis Scoping** | Neither `GSE138614` nor `GSE279181` meets minimum donor replication ($\ge 5$–$6$ donors/arm), anatomical WM/GM separation, or unconfounded metadata standards. | Halt primary inferential MS DE testing on those accessions; document suitability failure in `BIO-003`/`BIO-004` and identify/assess alternative public MS CNS cohorts before locking Phase 1 ingestion (`BIO-006`). | Prevents wasted engineering effort and false discoveries on underpowered or confounded data, upholding BioDiscovery's failure-handling convention. |

---

## 10. Conceptual Analysis Plan

The following ten software-agnostic stages govern downstream execution from dataset assessment through interpretation (specific tools and libraries remain deferred to `BIO-005`):

1. **Stage 1 — Dataset Assessment (`BIO-003` / `BIO-004`):** Inspect candidate cohort provenance, assay modality, raw data availability, anatomical compartments, histological annotations, donor counts ($N_{\text{donors}}$ vs. $N_{\text{samples}}$), and donor overlap across cohorts; lock primary vs. fallback question and assign discovery vs. independent validation roles prior to inferential modeling.
2. **Stage 2 — Metadata Validation (`BIO-007`):** Standardize sample-to-donor mappings, clinical diagnosis, anatomical compartment (WM vs. GM), lesion taxonomy, sex, age, PMI, RNA quality metrics, and batch identifiers; audit cross-tabulations of biological groups against technical batches and covariates to detect unresolvable collinearity.
3. **Stage 3 — Quality Control (`BIO-008`):** Apply unsupervised, cohort-internal sample/nucleus/feature QC (library depth, alignment/detection rate, mitochondrial/degradation flags, duplicate/outlier detection, and unexpressed-gene filtering) strictly without using group outcome labels for feature selection.
4. **Stage 4 — Assay-Appropriate Preprocessing (`BIO-009`):** Execute modality-appropriate normalization, transformation, and (for single-nucleus/single-cell data) donor-level pseudobulk aggregation or hierarchical structure preparation strictly within each cohort to prevent cross-cohort data leakage; estimate cell-type proportions via external reference deconvolution for bulk datasets and latent degradation surrogates where unconfounded.
5. **Stage 5 — Differential Expression & Statistical Analysis (`BIO-010`):** Fit pre-specified contrast models respecting the donor as the independent unit of biological replication (paired/blocked within-donor models, donor random-effects hierarchical models, or pseudobulk count/linear models) adjusting for validated donor, post-mortem, and batch covariates without destructive over-correction (Nygaard et al., 2016).
6. **Stage 6 — Multiple-Testing Correction (`BIO-010` / `BIO-011`):** Control false discoveries using the Benjamini–Hochberg false discovery rate (FDR) procedure (Benjamini & Hochberg, 1995) within each pre-specified contrast and report full effect-size distributions, uncertainty estimates, and exact adjusted *q*-values rather than binary threshold lists alone.
7. **Stage 7 — Pathway Investigation (`BIO-012`–`BIO-016`):** Map validated gene identifiers cleanly and perform rank-based and over-representation pathway/ontology analyses, attributing enriched biological modules to cell lineages/states while distinguishing cell-abundance effects from cell-intrinsic regulation.
8. **Stage 8 — Replication (`BIO-027`):** Evaluate locked discovery gene signatures and pathway rankings once on untouched, donor-de-duplicated independent external cohorts using directional concordance, effect-size correlation, and cross-assay consistency (accounting for modality-specific limits such as snRNA-seq microglial activation dropout; Thrupp et al., 2020).
9. **Stage 9 — Sensitivity Analysis (`BIO-029`):** Quantify robustness of findings across key methodological axes: (a) composition-adjusted vs. unadjusted models, (b) leave-one-donor-out influence checks, (c) inclusion/exclusion of PMI/RIN/qSVA covariates, (d) subtype-restricted subsets, and (e) alternative statistical thresholds.
10. **Stage 10 — Interpretation & Reporting (`BIO-016`, `BIO-030`):** Synthesize replicated findings alongside null, contradictory, and non-replicating results in structured scientific reports that explicitly separate quantitative observations from biological interpretation and observational limitations.

---

## 11. Success Criteria

`BIO-002` and downstream scientific execution are evaluated by **methodological rigor, reproducibility, and epistemic honesty**, not by positive biological outcomes:

### Scientific and Reproducibility Criteria
- Every downstream analysis explicitly models the **donor** as the unit of biological replication and documents both $N_{\text{donors}}$ and $N_{\text{samples}}$.
- Primary contrasts, inclusion/exclusion rules, confounders, and fallback triggers are pre-specified before inspecting outcome statistics.
- Discovery and validation cohorts remain strictly isolated against data leakage and verified free of hidden donor overlap.
- All outputs include full provenance (dataset version, retrieval date, parameter settings, software environment) and pass sensitivity checks showing whether findings are robust or fragile to covariates and cell-composition adjustment.
- Interpretation strictly distinguishes observations from causal, functional, or clinical claims.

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
