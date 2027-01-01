# BIO-013: Independent Human MS White-Matter Cohort Discovery and Feasibility Assessment

**Status:** Assessment Complete — Donor-Independence Audit Updated (`BIO-013.1`, Pending Owner Review)  
**Ticket:** `BIO-013` / `BIO-013.1` — Independent non-UKMSTB MS white-matter cohort discovery, dataset assessment & donor-independence audit  
**Assessment Date:** `2026-12-21`  
**Mode:** Read-only discovery and metadata feasibility assessment (**zero** expression matrices, `.h5ad`/`.rds` files, FASTQ/SRA reads, or large biological archives downloaded)  
**Companion Machine-Readable Inventory:** [`docs/datasets/bio-013-candidate-inventory.csv`](./bio-013-candidate-inventory.csv) (`31` formally inventoried candidates; `27` stable columns)  
**Governing Upstream Corpus:** [`BIO-002`](../scientific-methodology/initial-ms-research-question.md), [`BIO-003`](./gse138614-assessment.md), [`BIO-004`](./gse279181-assessment.md), [`BIO-005`](../analysis/statistical-analysis-plan.md), [`BIO-012`](../analysis/bio-012-integrated-evidence-synthesis.md), [`scientific-limitations.md`](../limitations/scientific-limitations.md)

> **Epistemic Labeling Convention:** Throughout this report, claims are explicitly labeled as **`[Verified Fact]`** (directly confirmed from authoritative NCBI GEO, SRA, BioProject, BioStudies/ArrayExpress, Zenodo, primary supplementary metadata Excel, or peer-reviewed PMC/PubMed primary records on `2026-12-21`), **`[Interpretation]`** (methodological, statistical, or cross-cohort inference drawn from verified facts), **`[Recommendation]`** (proposed project decision requiring owner review), or **`[Unknown]`** (information absent from or unresolvable in inspected metadata without direct supplementary-table or file-level audit).

---

## Executive Summary

> **Central Question (`BIO-013`):** *Is there an independently collected human MS white-matter transcriptomic cohort suitable for assessing whether the biological patterns identified in `BIO-009` through `BIO-012` reproduce outside UKMSTB?*

**Short Answer:** **Yes — with verified donor-level UKMSTB independence for `GSE279972` and `GSE283092`, and explicit cross-cohort/QC gates before acquisition `[Recommendation]`.** Across `114` unique NCBI GEO series screened plus BioStudies/ArrayExpress, BioProject, ENA, Europe PMC, and Zenodo searches, **`31` candidate datasets/studies** were formally inventoried in [`bio-013-candidate-inventory.csv`](./bio-013-candidate-inventory.csv):

- **`15` classified as `Confirmed independent`** of UKMSTB (`10` ranked viable candidates + `5` unsuitable for focal-lesion replication) — **all backed by primary-source biobank verification**.
- **`5` classified as `Potentially independent — overlap not fully resolved`** (`GSE208747`, `GSE301908`, `GSE214334`, `GSE38010`, `E-MTAB-17040`) — reflecting conservative downgrading of `GSE208747` and `GSE301908` until their primary-text Methods/`Table S1` bank statements are directly inspected.
- **`11` classified as `Not independent / unsuitable as external validation`** — the `3` existing project datasets (`GSE138614`, `GSE279181`, `GSE279180`) plus **`8` external UKMSTB-linked/overlapping cohorts** (`GSE231587`, `GSE290554`/`GSE290450`/`GSE290552`, `GSE118257`, `PRJNA544731`, `PRJNA726991`, `EGAD00001009169`, `GSE52139`, `GSE26927`).

### Headline Shortlist (Post-`BIO-013.1` Donor-Independence Audit)

1. **Rank 1 Overall — [`GSE279972`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE279972) (van der Vliet et al., 2026, *Nat Neurosci*, `PMC13337515`)**: Directly verified via **`41593_2026_2302_MOESM8_ESM.xlsx` (`51 KB` study metadata table)** — `100%` **Netherlands Brain Bank (`NBB`, Amsterdam)**, **`38 / 38` eligible UKMSTB-independent donors (`28` MS, `10` Controls; `0` confirmed, `0` probable, `0` unresolved UKMSTB overlaps)** across `109` deposited GSMs (`105` QC-passed RNA-seq in paper). Verified pairing yields **`26` paired `Focal + PLWM` MS donors** (`AL=13`, `ML[CA]=15`, `IL=7`, `RL=10`) and **`6` paired `Focal + NAWM` donors**. Remaining `BIO-014` gates: identify the `4` paper-QC-excluded samples (`109 → 105`), handle `9` samples with `RQN < 3.0`, confirm `NEBNext` rRNA-depletion vs. poly-A chemistry (`MOESM1_ESM.pdf`), and obtain clinical MS subtypes; `MS vs. CWM` carries an **`18.6`-year control age gap** (`77.8` vs. `59.2 y`).
2. **Rank 2 Overall (UKMSTB-Independent Fallback & Total-RNA Complement — NOT Independent of `GSE279972`) — [`GSE283092`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE283092) (Chen et al., 2025, *Brain*, `PMC12129743`)**: Confirmed **rRNA-depleted bulk total RNA-seq** (`QIAseq FastSelect`, matching `GSE138614`), `100%` `NBB`, **`40` MS donors (`21` ERD, `19` PRD; confirmed in Table 1) / `96` samples** across paired `RL`/`AL` vs. intra-donor `NAWM`. **`GSE283092 ↔ GSE279972` donor overlap is `Unresolved`** (`14/40` `age × sex` collisions across `12` `GSE279972` MS donors; shared NBB cohort and co-authors) — **strictly prohibited from being treated as an independent replication of `GSE279972`**.
3. **Key Complementary Cohorts (Ranks Unchanged)**: `GSE224377` (`Rank 3`, `9` paired `CI` vs. `NAWM`, `NBB`), `GSE149326` (`Rank 4`, `10` paired LCM `WML` vs. `NAWM`, `NBB`/AMSC), `GSE208747` (`Rank 5`, `#1` spatial candidate — *downgraded to `Potentially independent` pending primary-text bank audit*), `GSE108000` (`Rank 6`, Agilent microarray rim corroboration, `NBB`), `GSE277435` (`Rank 7`, Visium with DMT metadata, `NBB`), `GSE301908` (`Rank 8`, `#1` non-UKMSTB snRNA-seq candidate — *downgraded to `Potentially independent` pending `Table S1` bank audit*), and **`GSE227781`** (`Rank 9`, **NIH NeuroBioBank / HBSFRC UCLA** — confirmed independent of **both** UKMSTB and NBB).

---

## Correction Log (`BIO-013.1` Donor-Independence Audit — `2026-12-21`)

This targeted correction resolves the donor-independence ambiguity flagged during owner review prior to `BIO-014`:

| Issue Audited | Previous `BIO-013` State | Corrected `BIO-013.1` State & Reason |
| :--- | :--- | :--- |
| **Attribution of "8 unique reused donors"** | Summary proximity risked conflating `GSE279972` with the `8` reused UKMSTB donors. | **Explicitly separated:** The `8` reused donors across `GSE138614 ∪ GSE279181` belong exclusively to excluded UKMSTB cohort **`GSE290554` (`GSE290450`/`GSE290552`, `EXCL-05`)**, **NOT** to `GSE279972` (`0` UKMSTB overlaps). |
| **`GSE290554` vs. `GSE279180` donor overlap** | Reported `8` unique overlapping donors (`GSE138614 ∪ GSE279181`); noted `C045` only qualitatively. | **Updated to `9` confirmed unique overlapping project donors** across `GSE138614 ∪ GSE279181 ∪ GSE279180` after confirming exact match of **`Control C045`** (`GSM8813340` & `GSE290552` `GSM8816433`, M, 77y, PMI 22h) to **`GSE279180` `CO45`** (`Table 3.2B`). Also corrected `GSE279180` unique donor count from `13` to **`12`** (`6` MS + `6` CTRL; `MS94` & `CO96` are ST-only). |
| **`GSE279972` donor crosswalk & QC** | Donor crosswalk, pairing, age, and RQN listed as `[Unknown]` (outside GEO GSMs). | **Directly audited `41593_2026_2302_MOESM8_ESM.xlsx` (`51 KB`, metadata-only):** `109/110` rows map 1:1 to GEO (`ID-106` omitted); `38/38` confirmed UKMSTB-independent donors (`28` MS, `10` CTRL); `26` paired `Focal+PLWM`, `6` paired `Focal+NAWM`; uncovered **`18.6`-year control age gap** (`77.8` vs. `59.2 y`), **`9` samples with `RQN < 3.0`** (min `1.9`), and anonymized IDs (`MS01`–`MS28`) preventing raw NBB de-duplication. |
| **`GSE283092 ↔ GSE279972` overlap** | Warned qualitatively about shared NBB risk. | Formally classified **`Unresolved`** (`14/40` `age × sex` collisions across **`12`** distinct `GSE279972` MS donors; shared NBB co-authors **Chen, van den Bosch, Huitinga**; `awae414_supplementary_data.pdf` unavailable via PMC/Europe PMC). **Explicitly prohibited from treating them as mutually independent replications.** |
| **Independence terminology & totals** | Single `ukmstb_independence_class` column (`17` / `3` / `11`). | Split into **3 explicit columns** (`provenance_independence_vs_ukmstb`, `donor_level_independence_vs_ukmstb`, `cross_candidate_donor_independence`; CSV now **`27` columns**). Conservatively downgraded **`GSE208747`** (`CAND-05`) and **`GSE301908`** (`CAND-08`) to **`Potentially independent — overlap not fully resolved`** because their primary GEO/PubMed records lack NBB sole-source confirmation. Revised totals: **`15` / `5` / `11`** (`31` total). |

---

## 1. Assessment Criteria (Grounded in Existing Project Specifications)

Criteria are anchored directly to [`BIO-002`](../scientific-methodology/initial-ms-research-question.md) (Core Research Question, Section 6.1, Conditional Module 6), [`BIO-003`](./gse138614-assessment.md), [`BIO-004`](./gse279181-assessment.md), [`BIO-005`](../analysis/statistical-analysis-plan.md) (donor-level replication & non-destructive batch rules), [`BIO-012`](../analysis/bio-012-integrated-evidence-synthesis.md) (Priority Limitations 1–9), and [`scientific-limitations.md`](../limitations/scientific-limitations.md).

| # | Assessment Dimension | Operational Criterion | Why It Matters in BioDiscovery |
|---:|---|---|---|
| 1 | **Human MS tissue** | Post-mortem *Homo sapiens* CNS tissue with confirmed MS diagnosis (excluding mouse/EAE, iPSC, organoid, and PBMC/CSF-only studies) | Required by `BIO-002` scope |
| 2 | **White matter (`WM`) availability** | Unambiguous cerebral WM compartment, cleanly separable from cortical grey matter (`GM`) and spinal cord (`SC`) | Avoids GM/WM pooling confounding (`BIO-002` Sec. 4.1) |
| 3 | **Lesion & reference categories** | Histologically characterized focal WM lesions (ideally Kuhlmann et al., 2017 staged: `AL`, `CA`/`ML`, `IL`/`CI`, `RL`) plus appropriate reference (`NAWM`, `PLWM`, or `CWM`) | Distinguishes focal-lesion replication from NAWM-only or unstaged studies |
| 4 | **Transcriptomic modality & assay** | Bulk RNA-seq (noting rRNA-depleted total vs. 3' poly-A), microarray, snRNA-seq, or spatial transcriptomics (Visium/GeoMx/MERSCOPE/Stereo-seq) | Different modalities are **not** directly interchangeable (`BIO-002` Sec. 4.3; `Thrupp et al., 2020`) |
| 5 | **Independent donor count ($N_{\text{donors}}$)** | Strictly distinguish unique human donors from tissue samples, lesions, slides, ROIs/AOIs, spots, or nuclei | Donor is the biological replication unit (`BIO-005` Sec. 1.1; no universal minimum threshold invented) |
| 6 | **MS subtype & lesion-state metadata** | Clinical subtype (`RRMS`, `SPMS`, `PPMS`, `PRMS`) and histological staging criteria | `GSE138614`/`GSE279181` are progressive-MS cohorts; pooling acute fulminant MS alters estimand |
| 7 | **Reference tissue availability** | Non-MS control WM (`CWM`), distant `NAWM`, and/or periplaque WM (`PPWM`/`PLWM`) | `PPWM != distant NAWM != CWM` (`BIO-012` Limitation 9) |
| 8 | **Donor-level metadata & pairing** | Explicit `donor_id`, intra-donor pairing (lesion + `NAWM`/`PLWM`), `age`, `sex`, `PMI`, `cause of death`, `DMT history` | Enables donor-aware paired modeling and covariate auditing |
| 9 | **Raw / processed expression availability** | Open, minimally processed integer counts, raw array files, SpaceRanger matrices, or `.h5` matrices (avoiding opaque pre-corrected matrices alone) | Preserves reproducibility and prohibits destructive pre-correction (`BIO-005` Sec. 5) |
| 10 | **Technical metadata** | Platform (`GPL*`), library prep (rRNA depletion vs. 3' poly-A), read depth, batch/chip ID, tissue quality (`RIN`/`RQN`) | Tests modality match for splicing/ncRNA and detects chip/batch collinearity |
| 11 | **Publication & accession provenance** | Direct primary repository accession (`GSE*`/`PRJNA*`/`E-MTAB-*`/`EGAD*`) + peer-reviewed primary paper & supplementary metadata | Prevents relying solely on secondary reviews |
| 12 | **Genuine UKMSTB independence** | Verified brain-bank provenance and explicit cross-check against all **`27` unique UKMSTB project donors** (`GSE138614 ∪ GSE279181 ∪ GSE279180`) | Unknown overlap is **never** proof of independence |

> **Statistical Guardrail:** Consistent with `BIO-002` and `BIO-005`, **no universal minimum donor threshold** is invented to accept or reject a cohort, and **no arbitrary numeric composite score** is assigned. Small independent cohorts remain scientifically informative when their low `df` and exploratory status are stated explicitly.

---

## 2. Search Strategy, Scope, and Date

All primary repository and literature searches were executed on **`2026-12-21`** using read-only metadata APIs (no expression matrices, `.h5ad`/`.rds` files, or FASTQ reads downloaded) **`[Verified Fact]`**.

### 2.1 Authoritative Sources Queried

1. **NCBI GEO (`db=gds` + SOFT `targ=self` & `targ=gsm` `view=quick`/`full`)**:
   - Query A: `("multiple sclerosis"[All Fields]) AND ("white matter"[All Fields] OR "NAWM"[All Fields] OR "lesion"[All Fields] OR "plaque"[All Fields] OR "corpus callosum"[All Fields]) AND "Homo sapiens"[Organism] AND "gse"[Entry Type]` → `74` hits.
   - Query B: `("multiple sclerosis"[Title]) AND ("brain"[All Fields] OR "CNS"[All Fields] OR "cortex"[All Fields] OR "spinal cord"[All Fields]) AND "Homo sapiens"[Organism] AND "gse"[Entry Type]` → `101` hits.
   - Union: **`114` unique GDS UIDs** → **`82` CNS/WM/lesion-filtered GSEs** → **`40` GEO series** full header inspections → **`30` deep GSM-level characteristic/supplementary audits** (+ `GSE279180` GSMs in `BIO-013.1`) + FTP `filelist.txt` and HTTP `HEAD` checks on NCBI `GRCh38.p13` raw count endpoints.
2. **NCBI BioProject & SRA (`esearch`/`esummary`)**: `76` BioProjects (capturing non-GEO submissions `PRJNA544731` and `PRJNA726991`); SRA run counts verified for `PRJNA1175643` (`109`), `PRJNA1191847` (`55`), `PRJNA930742` (`18`), `PRJNA743676` (`87`), `PRJNA946811` (`30`), and `PRJNA749443` (`20`).
3. **BioStudies / ArrayExpress REST API**: `"multiple sclerosis" "white matter"` (`253` hits, surfacing `E-MTAB-17040`, released `2026-05-11`), `"multiple sclerosis" "brain" RNA`, and `"multiple sclerosis" "lesion" transcriptomics`.
4. **ENA Portal API**: Broad wildcard study query returned `0` hits due to Solr syntax strictness (**search limitation in Section 8**).
5. **Europe PMC & NCBI PMC Full-Text XML (`efetch db=pmc`)**: Verified brain-bank provenance, UKMSTB/Imperial/Reynolds mentions, library chemistry, donor counts, and supplementary tables across **`17` open-access PMC articles** (`PMC13337515`, `PMC12129743`, `PMC8796391`, `PMC10328906`, `PMC8914505`, `PMC5742619`, `PMC12176629`, `PMC8719282`, `PMC6525478`, `PMC6485096`, `PMC10524830`, `PMC10891081`, `PMC3405500`, `PMC3286337`, `PMC12475462`, `PMC6731122`, `PMC6416318`).
6. **Primary Metadata Table Audit (`BIO-013.1`)**: Parsed **`41593_2026_2302_MOESM8_ESM.xlsx`** (`51,116` bytes, Springer Nature `Source Data Extended Data Fig. 1a` for `GSE279972`) in memory using Python stdlib (`zipfile` + `ElementTree`) — zero expression values. Also probed `awae414_supplementary_data.pdf` (`PMC12129743`, `GSE283092`): returned HTML wrapper on PMC and HTTP `403` on Europe PMC.
7. **Zenodo REST API (Metadata JSON Only)**: [`8338963`](https://zenodo.org/records/8338963) (Macnair et al., 2025) and [`17735822`](https://zenodo.org/records/17735822) (van der Vliet et al., 2026).

### 2.2 Screening Funnel Summary

- **`114` unique GEO series** + `76` BioProjects + BioStudies/ArrayExpress + targeted literature records screened.
- **Excluded during initial triage** (out-of-scope tissue/model): *Cortical GM-only* (`GSE135511`, `GSE131282`, `GSE174647`, `GSE277430`, `GSE207680`), *sorted single-cell/niche-only* (`GSE255290`, `GSE83670`, `GSE216026`–`GSE216028`, `GSE144744`), *mouse/iPSC/organoid/ependymal/PBMC/drug perturbations* (`GSE130119`, `GSE297192`/`297365`/`297690`, `GSE238221`/`211739`/`233295`, `GSE301585`/`283715`, `GSE347634`/`344578`/`316688`, `GSE268150`/`282369`/`249381`), and *optic chiasm sibling* `GSE100297` (recorded under `GSE123496`).
- **`31` distinct candidate datasets/studies** formally inventoried in [`bio-013-candidate-inventory.csv`](./bio-013-candidate-inventory.csv).

---

## 3. Independence Audit & Explicit Exclusion of False Independence

### 3.1 Separated Independence Terminology (`BIO-013.1` Controlled Framework)

To eliminate ambiguity between institutional source and individual subjects, this assessment strictly separates **five distinct concepts** (mapped to three dedicated CSV columns alongside `ukmstb_independence_class`):

| Concept | Exact Operational Meaning | What It Does **NOT** Guarantee |
| :--- | :--- | :--- |
| **`Independent biobank/provenance`** | Tissue supplied by a different brain bank/autopsy program than UKMSTB (e.g., NBB Amsterdam or NIH NeuroBioBank UCLA), verified in primary repository or full-text records. | Does **not** exclude rare dual-banked donors without checking demographic/ID metadata, and does **not** prove independence from *other* candidates using the same non-UKMSTB bank. |
| **`Independent donor population`** | Zero confirmed, probable, or unresolved donor overlap with the reference cohort (`27` unique UKMSTB project donors across `GSE138614 ∪ GSE279181 ∪ GSE279180`). | Does **not** establish contrast comparability, adequate statistical power, or independence from a third cohort in the same biobank. |
| **`Independent external replication`** | Concordant, pre-registered evaluation of a **comparable contrast** inside both an **independent biobank/provenance** AND an **independent donor population** (zero circularity). | **Not** satisfied by `GSE279181`/`GSE279180` (shared UKMSTB), `GSE290554` (`9` overlapping donors), or a second un-de-duplicated NBB cohort treated as separate from `GSE279972`. |
| **`Partial donor overlap`** | Candidate shares **some (not all)** donors with an existing project cohort (e.g., `GSE279181` shares `2` donors with `GSE138614`; `GSE290554` shares **`9`** donors with `GSE138614 ∪ GSE279181 ∪ GSE279180`). | Never qualifies as `Confirmed independent` as a whole dataset; overlapping donors must be identified and excluded before any non-overlapping analysis. |
| **`Unresolved donor overlap`** | Donor IDs or primary-record bank provenance are missing, anonymized without a cross-study key, or uninspectable (e.g., `GSE283092 ↔ GSE279972`; `GSE208747` & `GSE301908` vs. UKMSTB). | **Unknown overlap is NEVER proof of independence.** Affected pairs are explicitly prohibited from counting as independent replications of one another. |

### 3.2 Revised Classification Totals (`N = 31` Inventoried Candidates)

| `ukmstb_independence_class` | Count | Biobank / Provenance Breakdown |
| :--- | :---: | :--- |
| **`Confirmed independent`** | **`15`** | `11` NBB-only + `1` dual-bank NBB/EBTB (`GSE179427`) [= `12` NBB-involving] + `2` US NIH NeuroBioBank/HBSFRC UCLA (`GSE227781`, `GSE123496`) + `1` Vienna+Amsterdam (`GSE32915`) |
| **`Potentially independent — overlap not fully resolved`** | **`5`** | `GSE208747` (`CAND-05`), `GSE301908` (`CAND-08`), `GSE214334` (`CAND-18`), `GSE38010` (`CAND-19`), `E-MTAB-17040` (`CAND-20`) |
| **`Not independent / unsuitable as external validation`** | **`11`** | `3` existing project datasets (`GSE138614`, `GSE279181`, `GSE279180`) + `8` external UKMSTB-linked/overlapping cohorts (`EXCL-04`–`EXCL-11`) |
| **Total** | **`31`** | Zero double-counted SuperSeries/SubSeries rows |

### 3.2A Explicit Donor-Overlap & Eligibility Audit: `GSE279972` vs. Existing Project Cohorts

**Canonical Existing Project Donor Union (`27` unique UKMSTB donors):**
- `GSE138614`: `15` donors (`10` MS: `MS408`, `MS423`, `MS506`, `MS513`, `MS528`, `MS530`, `MS549`, `MS576`, `MS585`, `MS403`; `5` CTRL: `C25`, `C36*`, `C48*`, `PDC39`, `PDC40`).
- `GSE279181`: `13` donors (`7` MS: `MS94`, `MS197`, `MS229`, `MS377`, `MS411`, `MS497`, `MS549`; `6` CTRL: `CO37`, `PDCO40`, `CO41`, `CO74`, `CO85`, `CO96`). Overlap with `GSE138614` = `2` (`MS549`, `PDCO40`/`PDC40`) → union = `15 + 13 - 2 = 26`.
- `GSE279180` (snRNA-seq sibling): `12` donors (`6` MS + `6` CTRL; `MS94` & `CO96` are ST-only; adds `1` new donor **`CO45`**, M, 77y, PMI 22h) → **union = `26 + 1 = 27` unique UKMSTB project donors**.

**`GSE279972` (`MOESM8_ESM.xlsx`, `109` GEO-matched samples / `38` unique donors) Audit:**

| Audit Metric | Verified Count | Evidence & Notes |
| :--- | :---: | :--- |
| **Total candidate donors in GEO (`n = 109` GSMs)** | **`38`** | `28` MS (`MS01`–`MS28`) + `10` Controls (`CT01`–`CT10`), `100%` NBB Amsterdam (`NHB01`–`NHB52`, PMDs `6:15–11:30 h`). Row `ID-106` (`MS01`, `2.3`, blank `GS_ID`/`RQN`) is absent from GEO. |
| **Confirmed overlapping donors vs. UKMSTB (`27` donors)** | **`0`** | Zero shared UKMSTB IDs, zero shared biobank/country, zero multi-variable matches (`PMC13337515` + `MOESM8_ESM.xlsx`). |
| **Probable or unresolved overlaps vs. UKMSTB** | **`0`** | All `10` coincidental `(sex, age)` pairs differ in biobank/country, diagnosis, PMD, and/or duration (see notable examples below). |
| **Eligible for independent replication (vs. UKMSTB)** | **`38 / 38`** | **`28` MS** + **`10` Controls** under conservative rule. |
| **Paired `Focal Lesion vs. PLWM` (intra-donor)** | **`26` MS donors** | `AL+PLWM = 13`, `ML(CA)+PLWM = 15`, `IL+PLWM = 7`, `RL+PLWM = 10` → **Strongly feasible** (`PLWM` = periplaque WM, analogous to `GSE279181` `PPWM`). |
| **Paired `Focal Lesion vs. NAWM` (intra-donor)** | **`6` MS donors** | `MS08`, `MS15`, `MS19`, `MS21`, `MS23`, `MS28` (`MS14`, `MS24` have `NAWM` only → `8` total MS donors with `NAWM`) → **Exploratory distant-`NAWM` bridge (`df = 5`)**. |
| **Inter-donor `MS vs. CWM`** | **`28` vs. `10` donors** | **Age-confounded:** Controls mean **`77.8 y`** (`71–87`) vs. MS **`59.2 y`** (`39–95`), **`18.6`-year gap** → secondary/age-adjusted exploratory only. |

*Illustrative coincidental `(sex, age)` non-matches (NBB vs. UKMSTB, all `Confirmed non-match` due to distinct biobank/country + discordant PMD/duration/diagnosis):*
- `GSE279972` `MS18` (NBB, F, `54 y`, PMD `9:25 h`, dur `27 y`) vs. UKMSTB `MS423` (F, `54 y`, PMI `10 h`, dur `30 y`) and `MS403` (F, `54 y`, PMI `11 h`, dur `26 y`).
- `GSE279972` `MS19` (NBB, M, `50 y`, PMD `10:50 h`, dur `21 y`) vs. UKMSTB `MS549` (M, `50 y`, PMI `8 h`, dur `29 y`).
- `GSE279972` `MS14` (NBB, F, `61 y`, PMD `10:00 h`, MS) vs. UKMSTB `PDC40` (Control, F, `61 y`, PMI `15 h`) and `MS506` (F, `61 y`, PMI `21 h`).
- `GSE279972` `CT02` (NBB Control, M, `75 y`, PMD `7:15 h`) vs. UKMSTB `MS576` (MS, M, `75 y`, PMI `25 h`).
- `GSE279972` `MS13` (NBB, F, `53 y`, PMD `7:15 h`) vs. UKMSTB `MS585` (F, `53 y`, PMI `27 h`); `MS05` (NBB, M, `53 y`, PMD `10:00 h`) vs. `MS229` (M, `53 y`, PMI `13 h`); `MS10`/`MS16` (NBB, M, `54 y`, MS) vs. `CO41` (Control, M, `54 y`, PMI `20 h`).

*Verified `GSE279972` QC flag (`MOESM8_ESM.xlsx`):* **`9` samples have `RQN < 3.0`** — `ID-005` (`MS04`, `6`, `1.9`), `ID-006` (`MS04`, `PLWM`, `2.8`), `ID-012` (`MS11`, `6`, `2.6`), `ID-046` (`MS21`, `3.1_3.2`, `2.3`), `ID-064` (`MS28`, `3.1_3.2`, `2.1`), `ID-066` (`MS27`, `2.3`, `2.9`), `ID-068` (`MS27`, `3.3`, `2.1`), `ID-099` (`MS12`, `PLWM`, `2.8`), `ID-100` (`MS12`, `4`, `2.6`).

### 3.2B Reconciled Donor-Overlap Table: `GSE290554` (`EXCL-05`) — Source of the Previously Reported "8 Donors" (+ `9th` Match `C045`)

> **Resolution:** The **`8` unique project donors** referenced in the initial `BIO-013` summary belong strictly to excluded UKMSTB cingulate-gyrus cohort **`GSE290554`** (`GSE290450` + `GSE290552`, BenevolentAI 2025) — **NOT `GSE279972`**. Reconciling against `GSE279180` as well reveals a **`9th` confirmed overlapping project donor (`C045` = `CO45`)**.

| Candidate Dataset & GSM | Candidate Donor ID | Existing Project Dataset & Donor ID | Match Evidence & Source | Match Class | Eligible for Independent Replication? |
| :--- | :--- | :--- | :--- | :---: | :---: |
| `GSE290450` `GSM8813324` | `MS MS403` | `GSE138614` (`MS10` / `MS403`) | Exact UKMSTB ID, F, `54 y`, PMI `11 h`, CoD: End stage of MS (`GEO` + [`gse138614-sample-inventory.csv`](./gse138614-sample-inventory.csv)) | **Confirmed** | **No** |
| `GSE290450` `GSM8813390` | `MS MS528` | `GSE138614` (`MS5` / `MS528`) | Exact UKMSTB ID, F, `45 y`, PMI `17 h`, CoD: MS | **Confirmed** | **No** |
| `GSE290450` `GSM8813351` | `MS MS576` | `GSE138614` (`MS8` / `MS576`) | Exact UKMSTB ID, M, `75 y`, PMI `25 h`, CoD: Pneumonia, MS | **Confirmed** | **No** |
| `GSE290450` `GSM8813369` | `MS MS549` | `GSE138614` (`MS7` / `MS549`) **AND** `GSE279181`/`GSE279180` (`MS549`) | Exact UKMSTB ID, M, `50 y`, PMI `8 h`, CoD: End stage of MS (**counted ONCE in union**) | **Confirmed** | **No** |
| `GSE290450` `GSM8813373` | `MS MS094` | `GSE279181` (`MS94`, ST-only) | Exact UKMSTB ID, F, `42 y`, PMI `11 h`, CoD: Bronchopneumonia, MS (`GEO` + [`gse279181-sample-inventory.csv`](./gse279181-sample-inventory.csv)) | **Confirmed** | **No** |
| `GSE290450` `GSM8813326` | `MS MS497` | `GSE279181`/`GSE279180` (`MS497`) | Exact UKMSTB ID, F, `60 y`, PMI `26 h`, CoD: Aspiration pneumonia | **Confirmed** | **No** |
| `GSE290450` `GSM8813397` | `Control C074` | `GSE279181`/`GSE279180` (`CO74`) | Exact UKMSTB ID, F, `84 y`, PMI `22 h`, CoD: Acute MI, CKD | **Confirmed** | **No** |
| `GSE290450` `GSM8813360` | `Control C096` | `GSE279181` (`CO96`, ST-only) | Exact UKMSTB ID, F, `68 y`, PMI `NA`, CoD: Aspiration pneumonia, Parkinson's, atherosclerosis | **Confirmed** | **No** |
| `GSE290450` `GSM8813340` **&** `GSE290552` `GSM8816433` | `Control C045` | `GSE279180` (`CO45`, snRNA-seq-only) | Exact UKMSTB ID, M, `77 y`, PMI `22 h`, CoD: cardiopulmonary degeneration, prostate cancer, Alzheimer's (**1 donor, 2 SubSeries**) | **Confirmed** | **No** |

**Exact Reconciliation Arithmetic (`GSE290554`):**
- Confirmed overlaps with `GSE138614`: **`4`** (`MS403`, `MS528`, `MS549`, `MS576`).
- Confirmed overlaps with `GSE279181`: **`5`** (`MS094`, `MS497`, `MS549`, `C074`, `C096`).
- Union across `GSE138614 ∪ GSE279181`: **`4 + 5 − 1 = 8`** unique confirmed overlapping donors (`MS549` counted once).
- Union across `GSE138614 ∪ GSE279181 ∪ GSE279180`: **`8 + 1 = 9`** unique confirmed overlapping donors (adding `C045` = `CO45`, present in both `GSE290450` and `GSE290552`).

### 3.2C Complete Exclusion Register (`EXCL-01`–`EXCL-11`)

| ID | Accession | Study | Bank | Verified Overlap / Exclusion Basis |
| :--- | :--- | :--- | :--- | :--- |
| `EXCL-01` | `GSE138614` | Elkjær et al. (2019) | UKMSTB (+ 2 PDC) | **SELF** (primary discovery cohort, `BIO-003`/`007`–`010`) |
| `EXCL-02` | `GSE279181` | Lerma-Martín et al. (2024) | UKMSTB | **SELF** + confirmed overlaps `MS549`, `PDCO40`/`PDC40` with `GSE138614` |
| `EXCL-03` | `GSE279180` | Lerma-Martín et al. (2024) | UKMSTB | **SuperSeries `GSE279183` sibling** (`12` donors: `6` MS + `6` CTRL incl. `CO45`); internal attribution only (`BIO-012` Priority 2) |
| `EXCL-04` | `GSE231587` (`GSE231584`/`85`/`86`) | Elkjær et al. (2024) | UKMSTB | `100%` reuse of `GSE138614` donors (`C1`, `C3`, `C4`, `MS1`..`MS10`) |
| `EXCL-05` | `GSE290554` (`GSE290450`/`GSE290552`) | BenevolentAI (2025) | **UKMSTB** | **`9` confirmed unique overlapping project donors** (Table 3.2B) + wrong compartment (cingulate gyrus) |
| `EXCL-06` | `GSE118257` | Jäkel et al. (2019) | UKMSTB (+ 1 EBB) | Confirmed overlap `CO25` = `C25`/`C1` (`GSE138614`) + `8/9` UKMSTB donors (`N = 4` MS) |
| `EXCL-07` | `PRJNA544731` | Schirmer et al. (2019) | **UKMSTB** + Maryland | UKMSTB acknowledged in `PMC6731122` + predominantly cortical GM |
| `EXCL-08` | `PRJNA726991` | Trobisch et al. (2022) | **UKMSTB** | `100%` UKMSTB ethics `08/MRE09/31` (same protocol as `GSE279181`) |
| `EXCL-09` | `EGAD00001009169` (Zenodo `8338963`) | Macnair et al. (2025) | **UKMSTB** + EBB + NBB | Multi-bank cohort including UKMSTB; not independent as a whole cohort |
| `EXCL-10` | `GSE52139` | Lieury et al. (2014) | **UKMSTB** | Confirmed overlap `MS403` = `MS10` (`GSE138614`) + spinal cord (not cerebral WM) |
| `EXCL-11` | `GSE26927` | Durrenberger et al. (2015) | BrainNet / **Imperial** | Confirmed overlap `MS197` (`GSE279181`) + `100%` subpial cortical GM (`0` WM) |

### 3.3 `GSE283092 ↔ GSE279972` Donor-Overlap Resolution (`Unresolved`)

- **Classification:** **`Unresolved`** *(high risk of partial donor overlap)*.
- **Verified evidence `[Verified Fact]`:**
  1. Both draw `100%` of their MS donors from the **same Netherlands Brain Bank (`NBB`) MS autopsy archive** (`n = 239` MS donors in Chen et al. 2025; `n = 250` MS donors in van der Vliet et al. 2026).
  2. Both share **key NBB investigators/co-authors**: **J. Q. Alida Chen** (first author of `GSE283092`, co-author of `GSE279972`), **Aletta M. R. van den Bosch**, and **Inge Huitinga**.
  3. **`GSE279972` (`MOESM8_ESM.xlsx`) uses anonymized codes (`MS01`–`MS28`)**, **`GSE283092` GEO GSMs omit `donor_id` entirely**, and `awae414_supplementary_data.pdf` (`Supplementary Table 1`) is **not** openly retrievable via PMC/Europe PMC (`text/html` wrapper / HTTP `403`).
  4. A conservative `(sex, age)` screen comparing all `40` inferred `GSE283092` donor tuples against all `28` `GSE279972` MS donors detected **`14 / 40` `GSE283092` tuples sharing exact `(sex, age)` with `12` distinct `GSE279972` MS donors** (`MS03`, `MS05`, `MS08`, `MS10`, `MS13`, `MS14`, `MS16`, `MS17`, `MS18`, `MS20`, `MS22`, `MS27`). Because `(sex, age)` alone cannot confirm or exclude donor identity, overlap remains strictly **`Unresolved`**.
- **Binding Governance Rule `[Recommendation]`:** **`GSE283092` and `GSE279972` MUST NOT be treated as mutually independent external replications of one another** until raw NBB donor registration IDs (or multi-variable tables matching `PMD`, `CSF pH`, `brain weight`, and `disease duration`) are obtained and de-duplicated.

### 3.4 Broader Intra-NBB Coupling Summary

Among the **`15` `Confirmed independent` (non-UKMSTB)** datasets:
- **`11` are NBB-only**: `GSE279972`, `GSE283092`, `GSE224377`, `GSE149326`, `GSE108000`, `GSE277435`, `GSE180759`, `GSE281807`, `GSE234700`, `GSE126802`, `GSE111972`.
- **`1` is dual-bank NBB/EBTB**: `GSE179427` (MS = `NBB`; CTRL = `EBTB`).
- **Total NBB-involving among `Confirmed independent`: `12 / 15`** (plus `GSE208747` and `GSE301908` downgraded to `Potentially independent` until primary-text NBB confirmation).
- **Confirmed non-UKMSTB AND non-NBB:** **`GSE227781`** (`CAND-09`, NIH NeuroBioBank / HBSFRC UCLA), **`GSE123496`** (`CAND-13`, HBSFRC UCLA), and **`GSE32915`** (`CAND-17`, Vienna + Amsterdam UMC).

---

## 4. Detailed Profiles of Ranked Candidates (`CAND-01`–`CAND-12`)

Full structured fields and URLs appear in [`bio-013-candidate-inventory.csv`](./bio-013-candidate-inventory.csv).

### Bulk RNA-Seq Candidates (`External replication of comparable contrast`)

#### `CAND-01` — `GSE279972` (*Rank 1 Overall — `Confirmed independent` vs. UKMSTB; Narrowed `BIO-014` Gates*)
- **Publication:** van der Vliet et al. (2026), *Nature Neuroscience*, PMID `42168651`, `PMC13337515`, DOI `10.1038/s41593-026-02302-3`.
- **Provenance & Independence:** `100%` **`NBB` (Amsterdam)** verified in `PMC13337515` + `MOESM8_ESM.xlsx` → **`Independent biobank/provenance` + `Independent donor population (vs UKMSTB)` (`38/38` eligible; `0` overlaps)**. **`Unresolved donor overlap` vs. `GSE283092`**.
- **Modality & Protocol:** Bulk total RNA-seq (`NEBNext Ultra II Directional`, GenomeScan Leiden, Illumina NovaSeq 6000 `GPL24676`, `GRCh38.p13`). Selection chemistry (rRNA depletion vs. poly-A) requires verification in `41593_2026_2302_MOESM1_ESM.pdf` **`[Unknown]`**.
- **Donor & Sample Structure (Verified in `MOESM8_ESM.xlsx`):** **`38` unique donors (`28` MS, `10` Controls) / `109` GEO GSMs (`105` QC-passed RNA-seq in Table 1; `2` `IL` & `2` `RL` excluded in paper QC)**: **`26` paired `Focal+PLWM` MS donors** (`AL=13`, `ML[CA]=15`, `IL=7`, `RL=10`), **`6` paired `Focal+NAWM` MS donors** (`MS08/15/19/21/23/28`), `10` `CWM` donors.
- **Data Availability:** Open `GSE279972_RAW.tar` (`43.4 MB`, `109` `*.count.txt.gz`), `109` public SRA runs (`PRJNA1175643`), Zenodo `10.5281/zenodo.17735822` (`28.8 MB`), matched proteomics (`PXD056856`), ABPP (`PXD056899`).
- **Key Confounders / Gaps:** **`18.6`-year control age gap** (`CWM` mean `77.8 y` [`71–87`] vs. MS `59.2 y` [`39–95`]); **`9` samples with `RQN < 3.0`** (min `1.9`); missing per-donor clinical MS subtype (`SPMS`/`PPMS`/`RRMS`) in `MOESM8_ESM.xlsx`; anonymized donor codes (`MS01`–`MS28`) prevent cross-NBB de-duplication.

#### `CAND-02` — `GSE283092` (*Rank 2 Overall — UKMSTB-Independent Total-RNA Complement; NOT Independent of `GSE279972`*)
- **Publication:** Chen et al. (2025), *Brain*, PMID `39718981`, `PMC12129743`.
- **Provenance & Independence:** `100%` **`NBB` (Amsterdam)** → **`Confirmed independent` vs. UKMSTB**, **`Unresolved donor overlap` vs. `GSE279972`** (`Section 3.3`).
- **Modality & Protocol:** Confirmed **rRNA-depleted bulk total RNA-seq** (`QIAseq FastSelect`, Trimmomatic `0.39`, HISAT2 `2.2.1`, HTSeq `1.99.2` `GRCh38.105`, NovaSeq 6000 `GPL24676`) — exact chemistry match to `GSE138614`.
- **Donor & Sample Structure:** **`40` MS donors confirmed in Table 1** (`21` ERD [`55` samples] + `19` PRD [`41` samples]; `18` SPMS, `12` PPMS, `6` R-MS, `4` unknown) / **`96` samples** across paired `RL`/`AL` vs. `NAWM` (inferred `40/40` unique tuples in GEO). **Zero `CA`/`ML`, zero `IL`, zero non-MS controls.**
- **Data Availability & Flags:** Open `GSE283092_allCounts.orig.tab.gz`; SRA `PRJNA1191847` lists **`55` runs vs. `96` GSMs** (`[Unknown]` mismatch); `awae414_supplementary_data.pdf` (`Table S1`) blocked via PMC/Europe PMC; low-RIN tail (`3.1–7.9+`).

#### `CAND-03` — `GSE224377` (*Rank 3 — Targeted Chronic-Inactive Paired Bulk Replication*)
- Tiane et al. (2023), *Acta Neuropathol*, `PMC10328906`; `NBB` (`Confirmed independent` vs. UKMSTB; shared-NBB risk). **`9` paired PMS donors (`Patient 1..9`) / `18` samples** (`CI` vs. `NAWM`). Bulk 3' poly-A (`GPL20301`, `9–15M` reads); open NCBI `GRCh38.p13` raw counts (`667 KB`, HTTP `200`) + `18` SRA runs (`PRJNA930742`).

#### `CAND-04` — `GSE149326` (*Rank 4 — Compact Paired LCM `WML`-vs-`NAWM`*)
- van Wageningen et al. (2022), *Brain Commun*, `PMC8914505`; `NBB` & Amsterdam MS Centre (`Confirmed independent` vs. UKMSTB; shared-NBB risk). **`10` paired `WML` vs. `NAWM` donors** (`11` patients / `43` LCM samples incl. `GML`/`NAGM`). `Lexogen QuantSeq 3' FWD` (`GPL18573`); open NCBI `GRCh38.p13` raw counts (`1.08 MB`, HTTP `200`).

### Spatial, Microarray, snRNA-Seq, and Secondary Candidates (`CAND-05`–`CAND-12`)

- **`CAND-05` — `GSE208747` (*Rank 5 Overall; Downgraded to `Potentially independent — overlap not fully resolved`*)**: Alsema et al. (2024), *Nat Neurosci*, PMID `39501035`; `26` Visium slides (`15` WM, `11` GM) + `192` GeoMx `IBA1+` AOIs (`1.51 GB` `RAW.tar`). Secondary web page cites `NBB`, **but GEO SOFT and PubMed abstract omit bank provenance and donor IDs** (paywalled article not in PMC). Requires primary-text/`Table S1` verification + chip-by-group audit.
- **`CAND-06` — `GSE108000` (*Rank 6; `Confirmed independent` vs. UKMSTB*)**: Hendrickx et al. (2017), *Front Immunol*, `PMC5742619`; `NBB`. Two-color Agilent 4x44K (`GPL13497`, `647 MB` `RAW.tar`); `14–15` MS (`7` CA, `8` CI paired `RIM` + `Perilesion_NAWM`; check `age 66, F` possible overlap) + `10` `CWM`. **No lesion core (`LC`).**
- **`CAND-07` — `GSE277435` (*Rank 7; `Confirmed independent` vs. UKMSTB*)**: Fagiani et al. (2025), *Nat Commun*, `PMC12475462`; explicit `NBB` IDs (`7` PMS donors / `12` Visium slides, `163 MB` `RAW.tar`) + **DMT history**. Tiny stage counts (`1` CAL, `2` CI, `1` AL, `1` RL, `0` controls).
- **`CAND-08` — `GSE301908` + `GSE284005` (*Rank 8 Overall; Downgraded to `Potentially independent — overlap not fully resolved`*)**: Feng et al. (2025), *Immunity* (DZNE; PMID blank in GEO). `17` 10x snRNA-seq (`14` CA MS, `3` CTRL; `1.96 GB` `RAW.tar` + `.rds`) + paired `500`-gene MERSCOPE (`GSE284005`). **GEO GSMs omit bank name, donor IDs, and PMID** (secondary search cites `NBB`). Requires direct `Table S1` audit.
- **`CAND-09` — `GSE227781` (*Rank 9 Overall; `Confirmed independent` of BOTH UKMSTB and NBB*)**: Kiss et al. (2023), *Immunity*, `PMC10524830`; **NIH NeuroBioBank / HBSFRC UCLA (USA)**. `12` age/sex-matched donors (`6` MS + `6` CTRL) / `30` snRNA-seq libraries (`18` WM/plaque; `324 MB` `RAW.tar`). Unstaged plaque; `Thrupp` microglial dropout.
- **`CAND-10` — `GSE180759` (*Rank 10; `Confirmed independent` vs. UKMSTB*)**: Absinta et al. (2021), *Nature*, `PMC8719282`; **`100%` `NBB` confirmed in `PMC8719282`** (`5` PMS + `3` CTRL, PMD ≤ `12 h`, `20` snRNA-seq libraries / `66,432` nuclei). Small `N`, `n = 2` core.
- **`CAND-11` — `GSE179427` (*Rank 11; `Confirmed independent` vs. UKMSTB*)**: Miedema et al. (2022), *Acta Neuropathol Commun*, `PMC8796391`; dual-bank confounded (`31` `NAWM` + `11` unstaged `Lesion` `NBB` vs. `26` `CWM` `EBTB`; **`1` paired donor `S06_208`**). Unpaired intra-NBB `Lesion vs. NAWM` only.
- **`CAND-12` — `GSE281807` (`GSE264094` + `GSE281805`, *Rank 12; `Confirmed independent` vs. UKMSTB*)**: Klotz et al. (2025), *Nat Med*, `PMC12176629`; `NBB`. `296` GeoMx WTA AOIs strictly segmented to **`CD68+` myeloid cells**.

---

## 5. Suitability Against `BIO-012` Biological Domains

Per `BIO-012`, **do not equate `LR_vs_PPWM` with `LC_vs_PPWM`**, **treat `P01`/`P02` `LR > LC` as withdrawn**, **treat `P06`/`P07` (`Jaccard = 0.6122`) as ONE overlapping myelin/ensheathment signal**, and **separate `P09` `LC` core depletion (`6/6`) from weak/inconsistent `LR` (`4/6`)**.

- **`External replication of comparable contrast`**: `CAND-01` (`GSE279972`), `CAND-02` (`GSE283092`), `CAND-03` (`GSE224377`), `CAND-04` (`GSE149326`), `CAND-05` (`GSE208747`, *contingent on bank audit*).
- **`Partial biological corroboration`**: `CAND-06` (`GSE108000`), `CAND-07` (`GSE277435`), `CAND-11` (`GSE179427`), `CAND-12` (`GSE281807`).
- **`Cell-type attribution`**: `CAND-08` (`GSE301908`, *contingent on bank audit*), `CAND-09` (`GSE227781`), `CAND-10` (`GSE180759`) — **all subject to `Thrupp et al., 2020` snRNA-seq microglial dropout**.
- **`Unsuitable for independent replication`**: `CAND-13`–`CAND-20` and `EXCL-01`–`EXCL-11`.

| Candidate (Modality) | `P01` Adaptive / `P02` Innate *(pan-lesional)* | `P03` Complement | `P04` Cytokine *(`LC>LR`)* | `P05` ECM / Vascular *(`LC>LR`)* | `P06`/`P07` Myelin *(ONE signal)* | `P08` Sterol *(`LC` strong)* | `P09` OXPHOS *(`LC` vs `LR`)* | Bulk-Only (`CL_004` Splicing, `CL_023`, `ncRNA`) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **`GSE279972`** (Bulk RNA-seq, `38d`) | **Yes** (`AL`/`ML`/`IL`/`RL`) | **Yes** | **Yes** (no rim/core split) | **Yes** | **Yes** | **Yes** | **Yes** (`AL`/`ML`/`IL`/`RL` vs `PLWM`/`NAWM`) | **Pending `MOESM1_ESM.pdf` chemistry check** |
| **`GSE283092`** (Bulk rRNA-depl., `40d`) | **Yes** (`AL`/`RL` vs `NAWM`) | **Yes** | **Yes** (`AL`/`RL` only) | **Yes** (`AL`/`RL` only) | **Yes** | **Yes** | **Yes** (`AL`/`RL` vs `NAWM`) | **YES — exact rRNA-depl. match!** |
| **`GSE224377`** (Bulk 3' poly-A, `9d`) | **Yes** (`CI` vs `NAWM`) | **Yes** | **Yes** (`CI` vs `NAWM`) | **Yes** (`MS497` scar) | **Yes** | **Yes** | **Yes** (`CI` core vs `NAWM`) | **Limited** (3' poly-A) |
| **`GSE149326`** (LCM 3' QuantSeq, `10d`) | **Yes** (`WML` vs `NAWM`) | **Yes** | **Yes** | **Yes** | **Yes** | **Yes** | **Yes** | **Limited** (LCM + 3' QuantSeq) |
| **`GSE208747`** (10x Visium, `15` WM slides) | **Yes** (`IGHV*` dropout) | **Yes** (`IGHV*` dropout) | **Yes** (tests `LC>LR`) | **Yes** (tests `LC>LR`) | **Yes** (`PPWM>LR>LC`) | **Yes** (`LR` vs `LC`) | **Yes** (`LC` vs `LR`) | **No** (3' Visium) |
| **`GSE108000`** (Agilent array, `24–25d`) | **Partial** (no `LC`) | **Partial** | **Partial** (no `LC`) | **Partial** (no `LC`) | **Partial** | **Partial** | **Partial** (rim only) | **No** |
| **`GSE277435`** (10x Visium, `7d`) | **Exploratory** (`1` CAL, `2` CI) | **Exploratory** | **Exploratory** | **Exploratory** | **Exploratory** | **Exploratory** | **Exploratory** | **No** |
| **`GSE301908`** (snRNA-seq, `14 MS/3 C`) | **Attribution** (**`P02` dropout**) | **Attribution** (**dropout**) | **Attribution** | **Attribution** | **Attribution** | **Attribution** | **Attribution** (nuclear) | **No** (`GSE284005` = 500g) |
| **`GSE227781`** (snRNA-seq US, `6 MS/6 C`) | **Attribution** (**`P02` dropout**) | **Attribution** (**dropout**) | **Attribution** | **Attribution** | **Attribution** | **Attribution** | **Attribution** | **No** |
| **`GSE180759`** (snRNA-seq, `5 MS/3 C`) | **Attribution** (**`P02` dropout**) | **Attribution** (**dropout**) | **Attribution** (`CA`/`CI`) | **Attribution** | **Attribution** | **Attribution** | **Attribution** (`n=2` core) | **No** |
| **`GSE179427`** (3' QuantSeq, `41 MS` NBB) | **Partial** (unpaired/unstaged) | **Partial** | **Partial** | **Partial** | **Partial** | **Partial** | **Partial** | **Limited** |
| **`GSE281807`** (GeoMx `CD68+`) | **`P02` only** (myeloid) | **Partial** (myeloid) | **Partial** (myeloid) | **No** (`CD68-` excl.) | **No** | **No** | **No** | **No** |

---

## 6. Transparent Multi-Criteria Ranking & Shortlist Reassessment

Ranked qualitatively across the `7` criteria without fabricated scores or universal donor cutoffs. **No rank positions changed** after `BIO-013.1`; `CAND-05` and `CAND-08` now carry explicit `Potentially independent` provenance flags.

| Rank | Accession | UKMSTB Independence | Eligible Donors / Samples (vs. UKMSTB) | Core Trade-Off & Post-Audit Verdict |
| :---: | :--- | :--- | :--- | :--- |
| **1** | **`GSE279972`** | `Confirmed independent` | **`38 / 38`** (`28` MS, `10` CWM; `26` paired `Focal+PLWM`, `6` `Focal+NAWM`) / `109` (`105` QC) | **Remains Rank 1:** verified `MOESM8_ESM.xlsx` confirms `0` UKMSTB overlaps, broadest lesion spectrum (`AL/ML/IL/RL/PLWM/NAWM/CWM`), and matched proteomics. Gated on `105`-vs-`109` QC IDs, `9` `RQN < 3.0`, `MOESM1` chemistry, and subtype table; `MS vs CWM` age-confounded (`18.6 y`). |
| **2** | **`GSE283092`** | `Confirmed independent` | **`40 / 40`** paired MS / `96` *(**`Unresolved`** vs. `GSE279972`)* | **Remains Rank 2 fallback vs. UKMSTB — NOT independent of `GSE279972`:** largest paired `AL`/`RL vs. NAWM` + confirmed `QIAseq FastSelect` rRNA-depl. chemistry for bulk splicing/ncRNA; lacks `CA`/`IL`/controls; `55`-vs-`96` SRA discrepancy. |
| **3** | **`GSE224377`** | `Confirmed independent` | `9` paired PMS / `18` | Targeted `CI vs. NAWM` paired bulk + open NCBI raw counts; small `N = 9`, 3' poly-A only. |
| **4** | **`GSE149326`** | `Confirmed independent` | `10` paired WM / `43` (`21` WM) | Clean LCM WM/GM split + explicit pairing; leukocortical borders, 3' QuantSeq. |
| **5** | **`GSE208747`** | **`Potentially independent`** | `15` WM Visium slides / `218` total GSMs *(pending bank audit)* | #1 spatial counterpart to `GSE279181`; requires primary-text NBB confirmation, donor crosswalk & chip audit. |
| **6** | **`GSE108000`** | `Confirmed independent` | `14–15` MS, `10` C / `40` | Cross-platform Agilent rim/perilesion corroboration; omits `LC` core. |
| **7** | **`GSE277435`** | `Confirmed independent` | `7` MS / `12` slides | Explicit `NBB` IDs + DMT history; tiny stage `N` (`1` CAL, `2` CI, `0` CTRL). |
| **8** | **`GSE301908`** (+`GSE284005`) | **`Potentially independent`** | `14` MS, `3` C / `17` *(pending bank audit)* | #1 non-UKMSTB snRNA-seq attribution candidate; requires `Table S1` NBB/PMID audit; `Thrupp` dropout. |
| **9** | **`GSE227781`** | `Confirmed independent` *(non-NBB!)* | `6` MS, `6` C / `30` (`18` WM/plaque) | **#1 independent non-European / non-NBB biobank** (US NIH/UCLA); unstaged plaque, `Thrupp` dropout. |
| **10** | **`GSE180759`** | `Confirmed independent` | `5` MS, `3` C / `20` | Confirmed `100%` NBB niche-resolved snRNA-seq; small `N`, `n = 2` core. |
| **11** | **`GSE179427`** | `Confirmed independent` | `41` MS (`NBB`), `26` C (`EBTB`) / `68` bulk WM | Unpaired intra-NBB `Lesion vs. NAWM` only; `MS vs. C` `100%` bank-confounded. |
| **12** | **`GSE281807`** | `Confirmed independent` | `~26–34` prefixes / `296` AOIs | `CD68+` myeloid-only rim corroboration (`P02`/`P03`/`P04`). |

---

## 7. Explicit Reasons for Rejecting Unsuitable & Non-Independent Candidates

| Category | Accessions | Primary Rejection Reason |
| :--- | :--- | :--- |
| **Existing project / sibling cohorts** | `GSE138614`, `GSE279181`, `GSE279180` | Discovery cohort, shared-biobank spatial cohort (`MS549`/`PDCO40`), and `GSE279183` SuperSeries sibling (`12` donors incl. `CO45`; internal attribution only). |
| **External UKMSTB reuse / donor overlap** | `GSE231587`, `GSE290554` (`GSE290450`/`52`), `GSE118257`, `PRJNA544731`, `PRJNA726991`, `EGAD00001009169`, `GSE52139`, `GSE26927` | Confirmed UKMSTB provenance and/or direct donor overlap — incl. **`9` unique project donors** in `GSE290554` (`Table 3.2B`), `CO25` in `GSE118257`, `MS403` in `GSE52139`, `MS197` in `GSE26927`. |
| **NAWM-only (zero focal lesions)** | `GSE126802` (`NBB`, female-only), `GSE214334` (unresolved bank, `N=3–4`/subtype) | Zero demyelinated focal WM lesions. |
| **Pre-lesional / single sorted cell-type** | `GSE234700` (microglia nodules vs. stroke), `GSE111972` (sorted microglia only) | Wrong biological unit/lesion state for replicating whole-WM focal plaque programs. |
| **Unstaged / tiny `N` / incompatible disease** | `GSE123496` (unstaged `5` vs. `5`), `GSE32915` (`3` fulminant acute FFPE), `GSE38010` (`n=7` unlinked samples) | Lacks focal lesion staging, donor linkage, chronic-PMS comparability, or donor representation. |
| **Metadata incomplete / unpublished** | `E-MTAB-17040` (BioStudies `2026-05-11` Stereo-seq) | Missing publication, donor counts, sample counts, and brain-bank provenance in top-level API record. |

---

## 8. What Remains Unknown & Requires Direct Inspection

1. **`GSE279972` remaining `BIO-014` gates** *(crosswalk & UKMSTB independence now resolved via `MOESM8_ESM.xlsx`)*:
   - Identify the exact **`4` samples excluded** between GEO (`109`) and `PMC13337515` Table 1 (`105`: `-2` `IL`, `-2` `RL`) and evaluate the **`9` `RQN < 3.0` samples**.
   - Verify whether `NEBNext Ultra II Directional` used **rRNA depletion or poly-A selection** in `41593_2026_2302_MOESM1_ESM.pdf` (Supplementary Methods).
   - Extract per-donor **clinical MS subtype** (`SPMS`/`PPMS`/`RRMS`) if reported in `MOESM1_ESM.pdf` / `MOESM3_ESM.xlsx`.
   - Note that anonymized IDs (`MS01`–`MS28`) **cannot** de-duplicate against other NBB studies without raw NBB registration numbers from authors.
2. **`GSE283092` explicit donor IDs & SRA mismatch**: Confirm the `40` inferred tuples against Chen et al. (2025) `Supplementary Table 1` (`awae414_supplementary_data.pdf`, inaccessible via PMC/Europe PMC), clarify **`55` SRA runs vs. `96` GEO GSMs**, and obtain raw NBB IDs before ever pairing with `GSE279972`.
3. **`GSE208747` & `GSE301908` primary-text provenance**: Verify NBB sole-source provenance, official PMID (`GSE301908`), exact donor IDs/subtypes, and Visium chip balance (`GSE208747`) from primary paper Methods & `Table S1`.
4. **`GSE108000` (`CA4`/`Inactive3` `66 F`), `GSE227781`, `GSE281807`**: Confirm `Table 1` donor uniqueness (`GSE108000`), MS subtypes (`GSE227781`), and exact unique donor count (`GSE281807`).
5. **Intra-NBB cross-study overlap matrix**: Required before combining any two NBB-sourced cohorts in meta-analysis.
6. **Search-coverage limitation**: ENA Portal wildcard query returned `0` hits due to Solr syntax strictness.

---

## 9. Exact Prerequisites & Recommended Next Action (`BIO-014`)

**`[Recommendation]` Proceed to `BIO-014` as a targeted, read-only metadata & QC-policy assessment of `GSE279972` (Rank 1) — NOT yet expression-data acquisition or DE execution:**

1. **Resolve the `4` remaining `GSE279972` gates before downloading `GSE279972_RAW.tar` (`43.4 MB`):** (a) read `MOESM1_ESM.pdf` Supplementary Methods for library chemistry (rRNA depletion vs. poly-A) and QC exclusion criteria (`109 → 105`), (b) define a pre-registered `RQN` sensitivity rule covering the `9` `RQN < 3.0` samples, (c) extract clinical MS subtypes if published, and (d) lock `Paired Focal Lesion vs. PLWM` (`26` donors) as the primary contrast (`Focal vs. NAWM` [`6` donors] exploratory bridge; `MS vs. CWM` secondary/age-confounded by `18.6 y`).
2. **Keep `GSE283092` (Rank 2) as UKMSTB-independent fallback / rRNA-depleted total-RNA complement**, strictly **disallowing** any claim that `GSE283092` and `GSE279972` independently replicate each other unless raw NBB donor IDs prove disjointness.
3. **Only after owner sign-off on `BIO-014`**, lock a **pre-registered single-pass external replication specification (`BIO-015`)** freezing `BIO-010`/`BIO-011` `P01`–`P09` programs, applicable bulk-only themes, and `BIO-009` directional hypotheses prior to inspecting external expression counts.
4. **Keep Phase 3 (Target Prioritisation) and Phase 4 (Drug Repurposing) strictly gated** until independent non-UKMSTB external replication completes.

---

*Verification boundary: Zero expression matrices, `.h5ad`/`.rds` files, FASTQs, or large archives were downloaded during `BIO-013` / `BIO-013.1` (only the `51 KB` metadata-only Excel `MOESM8_ESM.xlsx` was parsed in memory). No `BIO-009`–`BIO-012` files, frozen YAML specifications, raw manifests, research questions, statistical analysis plans, or roadmap/status documents were modified.*
