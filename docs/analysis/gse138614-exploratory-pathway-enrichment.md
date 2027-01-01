# BIO-010 — GSE138614 Exploratory Pathway Enrichment Analysis

- **Ticket**: `BIO-010`
- **Upstream Input**: `BIO-009` exploratory paired differential expression (`Focal_Lesion - NAWM`, `GSE138614`, `GRCh38.p13`, `n = 7` paired progressive MS donors)
- **Frozen Enrichment Specification**: [`docs/analysis/bio-010-enrichment-specification.yaml`](./bio-010-enrichment-specification.yaml) (`SHA-256: fadb5fa629ba4f8e08018bab01b2d69eef48acba60187fa7e17a27325582c90f`)
- **Governance Status**: `BIO-008.2` preprocessing YAML proposal remains **unactivated** (`bio008_2_yaml_activated: false`)
- **Gene-Set Database**: Broad Institute **MSigDB `2026.2.Hs`** (`Hallmark`, `Reactome`, `GO_BP`)
- **Provenance Run Manifest**: `data/interim/geo/GSE138614/bio-010/run_manifest.json` (`n_output_artifacts: 84` hashed + manifest = `85` files)

---

## 1. Executive Summary & Scientific Posture

This report documents exploratory biological pathway enrichment applied to the complete unthresholded ranked gene lists produced in `BIO-009` (`GSE138614_raw_counts_GRCh38.p13_NCBI.tsv.gz`, `Set_5a_combined_conservative_rrna90` primary cohort and nine pre-specified sensitivity/method scenarios).

Key empirical results (`Set_5a` primary universe = `29,054` tested NCBI Entrez genes, `fgseaMultilevel` ranked by signed `limma` moderated `t`-statistic):

1. **Primary Ranked Enrichment Counts (`BH FDR < 0.05`)**:
   - **MSigDB Hallmark (`50` retained sets)**: `27` pathways enriched (`24` upregulated `NES > 0`, `3` downregulated `NES < 0`), forming `27` distinct clusters (`Jaccard < 0.35`).
   - **MSigDB Reactome (`1,177` retained sets of `1,867`)**: `244` pathways enriched (`161` up, `83` down), compressing by `2.18×` into **`112` leading-edge redundancy clusters** (`Jaccard >= 0.35`), including a single `25`-pathway immune/complement/Fc-receptor cluster (`CL_001`).
   - **MSigDB GO:BP (`3,692` retained sets of `6,905`, secondary exploratory)**: `1,330` terms enriched (`1,083` up, `247` down), compressing by `2.97×` into **`448` redundancy clusters** (led by a `156`-term `CL_001` adaptive immune cluster).
2. **Cross-Scenario Robustness & Sensitivity Discrimination**:
   - Core upregulated programs — interferon gamma/alpha signaling, TNF-alpha/NF-kappaB, allograft/antigen presentation, complement cascade, extracellular matrix/EMT, interleukin signaling, and neutrophil degranulation — alongside core downregulated pre-mRNA splicing/processing, oxidative phosphorylation/electron transport, cholesterol biosynthesis, and neuronal ensheathment (`ERBB3`, `MBP`, `CNP`) remained **`statistically_significant_across_scenarios`** across `Set_5b` (`rRNA <= 50%`), `Set_5a_equal_sample_weighted`, `Set_5a_edgeR_QLF`, `Set_5a_excl_RL`, and `Set_5a_AL_CA_only` (`10/10` or `9/10` scenarios `FDR < 0.05`).
   - Conversely, `4 / 27` Hallmark sets (`HALLMARK_MITOTIC_SPINDLE`, `APICAL_JUNCTION`, `MYC_TARGETS_V1`, `ADIPOGENESIS`) and `62 / 244` Reactome sets (`SREBP/SREBF` cholesterol regulation, `CD28`/`TCR` co-stimulation subsets) were **`sensitive_to_sample_governance`**, weakening or reversing sign when `Set_5b` (`4` samples removed) or flagged identity/triplicate samples (`Set_1`, `Set_4`) were altered (`MITOTIC_SPINDLE` flips from `-1.473` in `Set_5a` to `+1.046`, `q = 0.387` in `Set_5b`).
3. **Ranked `fgsea` vs Secondary Directional ORA**:
   - Thresholded directional hypergeometric ORA (`BH FDR < 0.05` vs tested `29,054` background) agreed strongly on upregulated Reactome (`163` Up ORA sets; `124` shared with `fgsea`), yet detected only `15` downregulated Reactome sets (`4` Down in Hallmark) — dropping to **`0` Down pathways** in both Hallmark and Reactome under `FDR < 0.05 & |log2FC| >= 1.0`. Ranked `fgseaMultilevel` captures coherent moderate downregulation (`log2FC ≈ -0.3` to `-1.1`) in RNA splicing, respiratory electron transport, and sterol biosynthesis missed by hard thresholding.

> **Explicit Epistemic Guardrails**:
> - **Exploratory only**: Derived from `n = 7` paired progressive MS donors (`df = 6`) from a single UK MS Society Tissue Bank bulk total RNA-seq cohort (`GSE138614`).
> - **Not cell-intrinsic, causal, or actionable**: Enriched pathways reflect composite bulk white-matter shifts — especially myelin/oligodendrocyte depletion vs immune/B-cell/macrophage infiltration, vascular/ECM remodeling, and reactive gliosis — rather than cell-autonomous signaling activation, mechanistic proof, drug-target validation, or clinical efficacy.

---

## 2. Frozen Specification & Upstream Input Provenance

All `59` hashed outputs from `BIO-009` (`run_manifest.json` SHA-256 `50f686e8...08801`), `bio-009-analysis-specification.yaml` (`f6bb2b31...52fa5`), `gse138614-exploratory-de-analysis.md` (`8a9c014e...9ec3`), and all `5` immutable `GSE138614` raw source files verified `5/5 PASS` prior to `BIO-010` execution.

The frozen enrichment specification ([`bio-010-enrichment-specification.yaml`](./bio-010-enrichment-specification.yaml)) separates parameter origins:
- `Literature-supported`: Complete ranked list ordered by signed `limma` moderated `t`-statistic (`test_stat`; signed LR/z-equivalent statistic for `edgeR` QLF), `fgsea::fgseaMultilevel` (`scoreType = "std"`, `gseaParam = 1`), scenario-specific `filterByExpr` tested background (`29,054` genes in `Set_5a`), and within-collection Benjamini–Hochberg (`BH`) FDR.
- `Database-defined`: Broad Institute MSigDB **`2026.2.Hs`** (`CC BY 4.0`, `https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp`), primary keyed on NCBI Entrez `GeneID`.
- `Project-selected`: Gene-set size window `15–500` after universe intersection; deterministic secondary tie-breaker `order(-test_stat, as.integer(gene_id))`; multilevel precision `eps = 1e-50`, `nPermSimple = 1000` (documented `fgsea 1.38.0` package default, standardized uniformly across all 30 runs after initial `10000` benchmark exceeded single-run budget on `GO:BP`), `nproc = 1`, fixed `seed = 20260401` executed per independent scenario; secondary directional ORA (`BH FDR < 0.05` and strict `FDR < 0.05 & |log2FC| >= 1.0`).
- `Exploratory heuristic`: Five-tier cross-scenario pathway stability classifier and leading-edge `Jaccard >= 0.35` redundancy clustering.

---

## 3. Gene-Set Database Versions, Acquisition & Hashes

All six official Broad Institute MSigDB `2026.2.Hs` GMT files were streamed via HTTPS into gitignored `data/external/genesets/msigdb/2026.2.Hs/` with validated `200 OK` responses and parsed GMT integrity (`geneset_provenance_manifest.json`). Note: Broad MSigDB HTTPS directories do not publish standalone checksum files, so SHA-256 digests were computed locally upon verified download (`published_source_checksum: null`).

| Collection (`Tier`) | Filename | ID Format | Raw Sets | Unique IDs | Bytes | Local SHA-256 (`2026.2.Hs`) |
|---|---|---|---:|---:|---:|---|
| `Hallmark` (`Primary`) | `h.all.v2026.2.Hs.entrez.gmt` | `NCBI Entrez` | `50` | `4,384` | `43,213` | `a26578a72aed3171fffce4d2cda8672c41783f4deb7a3743f16b3f5af82b355e` |
| `Hallmark` (`Audit only`) | `h.all.v2026.2.Hs.symbols.gmt` | `HGNC Symbol` | `50` | `4,384` | `48,694` | `56bba1300555fb6302844fc8cdca63406eb50fa1a2472ec86468747efb3fb89b` |
| `Reactome` (`Primary`) | `c2.cp.reactome.v2026.2.Hs.entrez.gmt` | `NCBI Entrez` | `1,867` | `11,490` | `841,491` | `b3e7c7326e2baada10c4fd9c2ba5b4e703c9a975a9159673844fc20b510a0ed4` |
| `Reactome` (`Audit only`) | `c2.cp.reactome.v2026.2.Hs.symbols.gmt` | `HGNC Symbol` | `1,867` | `11,490` | `921,406` | `a54f00e2016a90dfbfb33569ee45fed81633eaa2cac6da36be10ac4c3c106708` |
| `GO_BP` (`Secondary`) | `c5.go.bp.v2026.2.Hs.entrez.gmt` | `NCBI Entrez` | `6,905` | `17,376` | `3,910,757` | `490f05d3e2d3a0c9a9d1b80c57fddfd449878eaec356c42312240ac908f85948` |
| `GO_BP` (`Audit only`) | `c5.go.bp.v2026.2.Hs.symbols.gmt` | `HGNC Symbol` | `6,905` | `17,376` | `4,225,989` | `c52dedc2e3aa722406a2a0829b29e11d22deb962714a90b763a0f8cc45c17c9e` |

---

## 4. Identifier Mapping, Tie Handling & Exact Gene Universes

### Primary `Set_5a` Identifier & Tie Audit (`identifier_audit.json`)

- **Key uniqueness**: `29,054` tested rows → `29,054` unique positive integer NCBI `gene_id` keys (`0` nulls, `0` duplicates), `29,054` unique non-null HGNC `symbol` strings (`0` duplicated symbols, `0` nulls), and `22,505` non-null Ensembl IDs (`6,549` without Ensembl IDs, confirming why `NCBI Entrez GeneID` is strictly superior as primary key without silently dropping or colliding aliases).
- **Deterministic tie handling**: `Set_5a` contains **`2` exact `test_stat` ties** (`0.01%` of the list: `[MTPN (136319), LUZP6 (767558)]` at `test_stat = 5.0880867` and `[MFRP (83552), C1QTNF5 (114902)]` at `test_stat = 1.8359590`, well-known bicistronic/overlapping loci sharing NCBI counts/statistics). Across sensitivity scenarios, `Set_1` / `Set_2a` / `Set_2b` carry `4` ties and `Set_3` / `Set_4` carry `3` ties. Before `fgseaMultilevel`, rows were sorted deterministically by `(-test_stat, as.integer(gene_id))`; `fgsea`'s expected tie warning (`"There are ties in the preranked stats (0.01% of the list)..."`) was logged verbatim across all runs, and bit-for-bit reproducibility (`Set_5a × Hallmark`) passed (`identical_across_seeded_runs: true`).

### Universe Coverage & Size Filtering (`Set_5a`, `29,054` Entrez Background)

| Collection | Tested Genes | Mapped in Raw GMT | Outside Raw GMT | Retained Sets (`15–500`) | Dropped `< 15` | Dropped `> 500` | Genes in Retained Sets | GMT IDs Outside Tested Universe | Symbol GMT Retained Sets (Delta) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `Hallmark` | `29,054` | `4,246` | `24,808` | **`50` / `50`** | `0` | `0` | `4,246` | `138` | `50` (`0`) |
| `Reactome` | `29,054` | `10,483` | `18,571` | **`1,177` / `1,867`** | `670` | `20` | `10,082` | `1,007` | `1,175` (`+2` in Entrez) |
| `GO_BP` | `29,054` | `15,470` | `13,584` | **`3,692` / `6,905`** | `3,012` | `201` | `14,382` | `1,906` | `3,683` (`+9` in Entrez) |

Exact tested universes across all `10` BIO-009 scenarios (each passed natively to `fgsea`):
`Set_5a` = `29,054`; `Set_5b` = `29,117`; `Set_1` = `29,747`; `Set_2a` = `29,719`; `Set_3` = `29,485`; `Set_4` = `29,566`; `Set_5a_equal_sample_weighted` = `29,054`; `Set_5a_edgeR_QLF` = `29,054`; `Set_5a_excl_RL` = `29,069`; `Set_5a_AL_CA_only` = `28,984`.

---

## 5. Primary Ranked Enrichment Results (`Set_5a`, `fgseaMultilevel`)

### A. MSigDB Hallmark (`50` Tested Sets; `27` `BH FDR < 0.05` → `24` Up, `3` Down; `27` Redundancy Clusters)

Top upregulated & all downregulated Hallmark sets in `Set_5a` (complete 50-set table in `fgsea_results/Set_5a_combined_conservative_rrna90__Hallmark_fgsea.csv`):

| Hallmark Pathway | Size | `Set 5a` NES (`BH FDR`) | `Set 5b` NES (`FDR`) | `Eq-Wt` `FDR` | `AL+CA` NES | `ORA` `FDR` | Stability Tier (`Sig/10`) | `LE` (`Frac`) & Top-3 `|t|` Share | Top-3 Leading-Edge Genes (`t`) |
|---|---:|---|---|---|---|---|---|---|---|---|
| `ALLOGRAFT_REJECTION` | 193 | `+2.866` (`1.13e-29`) | `+2.772` (`9.2e-27`) | `1.5e-26` | `+2.860` | `5.00e-27` | `sig_across` (`10/10`) | `113` (`0.59`), `0.054` | `HLA-DQA1(+10.06)`, `CTSS(+8.26)`, `GBP2(+8.15)` |
| `INTERFERON_GAMMA_RESPONSE` | 198 | `+2.703` (`1.55e-24`) | `+2.664` (`2.2e-23`) | `8.0e-25` | `+2.787` | `4.88e-30` | `sig_across` (`10/10`) | `105` (`0.53`), `0.058` | `HLA-DQA1(+10.06)`, `C1S(+8.37)`, `C1R(+8.18)` |
| `TNFA_SIGNALING_VIA_NFKB` | 197 | `+2.530` (`5.09e-19`) | `+2.388` (`2.0e-15`) | `2.4e-17` | `+2.621` | `1.44e-13` | `sig_across` (`10/10`) | `110` (`0.56`), `0.062` | `OLR1(+9.80)`, `KYNU(+7.67)`, `B4GALT1(+7.47)` |
| `EPITHELIAL_MESENCHYMAL_TRANSITION` | 196 | `+2.482` (`1.61e-17`) | `+2.280` (`5.5e-13`) | `2.0e-15` | `+2.572` | `8.43e-23` | `sig_across` (`10/10`) | `91` (`0.46`), `0.065` | `NOTCH2(+10.05)`, `CRLF1(+9.70)`, `MFAP5(+9.34)` |
| `COMPLEMENT` | 193 | `+2.364` (`1.78e-14`) | `+2.306` (`1.7e-13`) | `1.2e-13` | `+2.340` | `1.05e-15` | `sig_across` (`10/10`) | `70` (`0.36`), `0.079` | `OLR1(+9.80)`, `LTF(+8.72)`, `C1S(+8.37)` |
| `INFLAMMATORY_RESPONSE` | 197 | `+2.338` (`2.25e-14`) | `+2.191` (`2.0e-11`) | `5.0e-13` | `+2.362` | `4.60e-17` | `sig_across` (`10/10`) | `107` (`0.54`), `0.065` | `OLR1(+9.80)`, `MSR1(+9.22)`, `CD48(+8.64)` |
| `INTERFERON_ALPHA_RESPONSE` | 97 | `+2.315` (`1.35e-09`) | `+2.197` (`3.1e-08`) | `7.2e-09` | `+2.275` | `2.29e-16` | `sig_across` (`10/10`) | `48` (`0.49`), `0.110` | `C1S(+8.37)`, `GBP2(+8.15)`, `GMPR(+7.68)` |
| `KRAS_SIGNALING_UP` | 193 | `+2.055` (`7.55e-09`) | `+2.055` (`1.1e-08`) | `6.4e-09` | `+2.088` | `1.74e-14` | `sig_across` (`10/10`) | `90` (`0.47`), `0.068` | `MAFB(+8.83)`, `CTSS(+8.26)`, `IL33(+8.18)` |
| `APOPTOSIS` | 161 | `+2.104` (`1.29e-08`) | `+1.914` (`2.7e-06`) | `1.4e-07` | `+2.139` | `1.62e-10` | `sig_across` (`10/10`) | `70` (`0.43`), `0.089` | `ANXA1(+8.75)`, `MMP2(+8.60)`, `TGFBR3(+8.37)` |
| `IL2_STAT5_SIGNALING` | 197 | `+1.990` (`3.62e-08`) | `+1.855` (`2.7e-06`) | `4.4e-07` | `+2.001` | `3.94e-14` | `sig_across` (`10/10`) | `90` (`0.46`), `0.073` | `CD48(+8.64)`, `CDCP1(+8.55)`, `TLR7(+8.33)` |
| `OXIDATIVE_PHOSPHORYLATION` *(Down)* | 200 | `-1.709` (`7.68e-05`) | `-2.181` (`8.9e-10`) | `7.1e-02` | `-1.304` | `9.89e-01` | `sig_across` (`9/10`) | `91` (`0.46`), `0.093` | `ATP1B1(-5.47)`, `NDUFV1(-5.12)`, `NDUFS2(-4.78)` |
| `MITOTIC_SPINDLE` *(Down)* | 199 | `-1.473` (`3.81e-03`) | **`+1.046` (`3.9e-01`)** | `3.7e-02` | `-1.467` | `4.39e-06` | **`governance_sens`** (`6/10`) | `69` (`0.35`), `0.086` | `ARHGEF2(-7.07)`, `BIN1(-6.71)`, `SUN2(-5.56)` |
| `MYC_TARGETS_V1` *(Down)* | 200 | `-1.391` (`1.71e-02`) | `-1.393` (`1.5e-02`) | `9.1e-01` | `-1.338` | `1.00e+00` | **`governance_sens`** (`7/10`) | — | — |

### B. MSigDB Reactome (`1,177` Tested Sets; `244` `BH FDR < 0.05` → `161` Up, `83` Down; `112` Clusters)

Top `10` upregulated and `10` downregulated Reactome pathways in `Set_5a`:

| Reactome Pathway (Short Name) | Dir | Clust | Size | `Set 5a` NES (`BH FDR`) | `Set 5b` NES (`FDR`) | `Set 1` NES (`FDR`) | `AL+CA` NES | Stability (`Sig/10`) | `LE` (`Frac`), Top-3 Share & Leading Genes |
|---|---|---|---|---|---|---|---|---|---|
| `IMMUNOREGULATORY_INTERACTIONS_LYMPHOID_NON_LYMPHOID` | Up | `CL_001` | 172 | `+2.907` (`1.93e-30`) | `+2.857` (`1.3e-25`) | `+2.751` (`1.2e-25`) | `+2.923` | `sig_across` (`10/10`) | `117` (`0.68`), `0.053` [`COL1A1`, `IGHV3-53`, `IGKV3-11`] |
| `COMPLEMENT_CASCADE` | Up | `CL_001` | 104 | `+2.852` (`2.46e-21`) | `+2.790` (`8.9e-18`) | `+2.701` (`3.9e-19`) | `+2.854` | `sig_across` (`10/10`) | `67` (`0.64`), `0.082` [`IGHV3-53`, `C1S`, `IGKV3-11`] |
| `INITIAL_TRIGGERING_OF_COMPLEMENT` | Up | `CL_001` | 77 | `+2.921` (`9.26e-21`) | `+2.833` (`1.6e-17`) | `+2.778` (`7.0e-21`) | `+2.881` | `sig_across` (`10/10`) | `57` (`0.74`), `0.100` [`IGHV3-53`, `C1S`, `IGKV3-11`] |
| `FCERI_MEDIATED_CA_2_MOBILIZATION` | Up | `CL_001` | 84 | `+2.848` (`4.96e-20`) | `+2.764` (`1.4e-16`) | `+2.669` (`3.8e-17`) | `+2.904` | `sig_across` (`10/10`) | `61` (`0.73`), `0.096` [`IGHV3-53`, `IGKV3-11`, `IGLC2`] |
| `CREATION_OF_C4_AND_C2_ACTIVATORS` | Up | `CL_001` | 69 | `+2.884` (`1.13e-19`) | `+2.803` (`1.4e-16`) | `+2.737` (`1.6e-18`) | `+2.872` | `sig_across` (`10/10`) | `52` (`0.75`), `0.112` [`IGHV3-53`, `C1S`, `IGKV3-11`] |
| `FCGR_ACTIVATION` | Up | `CL_001` | 68 | `+2.886` (`1.71e-19`) | `+2.790` (`3.2e-16`) | `+2.765` (`1.3e-18`) | `+2.896` | `sig_across` (`10/10`) | `55` (`0.81`), `0.105` [`IGHV3-53`, `IGKV3-11`, `IGLC2`] |
| `SIGNALING_BY_INTERLEUKINS` | Up | `CL_002` | 431 | `+2.239` (`2.39e-19`) | `+2.010` (`8.8e-12`) | `+2.057` (`1.2e-15`) | `+2.262` | `sig_across` (`10/10`) | `160` (`0.37`), `0.042` [`CRLF1`, `ANXA1`, `MMP2`] |
| `CELL_SURFACE_INTERACTIONS_AT_THE_VASCULAR_WALL` | Up | `CL_001` | 186 | `+2.567` (`2.39e-19`) | `+2.511` (`1.4e-16`) | `+2.429` (`5.0e-17`) | `+2.689` | `sig_across` (`10/10`) | `99` (`0.53`), `0.062` [`OLR1`, `COL1A1`, `CD84`] |
| `BINDING_AND_UPTAKE_OF_LIGANDS_BY_SCAVENGER_RECEPTORS` | Up | `CL_001` | 99 | `+2.775` (`1.07e-18`) | `+2.767` (`5.8e-17`) | `+2.648` (`2.6e-18`) | `+2.865` | `sig_across` (`10/10`) | `63` (`0.64`), `0.099` [`MSR1`, `COL1A1`, `IGHV3-53`] |
| `NEUTROPHIL_DEGRANULATION` | Up | `CL_003` | 457 | `+2.145` (`4.78e-17`) | `+1.909` (`2.1e-10`) | `+1.842` (`3.3e-10`) | `+2.107` | `sig_across` (`10/10`) | `176` (`0.39`), `0.040` [`OLR1`, `RAP2B`, `HPSE`] |
| `PROCESSING_OF_CAPPED_INTRON_CONTAINING_PRE_MRNA` | Down | `CL_004` | 293 | `-2.270` (`2.74e-14`) | `-2.016` (`1.8e-09`) | `-1.647` (`1.2e-04`) | `-2.520` | `sig_across` (`10/10`) | `139` (`0.47`), `0.051` [`PRPF6`, `CSTF2T`, `PUF60`] |
| `MRNA_SPLICING` | Down | `CL_004` | 212 | `-2.361` (`5.81e-13`) | `-2.158` (`5.7e-09`) | `-1.726` (`1.0e-04`) | `-2.576` | `sig_across` (`10/10`) | `100` (`0.47`), `0.067` [`PRPF6`, `PUF60`, `SNRNP70`] |
| `MRNA_3_END_PROCESSING` | Down | `CL_004` | 151 | `-2.318` (`7.16e-10`) | `-2.148` (`1.6e-07`) | `-1.741` (`2.3e-04`) | `-2.492` | `sig_across` (`10/10`) | `85` (`0.56`), `0.082` [`CSTF2T`, `PUF60`, `SNRNP70`] |
| `MRNA_POLYADENYLATION` | Down | `CL_004` | 127 | `-2.271` (`2.23e-08`) | `-2.151` (`7.5e-07`) | `-1.673` (`2.0e-03`) | `-2.419` | `sig_across` (`10/10`) | `75` (`0.59`), `0.096` [`CSTF2T`, `PUF60`, `SNRNP70`] |
| `AEROBIC_RESPIRATION_AND_RESPIRATORY_ELECTRON_TRANSPORT` | Down | `CL_014` | 259 | `-1.796` (`3.72e-06`) | `-2.192` (`8.0e-11`) | `-2.286` (`2.5e-13`) | `-1.593` | `sig_across` (`10/10`) | `108` (`0.42`), `0.067` [`NDUFV1`, `NDUFS2`, `SDHA`] |
| `RESPIRATORY_ELECTRON_TRANSPORT` | Down | `CL_014` | 159 | `-1.936` (`1.32e-05`) | `-2.383` (`1.1e-10`) | `-2.404` (`2.5e-11`) | `-1.760` | `sig_across` (`10/10`) | `74` (`0.47`), `0.101` [`NDUFV1`, `NDUFS2`, `SDHA`] |
| `ACTIVATION_OF_GENE_EXPRESSION_BY_SREBF_SREBP` | Down | `CL_018` | 42 | `-2.218` (`3.83e-05`) | `-2.232` (`5.6e-05`) | **`-1.514` (`6.7e-02`)** | `-2.025` | **`governance_sens`** (`7/10`) | `19` (`0.45`), **`0.266`** [`SCD`, `TM7SF2`, `ACACA`] |
| `CHOLESTEROL_BIOSYNTHESIS` | Down | `CL_018` | 27 | `-2.326` (`8.08e-05`) | `-2.258` (`2.6e-04`) | `-1.782` (`2.3e-02`) | `-2.288` | `sig_across` (`10/10`) | `18` (`0.67`), **`0.278`** [`TM7SF2`, `DHCR24`, `CYP51A1`] |
| `AUTOPHAGY` | Down | `CL_023` | 157 | `-1.802` (`1.63e-04`) | `-1.925` (`2.1e-05`) | `-1.903` (`3.6e-05`) | `-1.678` | `sig_across` (`10/10`) | `55` (`0.35`), `0.123` [`TUBB4A`, `MVB12B`, `CFTR`] |
| `REGULATION_OF_CHOLESTEROL_BIOSYNTHESIS_BY_SREBP_SREBF` | Down | `CL_018` | 55 | `-2.089` (`2.52e-04`) | `-2.077` (`1.1e-03`) | **`-1.294` (`2.3e-01`)** | `-1.881` | **`governance_sens`** (`7/10`) | `22` (`0.40`), **`0.236`** [`SCD`, `TM7SF2`, `ACACA`] |

### C. MSigDB GO:BP Secondary Collection (`3,692` Tested Sets; `1,330` `FDR < 0.05` → `1,083` Up, `247` Down; `448` Clusters)

Top non-redundant biological themes mirror Reactome & Hallmark:
- **Upregulated GO:BP**: `GOBP_ADAPTIVE_IMMUNE_RESPONSE` (`NES = +2.714`, `q = 1.03e-36`, `10/10`, `192` LE genes, `top3_share = 0.032` [`ANXA1`, `IGHV3-53`, `MR1`]; anchors `156`-term `CL_001`), `GOBP_LEUKOCYTE_MEDIATED_IMMUNITY` (`+2.661`, `q = 7.49e-33`), `GOBP_POSITIVE_REGULATION_OF_CYTOKINE_PRODUCTION` (`+2.539`, `q = 2.21e-32`), `GOBP_T_CELL_ACTIVATION` (`+2.493`, `q = 3.31e-32`), `GOBP_RESPONSE_TO_BACTERIUM` (`+2.411`, `q = 6.93e-28`), and `GOBP_LEUKOCYTE_MIGRATION` (`+2.398`, `40`-term `CL_006`). Note also `GOBP_CILIUM_MOVEMENT` (`fig04` right panel, representative cluster leader) driven by ciliary/ependymal/motility transcripts in sampled lesions/ventricle-adjacent blocks.
- **Downregulated GO:BP**: `GOBP_RIBONUCLEOPROTEIN_COMPLEX_BIOGENESIS` (`NES = -2.128`, `q = 1.67e-15`, `10/10`), `GOBP_RNA_SPLICING_VIA_TRANSESTERIFICATION_REACTIONS` (`-2.124`, `q = 3.90e-12`), `GOBP_MICROTUBULE_POLYMERIZATION_OR_DEPOLYMERIZATION` (`-2.258`, `q = 2.36e-08`, `NDE1`/`TUBB4A`/`CNP`), and **`GOBP_ENSHEATHMENT_OF_NEURONS`** (`-2.263`, `q = 4.26e-08`, `10/10`, `40` LE genes, `ERBB3(-8.93)`, `MBP(-8.92)`, `CNP(-8.23)`, `ORA q = 1.07e-12`).

---

## 6. Secondary Directional ORA & Comparison with Ranked `fgsea`

Hypergeometric ORA (`M = 29,054` tested genes) was run separately on `Set_5a` `BH FDR < 0.05` (`Up = 2,482`, `Down = 1,642`) and on strict effect-filtered `BH FDR < 0.05 & |log2FC| >= 1.0`:

| Collection | `fgsea` `FDR<0.05` | ORA `FDR<0.05` (Up / Down) | Shared (`Both`) | `fgsea` Only | ORA Only | Strict ORA `\|log2FC\|>=1` (Up / Down) |
|---|---:|---|---:|---:|---:|---|
| `Hallmark` | `27` | `33` distinct (`31` Up / `4` Down; `2` both) | `25` | `2` | `8` | `14` Up / **`0` Down** |
| `Reactome` | `244` | `170` distinct (`163` Up / `15` Down; `8` both) | `124` | `120` | `46` | `52` Up / **`0` Down** |
| `GO_BP` | `1,330` | `1,289` distinct (`1,174` Up / `162` Down; `47` both) | `1,001` | `329` | `288` | `323` Up / **`6` Down** |

*(Two Hallmark, eight Reactome, and 47 GO:BP sets reached `FDR < 0.05` in both `Up` and `Down` ORA lists simultaneously—e.g. mixed-direction cytokine/receptor pathways containing both strongly elevated and moderately suppressed paralogs.)*

![fgsea vs directional ORA and leading-edge redundancy compression](../../data/interim/geo/GSE138614/bio-010/figures/fig03_fgsea_vs_ora_and_redundancy.png)

Why ranked `fgsea` and thresholded ORA diverge (visible sharply in `fig03` left panel):
- **Thresholding sensitivity in Downregulated pathways**: Major downregulated pathways (`REACTOME_MRNA_SPLICING`, `REACTOME_AEROBIC_RESPIRATION_AND_RESPIRATORY_ELECTRON_TRANSPORT`, `HALLMARK_OXIDATIVE_PHOSPHORYLATION`, `GOBP_RIBONUCLEOPROTEIN_COMPLEX_BIOGENESIS`) consist of tens to hundreds of co-directional genes with moderate effect sizes (`log2FC ≈ -0.3` to `-0.9`) across `7` donors — many fall just shy of `BH FDR < 0.05` at gene level or fail `|log2FC| >= 1.0`, so ORA yields `q = 0.89–1.00` (`0` Down Hallmark/Reactome pathways at `|log2FC| >= 1.0`), whereas `fgseaMultilevel` aggregates their coherent negative ranks (`q = 10^-5` to `10^-14`). Conversely, `REACTOME_RHOQ_GTPASE_CYCLE` (`ORA Down q = 4.42e-3`) and `REACTOME_PROTEIN_PROTEIN_INTERACTIONS_AT_SYNAPSES` (`ORA Down q = 4.42e-3`) pass hard-threshold ORA via smaller `14–17`-gene subsets.
- ORA is **not** independent confirmation of `fgsea` because both operate on the same `Set_5a` differential expression table.

---

## 7. Cross-Scenario Pathway Stability & Governance Sensitivity

![MSigDB Hallmark NES heatmap across all 10 BIO-009 scenarios](../../data/interim/geo/GSE138614/bio-010/figures/fig01_hallmark_sensitivity_heatmap.png)

![Reactome top upregulated and downregulated pathways colored by stability tier](../../data/interim/geo/GSE138614/bio-010/figures/fig02_reactome_top_pathways_and_stability.png)

![Reactome Set 5b & AL+CA pooling comparison and secondary GO:BP cluster leaders](../../data/interim/geo/GSE138614/bio-010/figures/fig04_stage_pooling_and_gobp_summary.png)

### Stability Tier Counts Across Primary `Set_5a` `BH FDR < 0.05` Pathways

| Collection | `statistically_significant_across_scenarios` | `directionally_consistent` | `sensitive_to_sample_governance` | `primary_only` | `not_reproducible` |
|---|---:|---:|---:|---:|---:|
| `Hallmark` (`27`) | **`21`** | `2` | **`4`** | `0` | `0` |
| `Reactome` (`244`) | **`164`** | `18` | **`62`** | `0` | `0` |
| `GO_BP` (`1,330`) | **`842`** | `115` | **`373`** | `0` | `0` |

Key cross-scenario insights (`fig01`, `fig02`, `fig04`):
1. **Flagged-sample distortion (`Set_1`, `Set_4`)**: Retaining `MS1_Sample_76` (`r = 0.998` triplicate) and identity-discordant samples (`Set_1`) systematically depresses `NES` and erases significance across `SREBF/SREBP` cholesterol-regulation sets (`REACTOME_ACTIVATION_OF_GENE_EXPRESSION_BY_SREBF_SREBP`: `Set_5a q = 3.83e-5` → `Set_1 q = 0.0669`; `REGULATION_OF_CHOLESTEROL_BIOSYNTHESIS_BY_SREBP_SREBF`: `q = 2.52e-4` → `0.2270`), `CD28`/`TCR` co-stimulation subsets (`q = 1.83e-4` → `0.299`), and `MYC_TARGETS_V1` (`q = 0.0171` → `0.175`), directly parallel to single-gene distortion observed in `BIO-009`.
2. **Strict `rRNA <= 50%` (`Set_5b`) sensitivity**: Because `Set_5b` removes `4` focal lesion samples (`MS1_Sample_74`, `MS4_Sample_90`, `MS9_Sample_93`, `MS6_Sample_97`), leaving `MS1` with `1` focal sample, borderline Hallmark sets (`MITOTIC_SPINDLE` flips `-1.473 -> +1.046`, `APICAL_JUNCTION` `+1.406 -> +1.098`, `ADIPOGENESIS` `+1.337 -> +1.116`) lose significance, whereas `OXIDATIVE_PHOSPHORYLATION` (`-1.709 -> -2.181`) and `RESPIRATORY_ELECTRON_TRANSPORT` (`-1.936 -> -2.383`) actually strengthen slightly (`q = 1.1e-10`).
3. **Equal-sample weighting (`Set_5a_EW`) & `edgeR` QLF (`Set_5a_QLF`)**: All `24` upregulated Hallmark sets and `164` core Reactome sets stay highly significant under `edgeR` QLF (`28` Hallmark, `241` Reactome) and equal-sample weighting (`22` Hallmark, `167` Reactome), while `OXIDATIVE_PHOSPHORYLATION` weakens to `EW q = 0.071` and `MYC_TARGETS_V1` collapses to `EW q = 0.91`.
4. **Stage-pooling (`Set_5a_excl_RL` & `Set_5a_AL_CA_only`)**: Excluding `RL` (`2` samples) leaves enrichment virtually identical (`26` Hallmark, `243` Reactome). Restricting to `AL + CA` (`6` donors, excluding `IL`-only `MS9`) sharpens inflammatory/splicing enrichment (`30` Hallmark, `229` Reactome; `MRNA_SPLICING` `-2.361 -> -2.576`) while weakening `OXIDATIVE_PHOSPHORYLATION` (`-1.709 -> -1.304`, `q = 0.027`) (`fig04` left panel).

---

## 8. Redundancy, Leading-Edge Concentration & Biological Interpretation

### Redundancy & Leading-Edge Gene Structure (`fig03`, `pathway_redundancy_clusters.json`, `leading_edge_genes_set5a.csv`)

- **Do not over-count overlapping gene sets**: Although `244` Reactome and `1,330` `GO:BP` pathways pass `BH FDR < 0.05`, leading-edge overlap (`Jaccard >= 0.35`) reduces them to **`112` Reactome clusters** and **`448` `GO:BP` clusters**. In particular, Reactome **`CL_001`** groups `25` pathways sharing immunoglobulin variable/constant (`IGHV3-53`, `IGKV3-11`, `IGLC2`), classical complement (`C1S`, `C1R`), and vascular/scavenger (`COL1A1`, `OLR1`, `MSR1`, `CD84`) genes (`386` union leading-edge genes)—meaning pathway labels like `LEISHMANIA_PARASITE_INFECTION` (`REACTOME`) or `RESPONSE_TO_BACTERIUM` (`GO:BP`) reflect host immunoglobulin/Fc/phagocyte gene overlap in MS lesions, **not** pathogen presence.
- **Broad multi-gene programs vs compact gene subsets**:
  - Broad diffuse programs (`top3_abs_t_concentration = 0.032–0.082` across `67–192` LE genes): antigen presentation/allograft (`HLA-DQA1`, `CTSS`, `GBP2`), interferon response (`C1S`, `C1R`), NF-kappaB/inflammatory response (`OLR1`, `MSR1`, `CD48`), `ECM`/vascular (`NOTCH2`, `CRLF1`, `MFAP5`, `COL1A1`, `MMP2`), neutrophil degranulation, and pre-mRNA splicing (`PRPF6`, `PUF60`, `CSTF2T`, `SNRNP70`).
  - Compact/higher-concentration subsets (`top3_abs_t_concentration = 0.217–0.278`): cholesterol/sterol biosynthesis (`18` LE genes; `TM7SF2`, `DHCR24`, `CYP51A1`, `SCD`, `ACACA`) and centrosome/microtubule sets (`NDE1`, `TUBB4A` carry >21% of `|t|` sum across `RECRUITMENT_OF_NUMA_TO_MITOTIC_CENTROSOMES`).

### Plain-Language Biological Interpretation & Alternative Explanations

1. **Upregulated Immune, Immunoglobulin, Vascular & Extracellular Matrix Signatures**: Relative to paired `NAWM`, pooled focal MS lesions exhibit markedly higher transcript levels for antigen presentation (`HLA-DQA1`, `HLA-DPB1`), immunoglobulin-domain and B-cell/plasma transcripts (`IGHV3-53`, `IGKV3-11`, `IGLC2`), classical complement (`C1S`, `C1R`), scavenger/myeloid receptors (`OLR1`, `MSR1`, `CD48`), cytokine/interferon signaling, and fibrotic/vascular matrix genes (`COL1A1`, `MMP2`, `MFAP5`).
2. **Downregulated Oligodendrocyte/Myelin-Associated Lipid, Cytoskeletal, RNA-Splicing & Mitochondrial Signatures**: Focal lesions show coordinated negative `NES` across `GOBP_ENSHEATHMENT_OF_NEURONS` (`ERBB3`, `MBP`, `CNP`), `REACTOME_CHOLESTEROL_BIOSYNTHESIS` (`TM7SF2`, `DHCR24`, `SCD`), microtubule assembly (`TUBB4A`, `NDE1`), mitochondrial electron transport (`NDUFV1`, `NDUFS2`, `SDHA`), and spliceosomal pre-mRNA processing (`PRPF6`, `PUF60`, `CSTF2T`).
3. **Mandatory Alternative Explanations (Bulk Composition Confounding)**:
   - **Cellular-abundance shifts vs intracellular regulation**: In bulk total RNA-seq homogenates, demyelination and oligodendrocyte loss physically decrease oligodendrocyte RNA fraction (lowering `MBP`, `CNP`, cholesterol-synthesis, and oligodendrocyte-abundant cytoskeletal/splicing mRNAs per unit bulk library), while peripheral/perivascular leukocyte infiltration, plasma cells, activated microglia/macrophages, reactive astrocytes, and endothelial/pericyte activation expand immune and ECM RNA fractions. **Bulk enrichment cannot distinguish per-cell transcriptional regulation from cell-type proportion shifts.**
   - **Lesion-stage pooling**: Pooled `Focal_Lesion` mixes `AL` (immune-rich), `CA`, `IL` (`MS9`-only), and `RL` (`MS6`-only) lesions across `7` donors, blending active inflammatory waves with chronic scar/hypomyelination programs.
   - **Postmortem & technical confounding**: Unmeasured postmortem interval (`PMI`), `RIN`, exact white-matter anatomy, total-RNA cytoplasmic/nuclear RNA fractionation differences (`mRNA splicing` sensitivity), and the unresolved `Sample_1..63` vs `64..98` wave hypothesis may still shift pathway magnitudes (`Set_5b` vs `Set_5a`).

---

## 9. Limitations & Next Steps

1. Single UKMSTB bulk cohort (`n = 7` paired donors, `df = 6`); zero independent cohort replication.
2. `MSigDB` Entrez coverage spans `14,382 / 29,054` tested features in `GO:BP` (`10,082` in `Reactome`, `4,246` in `Hallmark`); non-coding transcripts (`ncRNA` / pseudogenes prominent in `BIO-009` DE hits like `LINC01094`, `IGHGP`) remain largely unannotated in curated pathways.
3. Parameter adjustment logged transparently: initial `nPermSimple = 10000` single-process run projected `~32 min` due to `eps = 1e-50` tail depth across `3,692` `GO:BP` pathways × `10` scenarios; standardized uniformly to `fgsea 1.38.0` default `nPermSimple = 1000` (`eps = 1e-50`, `nproc = 1`, `seed = 20260401`) executed in parallel per independent scenario across 5 workers (`~8 min` total, bit-for-bit identical check `TRUE`).
4. **Stopped after `BIO-010`**. Next steps (cross-modality spatial comparison with `GSE279181` or candidate prioritization) await explicit owner review of [`bio-010-enrichment-specification.yaml`](./bio-010-enrichment-specification.yaml) and this report.

---

## 10. Reproducible Commands & Generated Artifacts

```powershell
# Verify immutable MSigDB 2026.2.Hs downloads & hashes
uv run pytest tests/test_bio010_enrichment.py -v
Rscript analysis/tests/testthat.R

# Reproduce full BIO-010 enrichment workflow
uv run python scripts/run_bio010_gse138614_enrichment.py
```

- **Frozen specification**: [`docs/analysis/bio-010-enrichment-specification.yaml`](./bio-010-enrichment-specification.yaml)
- **Report**: [`docs/analysis/gse138614-exploratory-pathway-enrichment.md`](./gse138614-exploratory-pathway-enrichment.md)
- **Python code, CLI & tests**: [`src/biodiscovery/bio010_enrichment.py`](../../src/biodiscovery/bio010_enrichment.py), [`scripts/run_bio010_gse138614_enrichment.py`](../../scripts/run_bio010_gse138614_enrichment.py), [`tests/test_bio010_enrichment.py`](../../tests/test_bio010_enrichment.py)
- **R `fgsea` code, runner & tests**: [`analysis/R/bio010_enrichment_functions.R`](../../analysis/R/bio010_enrichment_functions.R), [`analysis/scripts/run_bio010_fgsea.R`](../../analysis/scripts/run_bio010_fgsea.R), [`analysis/tests/testthat/test-bio010-fgsea.R`](../../analysis/tests/testthat/test-bio010-fgsea.R)
- **Gitignored outputs**: `data/external/genesets/msigdb/2026.2.Hs/` (`6` GMTs + `geneset-manifest.json`) and `data/interim/geo/GSE138614/bio-010/` (`85` files: `run_manifest.json`, `bio010_summary.json`, `identifier_audit.json`, `geneset_provenance_manifest.json`, `r_fgsea_config.json`, `r_fgsea_diagnostics.json`, `r_session_info.txt`, `pathway_redundancy_clusters.json`, `cross_scenario_pathway_stability.{csv,parquet}`, `leading_edge_genes_set5a.{csv,parquet}`, `30` `fgsea_results/` CSV+Parquet pairs, `9` `ora_results/` CSV+Parquet tables, and `4` diagnostic PNG plots).
