# Implementation steps

Step numbers follow the [project brief](BNM_project_ay_26_27.md).

## 1. Data and interactomes

### 1.1 Interactomes

1. **BioGRID**
   - Input: `data/raw/biogrid/BIOGRID-ORGANISM-Homo_sapiens-5.0.264.tab3.txt`, release 5.0.264 (1,538,123 rows). Use only this file from the zip.
   - Keep only rows where `Organism ID Interactor A` = 9606, `Organism ID Interactor B` = 9606 and `Experimental System Type` = `physical` (1,314,737 rows).
   - Use `Official Symbol Interactor A` and `Official Symbol Interactor B` as the two genes.
2. **Reactome**
   - Input: `data/raw/reactome/FIsInGene_09092026_with_annotations.txt`, the most recent version (2026, 270,738 rows).
   - Use the `Gene1` and `Gene2` columns.
3. **Both interactomes**
   - Drop self-loops (A–A) and duplicate pairs (A–B = B–A).
   - Keep the largest connected component (LCC).
   - Save the edge list and the LCC size (nodes, links) for Table 1.
   - **Implemented in [`clean.py`](../clean.py)** (`python clean.py`). LCCs: BioGRID 20,906 nodes and 996,449 edges; Reactome 12,918 nodes and 270,315 edges. Edge lists are in `data/clean/BNM_26_27_<name>_lcc_edges.tsv`, and counts at each stage are in `results/BNM_26_27_interactome_stages.csv`. All paths are set in `config.py`.
   - **Why both LCCs:** the brief compares the two networks at every later step: Table 1 has columns for each, cross-validation runs on both, and step 3 chooses the best interactome. BioGRID has physical binding data with wide coverage but more noise, while Reactome has functional pathway links with fewer genes. Each needs its own LCC, because diffusion and DIAMOnD need every gene to be reachable from the others.

### 1.2 Disease genes (GDAs)

1. **Get the genes**
   - Diseases: the 20 in [`data/malattie_geni.csv`](../data/malattie_geni.csv).
   - Source: GeDiPNet, through the API (key in `.env`) or the "All Matching (8805)" TSV export. The genes are in the 2nd column, "Associated genes".
2. **Count the genes**
   - Report the number of genes for each disease.
   - Compare it with the `Numero Geni` column.
3. **Check the gene symbols**
   - Check every symbol against HGNC.
   - Replace previous symbols and aliases with the approved symbol.
   - Log every change and every symbol that is not found.
4. **Implemented in [`gda.py`](../gda.py)** (`python gda.py`)
   - Inputs: `data/raw/gedipnet/filtered_diseases.tsv` (8805 diseases) and `data/raw/hgnc/hgnc_complete_set.txt` (45,585 genes, 1 December 2026).
   - Outputs: GDAs in `data/clean/BNM_26_27_gda.tsv`, counts per disease in `results/BNM_26_27_gda_counts.csv`, and HGNC changes in `results/BNM_26_27_hgnc_changes.csv`.
5. **GeDiPNet compared with `malattie_geni.csv`**
   - All 20 disease names match exactly, and all 20 gene counts equal `Numero Geni` (5,646 GDAs in total).
6. **GeDiPNet compared with HGNC**
   - 5,618 symbols are approved. 9 are renamed: 6 capitalisation fixes (e.g. `C16ORF95` → `C16orf95`), 1 previous symbol (`TRNI` → `MT-TI`) and 2 aliases (`FAM83C` → `SACK1C`, `C2ORF49` → `TSLIG2`).
   - 19 are not in HGNC and are dropped, e.g. `LOC105376156`, a predicted locus, and `EFNA4-EFNA3`, a readthrough. No symbol is ambiguous.
   - Result: 5,627 GDAs (2,154 unique genes). 10 diseases keep their full count, and 10 lose 1–3 genes (see the counts file).

### 1.3 Disease modules

1. **Disease LCC**
   - For each disease and each interactome, find the disease genes present in the interactome LCC.
   - Take the subgraph of those genes and its largest connected component (the disease LCC).
2. **Network metrics**
   - For each node in the disease LCC, compute degree, betweenness, eigenvector and closeness centrality, and betweenness/degree.
3. **Table 1**
   - For each disease and interactome: number of GDAs, GDAs present in the interactome, disease LCC size, and percentage in the LCC (LCC size / GDAs present).
4. **Table 2 and scatterplot**
   - Pick the disease with the highest percentage in the LCC, on either interactome.
   - Make Table 2: its top 20 genes ranked by degree, with all the metrics above.
   - Plot degree against betweenness.
5. **Implemented in [`lcc_analysis.ipynb`](../lcc_analysis.ipynb)** (igraph, `bnm` conda environment). Tables are in `results/`, and figures in `results/figures/`.
6. **Interactome LCCs**
   - Mean degree: BioGRID 95.3, Reactome 41.9. Average clustering: BioGRID 0.15, Reactome 0.45. Largest eigenvalue λ1: BioGRID 431, Reactome 208 (`lcc_overview.csv`, `lcc_eigenvalues.pdf`).
   - Power law (`power_law.csv`, `degree_distribution.pdf`): it fits only the tail.
     - BioGRID: α = 3.08 for k ≥ 412 (864 nodes), but the power law is rejected (p = 0.01), and a lognormal fits as well as the power law.
     - Reactome: α = 4.54 for k ≥ 231 (278 nodes), and the power law is not rejected (p = 0.91).
     - Both networks are heavy-tailed, but neither is a clear scale-free network.
7. **Disease modules** (`table1_gda_network.csv`, `disease_lcc_metrics.csv`)
   - Cancer-type diseases form large modules: over 85% of genes are in the disease LCC in BioGRID.
   - Essential tremor, Dyslexia and Cardioembolic stroke barely form a module: 23–31% in BioGRID and 6–10% in Reactome.
   - BioGRID always gives a larger fraction than Reactome.
8. **Table 2** (`table2_top20_metrics.csv`, `table2_degree_vs_betweenness.pdf`)
   - Disease: Sarcoma in BioGRID (181 of 186 genes, 97.31%). Thyroid carcinoma is a close second (97.29%).
   - The top genes are CTNNB1, TP53, MYC, ESR1 and SMARCA4.


## 2. Algorithm comparison

1. **Algorithms**
  - DIAMOnD (`external/DIAMOnD.py`) with default parameters (`alpha = 1`).
  - Heat diffusion, precomputing $\exp(-tL)$ on the graph Laplacian $L = D - A$ for `t` = `1.0` and `t` = `10.0`, starting from unit initial heat on training seeds ($S_T$).
  - Run each algorithm for every disease on both interactome LCCs (`BioGRID` and `Reactome`).
2. **5-fold cross-validation**
  - Split each disease's mapped seed set $S_0$ into 5 subsets; in each fold, 1 subset is the probe set $S_P$ and the remaining 4 subsets form the training set $S_T$.
  - Both Diamond and Diffusion algorithms filter out training seed genes ($S_T$, origin heat input = 1) from the ranked candidates while retaining probe genes ($S_P$).
3. **Metrics**
  - compute precision, recall, and F1-score (mean ± SD across the 5 folds) for every `(interactome, disease, algorithm)` combination.
  - Evaluated at top-$X$ cutoffs $X = \text{round}(n/5)$ (at least 1) and $X = n$, where $n$ is the number of disease genes mapped in the interactome LCC.
  - Summarized across diseases using a heatmap at $X = n$ and boxplots at $X = (1/5)n$ and $X = n$, saving full tables and figures(`2.2_table_cv_metrics.csv`, `2.2_table_cv_summary_by_algo_net.csv`, `2.2_figure_f1_heatmap.pdf`, `2.2_figure_f1_boxplot.pdf`).
4. **Implementation & outputs** (`2.2_table_cv_metrics.csv`, `2.2_table_cv_summary_by_algo_net.csv`, `2.2_figure_f1_heatmap.pdf`, `2.2_figure_f1_boxplot.pdf`)
  - Batch execution loops over `BioGRID` and `Reactome` LCCs, filters GDAs to nodes present in each interactome LCC, runs 5-fold CV across all eligible diseases, and writes both detailed per-disease/cutoff metrics and aggregated summaries.
  - Generates the cross-disease heatmap (`Top X = n`) and two-panel boxplot (`Top X = (1/5)n` and `Top X = n`).
5. **Cross-disease performance** (`2.2_figure_f1_heatmap.pdf`, `2.2_figure_f1_boxplot.pdf`)
  - DIAMOnD achieves higher median and upper-range mean F1-scores than heat diffusion across both cutoffs and both interactomes, with `Diffusion_t1.0` generally scoring higher than `Diffusion_t10.0`.
  - `Reactome | DIAMOND` shows the strongest overall distribution across diseases, followed by `BioGRID | DIAMOND`.
  - Cancer and epithelial/glandular tumors (such as *Thyroid carcinoma*, *Pancreatic ductal carcinoma*, *Gastresophageal junction adenocarcinoma*, *Large cell carcinoma*, *Richter transformation*, *Salivary duct carcinoma*, *Sarcoma*, and *Cancer*) show clearer F1 values, *Dilated cardiomyopathy* stands out under `Reactome | Diffusion_t1.0`, and weakly clustered diseases (*Essential tremor*, *Dyslexia*, *Cardioembolic stroke*) remain near zero.

## 3. New disease genes

1. **Best combination**
   - Combined F1 = average of the mean F1 at `n/5` and at `n`. Here `n` is the number of disease genes mapped in the interactome.
   - Pick the disease, algorithm and interactome with the highest combined F1.
2. **Prediction**
   - Run that combination with all of S0 as seeds.
   - Keep the top 100 candidates. For diffusion, remove the seed genes from the ranking first.
3. **Enrichment**
   - Run Enrichr (GO-BP, GO-MF, GO-CC, Reactome, KEGG) on the original genes and on the 100 candidates.
   - Compare the terms with adjusted p-value < 0.05 from the two lists.
4. **Implemented in [`3_disease_gene_identification.ipynb`](../3_disease_gene_identification.ipynb)** (using `DIAMOnD.py`, `networkx`, `pandas`, and `gseapy`). Outputs are in `results/3.1/` and `results/3.2/`.
5. **3.1 Best combination & top 100 candidates** (`results/3.1/3.1_top100_candidates.csv`)
   - Winning triplet by combined F1-score (mean of F1 at `n/5` and `n`): **Thyroid carcinoma**, **DIAMOND**, **Reactome** (combined F1 = `0.0932`).
   - Full mapped seed set $S_0$ in the Reactome LCC: `643` genes (out of `682` total HGNC-verified GDAs for Thyroid carcinoma).
   - Ran DIAMOnD ($\alpha = 1$) on the Reactome LCC (`12,918` nodes), excluded all known $S_0$ seeds, and extracted the top 100 putative disease genes.
   - Top 10 ranked candidates: `HDAC1`, `MAPK3`, `RUNX1`, `HDAC2`, `WDR5`, `SMARCC2`, `RBBP4`, `GRB2`, `IGF1R`, `STAT5A`.
6. **3.2 Enrichment analysis** (`results/3.2/3.2_enrichr_all_terms.csv`, `results/3.2/3.2_enrichr_overlap_summary.csv`)
   - Ran Enrichr via `gseapy.enrichr` (`organism="h. sapiens"`) on both the 100 putative genes and the 682 original Thyroid carcinoma GDAs across five libraries, using the `12,918`-gene Reactome LCC as the custom statistical background (`background_mode = reactome_lcc`) and filtering at `Adjusted P-value < 0.05`.
   - Overlap summary (`sig_terms_putative` / `sig_terms_original` / `shared_sig_terms` / `pct_putative_in_original` / `jaccard_sig_terms`):
     - **GO-BP** (`GO_Biological_Process_2026`): 180 / 750 / 105 / 58.33% / 0.1273
     - **GO-MF** (`GO_Molecular_Function_2026`): 46 / 122 / 26 / 56.52% / 0.1831
     - **GO-CC** (`GO_Cellular_Component_2026`): 19 / 33 / 8 / 42.11% / 0.1818
     - **Reactome** (`Reactome_Pathways_2024`): 348 / 672 / 274 / 78.74% / 0.3673
     - **KEGG** (`KEGG_2026`): 94 / 169 / 88 / 93.62% / 0.5029
   - **Key takeaway:** Pathway-level consistency is very strong, especially in **KEGG** (93.62% of putative-enriched pathways are already enriched in the original GDAs) and **Reactome** (78.74%). `pct_putative_in_original` is more informative than Jaccard alone because the original GDA set (`682` genes) is much larger than the putative set (`100` genes), which naturally inflates the union in Jaccard for broad ontologies like GO-BP.

## 4. Drug repurposing

1. **Candidate gene selection and drug retrieval (`4.1`)**
   - **Implemented in [`4_drug_repurposing.ipynb`](../4_drug_repurposing.ipynb).**
   - Selected the top 20 putative genes from Step 3.1 (`results/4.1/4.1_top20_candidates.csv`): `HDAC1`, `MAPK3`, `RUNX1`, `HDAC2`, `WDR5`, `SMARCC2`, `RBBP4`, `GRB2`, `IGF1R`, `STAT5A`, `JUN`, `TP53BP1`, `CDK4`, `KDM1A`, `SHC1`, `PRMT5`, `SIN3A`, `NCOR1`, `SMARCA2`, `EP300`.
   - Queried the DGIdb GraphQL API (`https://dgidb.org/api/graphql`) for all drug–gene interactions involving these 20 genes and filtered to approved drugs (`approved = True`), saving unique interactions to `results/4.1/4.1_approved_interactions.csv`.
2. **Drug ranking (unweighted count vs. rank-weighted score)**
   - **Standard count ranking** (`results/4.1/4.1_approved_drugs_ranking.csv`): ranked approved drugs by the number of unique top-20 genes targeted. Top 3:
     1. `DAUNORUBICIN LIPOSOMAL` — 3 targets (`HDAC1, HDAC2, RUNX1`)
     2. `4-PHENYLBUTYRIC ACID` — 2 targets (`HDAC1, HDAC2`)
     3. `ARSENIC TRIOXIDE` — 2 targets (`JUN, MAPK3`)
   - **Rank-weighted heuristic ranking** (`results/4.1/4.1_approved_drugs_weighted_ranking.csv`): because 13 drugs tied at 2 targets, each gene at rank $r \in \{1,\dots,20\}$ was assigned linear weight $w_r = 21 - r$, and drugs were ranked by $\sum w_r$ across their targets. Top 3:
     1. `DAUNORUBICIN LIPOSOMAL` — score 55 (`HDAC1` w=20, `RUNX1` w=18, `HDAC2` w=17)
     2. `4-PHENYLBUTYRIC ACID` — score 37 (`HDAC1` w=20, `HDAC2` w=17)
     3. `BELINOSTAT` — score 37 (`HDAC1` w=20, `HDAC2` w=17)
3. **ClinicalTrials.gov validation (`4.2`)**
   - Queried the ClinicalTrials.gov REST API v2 (`https://clinicaltrials.gov/api/v2/studies`) for the top 3 rank-weighted drugs using `query.cond = "Thyroid carcinoma"` and `query.term = <drug_name>` (`results/4.2/4.2_clinical_trials_weighted_top3.csv`):
     - `DAUNORUBICIN LIPOSOMAL`: **7** trials (e.g., `NCT06713057`, *Efficacy of Organoid-Based Chemotherapy Drug...*).
     - `4-PHENYLBUTYRIC ACID`: **0** trials under the exact query string (highlighting a potential repurposing candidate not yet tested under this exact term for thyroid carcinoma).
     - `BELINOSTAT`: **2** trials (e.g., `NCT00413075`, *Study of Oral PXD101 in Patients With Advanced...*).

## 5. Optional

-  **OPT1:** run PROCONSUL (`temp` = 1) and compare its top 20 genes with the top 20 from the best algorithm.
   Comparing PROCONSUL (`temp` = 1.0) against the Step 3.1 DIAMOnD top-20 candidates for Thyroid carcinoma (best performer from 3.1) on Reactome shows 17 shared top-20 genes with rank shifts and 3 method-specific additions on each side.
   -  **Identical top 7**: Both methods match on `HDAC1` (#1), `MAPK3` (#2), `RUNX1` (#3), `HDAC2` (#4), `WDR5` (#5), `SMARCC2` (#6), and `RBBP4` (#7).
   -  **Rank shifts and swaps**: Among shared genes, `SMARCA2` moves from #14 to #8 and `DPY30` from #16 to #9, while `STAT5A` shifts from #10 to #18 and `CDK4` from #13 to #17; `GRB2` (#8), `GAB1` (#11), and `SHC1` (#12) are unique to DIAMOnD's top 20 (`NaN` in PROCONSUL T=1 top 20), whereas `SMARCC1` (#16), `SMARCD2` (#19), and `H3C15` (#20) appear only in PROCONSUL's top 20 (`NaN` in DIAMOnD top 20).
   -  **Takeaway**: At T = 1.0, PROCONSUL preserves the core top-7 ranking and most top-20 genes from deterministic DIAMOnD while reordering middle/lower ranks and swapping three candidates.

- **OPT2:** hypergraph analysis, when the brief gives the details.
