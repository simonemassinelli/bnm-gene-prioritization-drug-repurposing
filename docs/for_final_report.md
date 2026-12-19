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
   - **Implemented in [`1_1_clean.py`](../1_1_clean.py)** (`python 1_1_clean.py`, igraph). LCCs: BioGRID 20,906 nodes and 996,449 edges; Reactome 12,918 nodes and 270,315 edges. Edge lists are in `data/clean/BNM_26_27_<name>_lcc_edges.tsv`, and counts at each stage are in `results/1.1/1.1_table_interactome_stages.csv`. All paths are set in `config.py`.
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
4. **Implemented in [`1_2_gda.py`](../1_2_gda.py)** (`python 1_2_gda.py`)
   - Inputs: `data/raw/gedipnet/filtered_diseases.tsv` (8805 diseases) and `data/raw/hgnc/hgnc_complete_set.txt` (45,585 genes, 1 December 2026).
   - Outputs: GDAs in `data/clean/BNM_26_27_gda.tsv`, counts per disease in `results/1.2/1.2_table_gda_counts.csv`, and HGNC changes in `results/1.2/1.2_table_hgnc_changes.csv`.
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
4. **Table 2**
   - Table 2 uses thyroid carcinoma in Reactome, the disease and interactome of steps 3 and 4 (`config.TABLE2_DISEASE`, `config.TABLE2_INTERACTOME`), not the disease with the highest percentage in the LCC.
   - Make Table 2: its top 20 genes ranked by degree, with all the metrics above. The degree-betweenness scatterplot was dropped.
5. **Implemented in [`1_3_lcc_analysis.ipynb`](../1_3_lcc_analysis.ipynb)** (igraph, `bnm` conda environment). Tables and figures are in `results/1.3/`.
6. **Interactome LCCs**
   - Mean degree: BioGRID 95.3, Reactome 41.9. Average clustering: BioGRID 0.15, Reactome 0.45. Largest eigenvalue λ1: BioGRID 431, Reactome 208 (`lcc_overview.csv`, `lcc_eigenvalues.pdf`).
   - Power law (`power_law.csv`, `degree_distribution.pdf`): it fits only the tail.
     - BioGRID: α = 3.08 for k ≥ 412 (864 nodes), but the power law is rejected (p = 0.04), and a lognormal fits as well as the power law.
     - Reactome: α = 4.54 for k ≥ 231 (278 nodes), and the power law is not rejected (p = 0.81).
     - Both networks are heavy-tailed, but neither is a clear scale-free network.
7. **Disease modules** (`table1_gda_network.csv`, `disease_lcc_metrics.csv`)
   - Cancer-type diseases form large modules: over 85% of genes are in the disease LCC in BioGRID.
   - Essential tremor, Dyslexia and Cardioembolic stroke barely form a module: 23–31% in BioGRID and 6–10% in Reactome.
   - BioGRID always gives a larger fraction than Reactome.
8. **Table 2** (`1.3_table_2_top20_genes.csv`)
   - Disease: thyroid carcinoma in Reactome (571 of 643 genes in the disease LCC, 88.8%).
   - EP300 has the highest degree (158) and betweenness (0.131): it is the main bridge of the module. The rest is the PI3K/AKT and RAS/MAPK signalling core (PIK3R1, PIK3CA, AKT1, MAPK1, SRC, HRAS, KRAS).
   - All 20 genes are in the top 6.2% by degree of the whole Reactome LCC, so the module is centred on interactome hubs.
9. **Connectivity: seed genes against the whole interactome** (`1.3_table_connectivity_summary.csv`, `1.3_table_connectivity_seeds.csv`, `1.3_figure_connectivity_seeds.pdf`)
   - Metrics: mean degree ⟨k⟩ in the whole interactome, and mean shortest path ⟨l⟩ (whole interactome: from 1,000 random genes; seed genes: between all seed pairs, paths in the whole interactome). From these: ⟨k⟩·⟨l⟩ and jumps per path, t⟨k⟩/⟨l⟩. With L = D − A, heat leaves a gene at a rate equal to its degree, so t⟨k⟩/⟨l⟩ says how many times the heat crosses a typical path in time t.
   - Seed genes sit in the dense core. Their mean degree is 2.5× the interactome mean in BioGRID (238 against 95) and 1.9× in Reactome (80 against 42), and their mean path is 20–25% shorter (2.11 against 2.65 in BioGRID, 2.86 against 3.80 in Reactome), in 19–20 of 20 diseases.
   - Jumps per path, whole interactome / seed genes: BioGRID 36 / 113 at t = 1 and 360 / 1,127 at t = 10; Reactome 11 / 28 at t = 1 and 110 / 277 at t = 10.
   - Conclusion: t = 10 is too high for both interactomes. The heat reaches the uniform steady state, so the ranking keeps almost no information on where the seeds are. The effect is strongest in BioGRID, the denser network.
   - Even t = 1 already spreads fast: the heat crosses a typical path 36 times in BioGRID and 11 times in Reactome. A t near ⟨l⟩/⟨k⟩ (about 0.03 for BioGRID and 0.09 for Reactome) would give about one crossing. This was not tested, because the brief fixes t = 1 and t = 10.
   - t = 10 is not dropped from the analysis: it stays in the results, as the brief requires. It is reported as too high for networks this dense, which explains why it performs worse than t = 1 in step 2.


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
5. **Box plot** (`2.2_figure_f1_boxplot.pdf`): one value per disease, one box per interactome and algorithm.
  - DIAMOnD scores higher than heat diffusion at both cutoffs and on both interactomes. Median F1 over the 20 diseases: Reactome DIAMOnD 0.048 at X = n/5 and 0.037 at X = n; BioGRID DIAMOnD 0.029 and 0.030.
  - Diffusion stays close to zero: on BioGRID its median is 0.000 for both times; on Reactome the best median is 0.012 (t = 1, X = n), and the medians at X = n/5 are 0.
  - The DIAMOnD boxes are wide because the diseases differ a lot; the diffusion boxes are flat with a few outliers. The labelled outliers are the best diffusion scores: Congenital neurologic anomalies at X = n/5 and Dilated cardiomyopathy at X = n.
  - `Diffusion_t1.0` scores higher than `Diffusion_t10.0`. This matches the connectivity analysis in §1.3 point 9: at t = 10 the heat crosses a typical path hundreds of times, so it is close to uniform and the ranking loses the position of the seeds.
6. **Heat map** (`2.2_figure_f1_heatmap.pdf`, report version `2.2_figure_f1_heatmap_wide.pdf`): mean F1 at X = n, one cell per disease and configuration, diseases sorted by their best value.
  - The Reactome DIAMOnD column is the darkest: it gives the best value for 11 of the 20 diseases, and DIAMOnD on either interactome for 17.
  - Cancers are at the top (Thyroid carcinoma 0.093, Pancreatic ductal carcinoma 0.088, Gastresophageal junction adenocarcinoma 0.077), and the diseases with small modules in Table 1 (Essential tremor, Dyslexia, Cardioembolic stroke) fade to zero at the bottom: the size of the disease module predicts how well any algorithm can recover it.
  - The BioGRID diffusion columns are almost empty, and on Reactome t = 10 is paler than t = 1 for 19 of the 20 diseases.
  - **Where diffusion beats DIAMOnD** (Reactome, X = n): three diseases, not one.
    - Congenital neurologic anomalies (0.028 against 0.007) and Cardioembolic stroke (t = 10, 0.013 against 0.000) are near zero for every method, so they are weak evidence.
    - **Dilated cardiomyopathy is the clear case:** diffusion t = 1 reaches F1 = 0.085 ± 0.008, against 0.044 for DIAMOnD. This is the best diffusion value of all 20 diseases and the outlier of the X = n box plot. At X = n/5 DIAMOnD still wins on this disease (0.087 against 0.048).
    - **Its genes are connected in a diffusion way, not by direct links:**
      - Only 124 of its 228 genes (54%) fall in one disease LCC in Reactome. The others sit 2–3 steps away, through genes that are not disease genes, such as sarcomere, ion-channel and calcium-handling proteins.
      - DIAMOnD adds a gene only if it has a significant number of *direct* links to the module, so it misses these genes.
      - Heat diffusion follows every path, so it reaches them.
    - **The neighbourhood is sparse, so t = 1 stays local:**
      - The seed genes have a mean degree of 47.4 and a mean shortest path of 3.26 (`1.3_table_connectivity_seeds.csv`).
      - So the heat crosses a seed-to-seed path only 14.5 times at t = 1, against 31.4 for Thyroid carcinoma, and the ranking keeps the position of the seeds.
      - Congenital neurologic anomalies has the same profile (14.5 crossings, 25% of its genes in the disease LCC), which fits its small diffusion win.
  - **Hypothesis not confirmed:** BioGRID keeps more disease genes connected (Table 1), but Reactome predicts better. The functional links of Reactome are more specific; the many physical links of BioGRID dilute the significance of each link.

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
4. **Implemented in [`3_disease_gene_identification.ipynb`](../3_disease_gene_identification.ipynb)** (using `igraph`, `DIAMOnD.py` via `bnm_utils.igraph_to_networkx`, `pandas`, and `gseapy`). Outputs are in `results/3.1/` and `results/3.2/`.
5. **3.1 Best combination & top 100 candidates** (`results/3.1/3.1_top100_candidates.csv`)
   - Winning triplet by combined F1-score (mean of F1 at `n/5` and `n`): **Thyroid carcinoma**, **DIAMOND**, **Reactome** (combined F1 = `0.0932`).
   - Full mapped seed set $S_0$ in the Reactome LCC: `643` genes (out of `682` total HGNC-verified GDAs for Thyroid carcinoma).
   - Ran DIAMOnD ($\alpha = 1$) on the Reactome LCC (`12,918` nodes), excluded all known $S_0$ seeds, and extracted the top 100 putative disease genes.
   - Top 10 ranked candidates: `HDAC1`, `MAPK3`, `RUNX1`, `HDAC2`, `WDR5`, `SMARCC2`, `RBBP4`, `GRB2`, `IGF1R`, `STAT5A`: chromatin regulators and RAS/MAPK signalling proteins.
   - **Top-100 connectivity & hub-bias check** (`results/3.1/3.1_top100_connectivity.csv`, `results/3.1/3.1_hub_bias_summary.csv`):
     - Every top-100 candidate is directly adjacent to the seed set (`min_dist_to_seed = 1`), with `mean_dist_to_seed` around `2.0–2.5` (e.g., `HDAC1`: `2.04`, `MAPK3`: `2.07`, `HDAC2`: `2.09`, `RUNX1`: `2.29`).
     - Hub bias is clear: mean total degree in the Reactome LCC is `168.84` for the top 100 candidates, `86.11` for the 643 known seeds, and `41.85` for the entire network (`12,918` nodes); mean direct links to seeds are `37.33` for candidates vs. `15.72` seed-to-seed.
     - Balance between hubs and specific nodes: `HDAC1` (#1, degree `415`, `95` seed links, `seed_link_frac = 0.229`) and `HDAC2` (#4, degree `404`, `81` seed links, `0.200`) are broad hubs, while `RUNX1` (#3, degree `83`, `39` seed links, `0.470`) and `TBXT` (#98, degree `54`, `18` seed links, `0.333`) show higher seed specificity.
   - **Literature corroboration of top candidates:**
     - `MAPK3` (#2, ERK1): persistent MAPK/ERK signalling suppresses follicular-cell differentiation and radioiodine responsiveness in thyroid carcinoma (Ashtari et al., 2026).
     - `HDAC1` (#1) and `HDAC2` (#4): cooperative/compensatory roles in chromatin accessibility, cell-cycle arrest, and apoptosis in aggressive thyroid cancer models, with sensitivity to HDAC inhibitors such as panobinostat (Lin et al., 2019; Klieser et al., 2023).
   - **The selected disease** (`3.1_figure_thyroid_carcinoma.pdf`, drawn by `figure_for_report.ipynb`):
     - Thyroid carcinoma is the most common endocrine cancer. Most cases are papillary tumours driven by mutually exclusive alterations of the RAS/MAPK pathway, mainly BRAF V600E, RAS mutations and RET fusions (TCGA, Cell 2014); PI3K/AKT is the other main pathway. The candidates fit this biology.
     - Panel A: combined F1 of the 6 configurations for this disease. Reactome DIAMOnD 0.093, BioGRID DIAMOnD 0.073, diffusion at most 0.011.
     - Panel B: the top 20 candidates passed to step 4, with the number of Reactome pathways each is in (OPT2 hypergraph degree), in red the 10 with at least one approved drug in DGIdb.
6. **3.2 Enrichment analysis** (`results/3.2/3.2_enrichr_all_terms.csv`, `results/3.2/3.2_enrichr_overlap_summary.csv`)
   - Ran Enrichr via `gseapy.enrichr` (`organism="h. sapiens"`) on both the 100 putative genes and the 643 original Thyroid carcinoma GDAs in the Reactome LCC (S0; 39 of the 682 GDAs are not in the LCC and are excluded) across five libraries, using the `12,918`-gene Reactome LCC as the custom statistical background (`background_mode = reactome_lcc`) and filtering at `Adjusted P-value < 0.05`.
   - **Why filter to the LCC:** the input of an enrichment test must be a subset of its background. Enrichr already drops input genes outside the background, so the results are identical with or without the filter, but the filter makes the tested set (643 genes) match the reported one.
   - Overlap summary (`3.2_enrichr_overlap_summary.csv`; table in the report and the slides, `table_enrichment`):

     | Library | Terms, 100 candidates | Terms, known genes | Shared | % of candidate terms shared | Jaccard |
     | :--- | ---: | ---: | ---: | ---: | ---: |
     | GO-BP (`GO_Biological_Process_2026`) | 180 | 750 | 105 | 58.3 | 0.127 |
     | GO-MF (`GO_Molecular_Function_2026`) | 46 | 122 | 26 | 56.5 | 0.183 |
     | GO-CC (`GO_Cellular_Component_2026`) | 19 | 33 | 8 | 42.1 | 0.182 |
     | Reactome (`Reactome_Pathways_2024`) | 348 | 672 | 274 | 78.7 | 0.367 |
     | KEGG (`KEGG_2026`) | 94 | 169 | 88 | 93.6 | 0.503 |
   - **Key takeaway:** Pathway-level consistency is very strong, especially in **KEGG** (93.62% of putative-enriched pathways are already enriched in the original GDAs) and **Reactome** (78.74%). `pct_putative_in_original` is more informative than Jaccard alone because the original GDA set (`643` genes) is much larger than the putative set (`100` genes), which naturally inflates the union in Jaccard for broad ontologies like GO-BP.
   - **Caveat on Reactome & KEGG:** the winning interactome is Reactome FI, which merges curated pathway resources including Reactome and KEGG (Wu et al., 2010). DIAMOnD picks genes linked to the seeds, so the 78.74% Reactome and 93.62% KEGG overlap confirm consistency with thyroid carcinoma biology rather than serving as a fully independent validation. GO enrichment provides a complementary check less tied to pathway-derived edges.
   - **Shared vs. exclusive pathways** (`results/3.2/3.2_pathway_shared_vs_exclusive_counts.csv`, `results/3.2/3.2_putative_exclusive_selected_terms.csv`):
     - Putative-exclusive / original-exclusive counts: GO-BP `75` / `645` (`41.67%` putative exclusive), GO-MF `20` / `96` (`43.48%`), GO-CC `11` / `25` (`57.89%`), Reactome `74` / `398` (`21.26%`), KEGG `6` / `81` (`6.38%`).
     - Inspected putative-exclusive focus (all 6 KEGG terms; top 5 by adjusted p-value in the other 4 libraries): chromatin/epigenetics, cell fate/stem cell differentiation, `PRC1`, `MLL3/4`, `ESC/E(Z)`, `Set1C/COMPASS`, `NURF`, `SUMOylation`, and `NOTCH SIGNALING PATHWAY` in KEGG.
     - Top-20 candidate coverage: `10/20` top-ranked genes anchor these focus pathways (`HDAC1`, `HDAC2`, `WDR5`, `RBBP4`, `SMARCA2`, `H4C1`, `DPY30`, `ASH2L`, `H3C1`, `RBBP5`); `HDAC1` and `HDAC2` recur across the cited thyroid cancer studies (Chen & Liu, 2022; Guenter et al., 2021; Iacobas & Iacobas, 2024).

## 4. Drug repurposing

1. **Candidate genes and drug retrieval (4.1)**, implemented in [`4_drug_repurposing.ipynb`](../4_drug_repurposing.ipynb)
   - Top 20 putative genes of step 3.1 (`results/4.1/4.1_top20_candidates.csv`): `HDAC1`, `MAPK3`, `RUNX1`, `HDAC2`, `WDR5`, `SMARCC2`, `RBBP4`, `GRB2`, `IGF1R`, `STAT5A`, `GAB1`, `SHC1`, `CDK4`, `SMARCA2`, `H4C1`, `DPY30`, `ASH2L`, `JUN`, `H3C1`, `RBBP5`.
   - DGIdb GraphQL API (`https://dgidb.org/api/graphql`): all drug–gene interactions of these 20 genes, filtered to approved drugs. 111 unique interactions (`4.1_approved_interactions.csv`), 96 approved drugs. 10 of the 20 genes have at least one approved drug: HDAC1, MAPK3, RUNX1, HDAC2, GRB2, IGF1R, STAT5A, SHC1, CDK4, JUN.
2. **Unweighted ranking** (`4.1_approved_drugs_ranking.csv`): drugs ranked by the number of top-20 genes they act on.
   - 1 drug acts on 3 genes: `DAUNORUBICIN LIPOSOMAL` (HDAC1, HDAC2, RUNX1).
   - 13 drugs tie at 2 genes (ranks 2–14), so ranks 2 and 3 only reflect alphabetical order: `4-PHENYLBUTYRIC ACID` (HDAC1, HDAC2) and `ARSENIC TRIOXIDE` (JUN, MAPK3).
3. **Rank-weighted ranking** (`4.1_approved_drugs_weighted_ranking.csv`): to break the tie, the gene at rank r gets weight w = 21 − r, and a drug scores the sum of the weights of its genes. Top 15:

   | Rank | Drug | Score | Genes (weight) |
   | ---: | :--- | ---: | :--- |
   | 1 | DAUNORUBICIN LIPOSOMAL | 55 | HDAC1 (20), RUNX1 (18), HDAC2 (17) |
   | 2–11 | 4-PHENYLBUTYRIC ACID, BELINOSTAT, CHIDAMIDE, GIVINOSTAT, GIVINOSTAT HYDROCHLORIDE, PANOBINOSTAT, PANOBINOSTAT LACTATE, ROMIDEPSIN, VALPROIC ACID, VORINOSTAT | 37 | HDAC1 (20), HDAC2 (17) |
   | 12 | PAZOPANIB | 29 | HDAC2 (17), IGF1R (12) |
   | 13 | IMATINIB | 27 | RUNX1 (18), SHC1 (9) |
   | 14 | ARSENIC TRIOXIDE | 22 | MAPK3 (19), JUN (3) |
   | 15 | CYCLOPHOSPHAMIDE ANHYDROUS | 19 | MAPK3 (19) |

4. **How the top 3 changes from unweighted to weighted**
   - Rank 1 stays `DAUNORUBICIN LIPOSOMAL`: it acts on the most genes and on high-ranked ones.
   - Rank 2 stays `4-PHENYLBUTYRIC ACID` (HDAC1 + HDAC2).
   - Rank 3 changes from `ARSENIC TRIOXIDE` to `BELINOSTAT`. Arsenic trioxide acts on MAPK3 (rank 2) but also on JUN (rank 18, weight 3), so it drops from 3 to 14. Belinostat acts on HDAC1 and HDAC2 (ranks 1 and 4) and rises from 4 to 3.
   - The weighting moves the HDAC inhibitors to the top, but it does not break the tie among them: 10 drugs score 37, so ranks 2 and 3 are again alphabetical. The robust result is the drug class (HDAC inhibitors), not one drug.
   - Daunorubicin is an anthracycline that inhibits topoisomerase II, not an HDAC inhibitor; DGIdb also lists indirect interactions, so its first place needs care.
5. **Deterministic tie-break cascade & final top 3** (`results/4.2/4.2_selected_top3_candidates.csv`):
   - Primary (top-20 target count) → TB1 (rank-weighted score, $w_r = 21 - r$) → TB2 (approved targets in top-100 putative candidates, total and outside top 20) → TB3 (approved targets in the `643` mapped thyroid carcinoma seeds).
   - Final selected top 3:
     1. `DAUNORUBICIN LIPOSOMAL` (top-20 count `3`, score `55`, top-100 targets `9` total, `6` outside top 20; seed targets `15`).
     2. `PANOBINOSTAT` (top-20 count `2`, score `37`, top-100 targets `9` / `7` outside top 20; seed targets `6`).
     3. `VORINOSTAT` (top-20 count `2`, score `37`, top-100 targets `7` / `5` outside top 20; seed targets `15`).
6. **ClinicalTrials.gov (4.2)**, REST API v2 (`https://clinicaltrials.gov/api/v2/studies`), `query.cond = "Thyroid carcinoma"`, `query.term = <drug>` (`4.2_clinical_trials_summary.csv`, `4.2_clinical_trials_studies.csv`, `4.2_completed_trials_results_check.csv`):
   - `DAUNORUBICIN LIPOSOMAL`: **7 trials** (`4` completed, `2` terminated, `1` not_yet_recruiting); combination chemotherapy, radioimmunotherapy, or radiation regimens (2 completed trials with `hasResults=True`, 1 with a `RESULT` publication).
   - `PANOBINOSTAT`: **1 completed trial** (`NCT01013597`, `hasResults=True`, `0/13` objective responses).
   - `VORINOSTAT`: **1 completed trial** (`NCT00134043`, `hasResults=True`, `0%` PR/CR; `56%` stable disease in `n = 16` vs. `0%` in `n = 5`).
   - **Clinical & toxicology caveat:** `HDAC1` and `HDAC2` are high-degree hubs spanning many pathways, so inhibiting them carries an elevated risk of off-target and adverse effects—consistent with adverse events reported in both HDAC inhibitor trials—alongside database-coverage biases and network proximity.
7. **Reactome hypergraph centrality (4.2)** (`4.2_hypergraph_gene_centrality.csv`, `4.2_hypergraph_drug_ranking.csv`):
   - `DAUNORUBICIN LIPOSOMAL` ranks #1 on both `hg_centrality_score` (`1.2096`) and `hg_rank_centrality_score` (`77.5709`), covering `108` hyperedges (`105` seed-shared, `0.972`) with `60` shared hyperedges across target pairs.
   - `ARSENIC TRIOXIDE` (`JUN`, `MAPK3`) jumps to #2 on `hg_centrality_score` (`1.1966`, `146` hyperedges, `100%` seed-shared) but drops on `hg_rank_centrality_score` (`38.8421`, `27` shared hyperedges between targets) and returns **0 matching trials** on ClinicalTrials.gov under the exact query (`Thyroid carcinoma` + `ARSENIC TRIOXIDE`).
   - The HDAC inhibitor cluster (including `PANOBINOSTAT` and `VORINOSTAT`, targeting `HDAC1`, `HDAC2`) stays compact (`hg_centrality_score = 1.0606`, `hg_rank_centrality_score = 56.8894`, `88` hyperedges, `85` seed-shared / `0.966`, `55` shared hyperedges between targets).
   - Earlier unweighted/weighted top-3 checks (`4.2_clinical_trials_unweighted_top3.csv`, `4.2_clinical_trials_weighted_top3.csv`) remain in `results/4.2/` for comparison (`4-PHENYLBUTYRIC ACID`: `0` trials; `BELINOSTAT`: `2` trials).

## 5. Optional

- **OPT1: PROCONSUL against DIAMOnD** (`opt1_proconsul.ipynb`, `results/5.1/5.1_top20_comparison.csv`). PROCONSUL (temperature 1) was run on the best combination (Thyroid carcinoma, Reactome) and its top 20 compared with the DIAMOnD top 20 of step 3.1.
   - **17 of 20 genes are shared.** The top 7 are the same genes: HDAC1, MAPK3 and RUNX1 keep ranks 1–3, SMARCC2 and RBBP4 keep ranks 6 and 7, and only HDAC2 and WDR5 swap ranks 4 and 5.
   - **Genes that move up with PROCONSUL** are chromatin and histone genes: SMARCA2 (14 → 8), DPY30 (16 → 9), H4C1 (15 → 10), ASH2L (17 → 11), H3C1 (19 → 13) and RBBP5 (20 → 15), and also JUN (18 → 12).
   - **Genes that move down** are signalling genes: IGF1R (9 → 14), STAT5A (10 → 18) and CDK4 (13 → 20).
   - **Genes in only one top 20:**

     | Only DIAMOnD (rank) | Only PROCONSUL (rank) |
     | :--- | :--- |
     | GRB2 (8) | SMARCC1 (16) |
     | GAB1 (11) | SMARCD2 (17) |
     | SHC1 (12) | H3C15 (19) |

   - **Interpretation:** the three genes that leave are RAS/MAPK adaptor proteins; the three that enter are SWI/SNF chromatin remodelling subunits and a histone. The probabilistic choice keeps the core of the ranking and, lower down, favours the dense chromatin group of the module over the signalling hubs.
   - Confirmed by the full re-run of 13 December 2026 (15:56): same 17 shared genes and the same rank shifts.

- **OPT2: hypergraph analysis of the Thyroid carcinoma module** (implemented in [`opt2_hypergraph.ipynb`](../opt2_hypergraph.ipynb), results in `results/5.2/`; based on the lesson *BNM 3.4: Beyond Pairwise Interactions*).
   - **Why a hypergraph:**
     - In a graph, an edge joins exactly 2 genes. Biology, instead, is multi-way: a complex, a signalling cascade or a pathway involves many proteins at once.
     - The **clique expansion** turns a group into all its pairs. A pathway of 10 genes becomes 45 edges (10·9/2). It adds false-positive edges, and the 3 edges A–B, B–C, A–C cannot tell an A–B–C complex from 3 independent interactions.
     - A **hyperedge** joins the whole set at once, so one pathway stays one event.
   - **Questions:**
     1. Do the putative genes of step 3 sit in the same pathways as the known disease genes?
     2. Which genes are central when pathways, not pairs, are the unit of interaction?
     3. What does the spectrum of the hypergraph Laplacian say about its groups, and how much does the clique expansion lose?
   - **Definition:** H = (V, E), where every hyperedge e is a non-empty subset of V.
     - **Vertices V:** 743 genes, the 643 known genes S0 in the Reactome LCC (`known`) and the 100 DIAMOnD candidates of step 3.1 (`putative`).
     - **Hyperedges E:** Reactome pathways from `data/raw/reactome/ReactomePathways.gmt.zip` (19 October 2026, 2,874 human pathways). Reactome is also the winning interactome, so the gene symbols match without conversion.
     - **Filters:**
       1. Keep pathways with 5–300 genes in the whole genome, the usual gene-set filter. This drops very large top-level pathways, such as *Signal Transduction* with 2,623 genes, which would join almost everything.
       2. Keep only the members that are in V, and drop hyperedges with fewer than 2 members (1,338 pathways left).
       3. Merge hyperedges with exactly the same members. Reactome nests pathways, so a parent and its child often have the same genes in V. This leaves 1,030 hyperedges and 10,599 memberships.
     - **Incidence matrix H** (|V| × |E| = 743 × 1,030): h(v, e) = 1 if gene v is in pathway e. The row sum is the **degree** of a gene (number of pathways it is in), and the column sum is the **size** of a hyperedge (number of genes in it).
     - Settings in `config.py`: `REACTOME_GMT_ZIP`, `HYPEREDGE_MIN_GENOME` = 5, `HYPEREDGE_MAX_GENOME` = 300. Only `numpy`, `scipy`, `pandas` and `matplotlib` are used; HyperNetX, shown in the lesson, is not needed.
   - **Structure** (`5.2_table_structure.csv`, `5.2_figure_degree_size.pdf`):
     - 88 known and 2 putative genes (`C19ORF84`, `SMARCA1`) are in no pathway; they are left out of the spectral analysis.
     - The genes that are in at least one pathway form 2 connected components; the largest has 651 genes.
     - Gene degree: median 10 among the 653 genes in a pathway, maximum 141 (GRB2). Hyperedge size: median 7, maximum 94 (*Epigenetic regulation of gene expression*).
     - **Putative genes are pathway hubs:** median degree 19 against 6 for known genes (Mann–Whitney p = 5e-16). DIAMOnD adds genes linked to many seeds, and these are often signalling and chromatin hubs.
     - **Shared biology:** 552 hyperedges contain both known and putative genes, and 99.5% of the pathway memberships of putative genes are in pathways that also contain known genes. This agrees with the enrichment overlap of step 3.2.
     - **Cost of the clique expansion:** drawing the 1,030 pathways as pairs needs 110,009 pairwise edges, which collapse into 35,303 distinct gene pairs. Which genes act together in which pathway is lost.
   - **Centrality** (`5.2_table_gene_centrality.csv`, `5.2_table_pathway_centrality.csv`):
     - **Method:** clique-motif eigenvector centrality (Benson, 2019), the leading eigenvector of H·Hᵀ with a zero diagonal. Two genes are linked with a weight equal to the number of pathways they share, so a gene is central if it shares many pathways with other central genes. Pathway centrality is the leading eigenvector of Hᵀ·H, the line graph, where two pathways are linked by the number of genes they share.
     - **Top genes:** GRB2, PIK3R1, PIK3CA, KRAS, HRAS, NRAS, SRC, MAPK3 and MAPK1, the hubs of the PI3K/AKT and RAS/MAPK pathways, which are core pathways in thyroid carcinoma.
     - **Putative genes rank high:** they are more central than known genes (Mann–Whitney p = 6e-26), and 15 of the top 50 genes are putative. GRB2 (putative rank 8) is the most central gene of the whole hypergraph.
     - **Some top DIAMOnD genes rank low:** RUNX1 (rank 143), SMARCC2 (127) and IGF1R (222) are in few pathways. DIAMOnD ranks genes by interactome links, not by pathway membership, so the two views complement each other.
     - **Top pathways:** *PIP3 activates AKT signaling*, *Signaling by Nuclear Receptors* and *ESR-mediated signaling*.
     - **Link with step 4:** the drug targets HDAC1 and HDAC2 rank 12 and 27 of 743, because they bridge many chromatin pathways. The lesson calls such genes essential proteins bridging several complexes: a drug that hits them can act on more of the disease biology, but also risks more side effects.
   - **Spectrum** (`5.2_table_spectrum.csv`, `5.2_figure_spectrum.pdf`), on the largest component (651 genes):
     - **Method:** normalised hypergraph Laplacian (Zhou et al., 2006), Δ = I − Dv^−1/2 H W De^−1 Hᵀ Dv^−1/2, with Dv the gene degrees, De the hyperedge sizes and W the hyperedge weights (all 1). Its eigenvalues lie in [0, 1], and the number of zero eigenvalues equals the number of connected components. With fewer than 800 genes, a full dense eigendecomposition (`numpy.linalg.eigh`) is used. The comparison is the normalised Laplacian of the clique expansion, whose eigenvalues lie in [0, 2].
     - **One component:** Δ has a single zero eigenvalue.
     - **Spectral gap:** λ2 = 0.104 for the hypergraph, against 0.225 for the clique expansion. Since the two operators have different ranges, compare λ2 with the largest eigenvalue: 0.10 against 0.17. A smaller gap means the hypergraph splits more easily into groups of pathways; in the clique expansion, the large pathways add many pairwise edges that glue the groups together.
     - **No sharp group structure:** after λ3 the eigenvalues rise smoothly, with no large gap. The disease pathways and the putative genes form one cohesive block rather than separate modules.
   - **Takeaway:** the putative genes are not a separate group. They are pathway hubs that share almost all their pathways with the known genes, so in pathway terms they extend the existing disease module.
   - **Not implemented** (possible extensions):
     1. **Drug hyperedges:** one hyperedge per approved drug, joining all its targets in V (DGIdb), and a ranking of drugs by hyperedge centrality, as a hypergraph version of step 4.
     2. **Drug–target–disease hypergraph:** one ternary relation per triplet, as in the polypharmacology example of the lesson.
     3. **Hypergraph diffusion:** Δ instead of the graph Laplacian in the step 2 heat diffusion, compared by cross-validation F1.
     4. **H-motifs and hypergraph neural networks:** out of scope, as listed in the lesson.
   - **References:** Zhou D, Huang J, Schölkopf B. Learning with hypergraphs: clustering, classification, and embedding. NIPS, 2006. Benson AR. Three hypergraph eigenvector centralities. SIAM J Math Data Sci, 2019. Klamt S, Haus UU, Theis F. Hypergraphs and cellular networks. PLoS Comput Biol, 2009. Feng S, et al. Hypergraph models of biological networks to identify genes critical to pathogenic viral response. BMC Bioinformatics, 2021.
