# Last check before delivery

Numbers checked against `results/` on 13 December 2026.

## Fix before delivery

- [ ] **Report: printed heat map.** Print one page and check that the 6 pt cell values are readable.
- [ ] **Report: author contributions.** Fill in the section, which is left blank on purpose.
- [ ] **Slides: title watermark.** Open the deck in the program used for the talk and check the emblem transparency (22%, set in the XML).

## 1. Analysis

### 1.1 F1 is low and has no baseline

- **Problem:** without the F1 of a random ranking or a degree ranking, the reader cannot tell how far the values are from chance.
- **Values** (`2.2_table_cv_metrics.csv`, `2.2_table_cv_summary_by_algo_net.csv`):
  - Best median F1 across the 20 diseases: 0.048 (Reactome, DIAMOnD, X = n/5).
  - Best single F1: 0.105 (Salivary duct carcinoma, Reactome, DIAMOnD, X = n/5).
  - Best combined F1, the mean of X = n/5 and X = n: 0.093 (Thyroid carcinoma, Reactome, DIAMOnD). This combination is the winning triplet of step 3.
- **Action:** add a degree-ranking baseline as one extra column in the cross-validation. The same baseline also tests the hub bias in 1.2.

### 1.2 Hub bias

- **Problem:** DIAMOnD favours genes with many links to the seed set. Well-studied genes have more known links, so part of the result can be study bias.
- **Evidence:**
  - HDAC1, MAPK3, GRB2 and JUN rank 1, 2, 8 and 11 among the putative genes (`3.1_top100_candidates.csv`), and they are among the most connected and most studied genes in the interactome.
  - In OPT2, GRB2 is in 141 hyperedges (merged Reactome pathways) and ranks first by eigenvector centrality (`5.2_table_gene_centrality.csv`).
  - CTNNB1 has the highest degree and betweenness in Table 2 (§1.3 point 8 of `for_final_report.md`).
- **Action:** add a degree-matched control: compare each candidate with random genes of the same degree.

### 1.3 Possible addition

- A random walk on the hypergraph as a third prediction method would connect OPT2 to step 2. It is not yet in `for_final_report.md`.

## 2. Report

| Item | Issue | Action |
|---|---|---|
| Length | 6 pages needed 10 pt type, tight float spacing and 8 pt tables. Table 1 (20 rows) is at the limit of readability on paper. | If space is needed, move Table 2 (Sarcoma) to the slides only. |
| Figures | The wide heat map and the thyroid figure are readable at 100% zoom, but the heat map cell values (6 pt) are hard to read in print. | Print one page to check. **Fix before delivery.** |
| Parameters | DIAMOnD α = 1, 5 folds, seed handling in diffusion and the Enrichr cutoff (adjusted p < 0.05) are spread over several paragraphs. | Add a small parameter table. |
| Limitations | The list is honest but not ranked. | Put the two most important first: diffusion times, then hub bias. |
| Author contributions | Blank on purpose. | Fill in. **Fix before delivery.** |
| Style | The Humanizer skill was not loaded when the text was rewritten. Its rules (no rule-of-three lists, no "not X but Y", no inflated words) were applied by hand with the `scientific-writing` skill. | Each author reads the text once to check that it sounds like the group. |

## 3. Slides

| Item | Issue | Action |
|---|---|---|
| Length | 26 slides for a 15-minute talk is about 35 s per slide. | Cut or move to backup: "Disease genes checked against HGNC", "Table 1" (the bar chart slide shows it), "Sarcoma". |
| Heat map | 20 × 6 cells with values; the values will not be readable on a projector. | Say the three key numbers aloud and let the colours carry the rest. |
| Title watermark | Transparency is set in the XML (22%). PowerPoint shows it; older LibreOffice and Google Slides import may show the emblem at full strength. | Check in the program used for the talk. **Fix before delivery.** |
| Speaker notes | Written for the authors, not as a script. | Rehearse once with a timer and cut the notes to three cues per slide. |
| References | 8.5 pt type. | Keep for completeness; do not stop on it. |
