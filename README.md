# Network-based disease gene prioritization and drug repurposing

A comparative multi-disease study for the **Bioinformatics and Network Medicine** course (Master's Degree in Data Science, a.y. 2026/2027).

We compare two algorithms for predicting disease genes on two human interactomes and 20 diseases. We then use the best-performing combination of disease, algorithm and interactome to predict new disease genes and identify drugs that could be repurposed.

The full requirements are in the [project brief](docs/BNM_project_ay_26_27.md).

## Repository structure

```text
.
├── data/
│   └── malattie_geni.csv         # Diseases and number of associated genes
├── docs/
│   ├── BNM_project_ay_26_27.md   # Project brief and report template
│   └── Scentific_writing.pdf     # Seminar slides on scientific writing
└── README.md
```

The analysis code and results have not been added yet.

`malattie_geni.csv` has two columns: `Malattia` (disease name) and `Numero Geni` (number of associated genes).

## Data sources

Table 1 lists the main external data sources. The workflow below also uses Enrichr and ClinicalTrials.gov.

**Table 1** Main external data sources and their use in the project

| Source | Used for |
| :--- | :--- |
| [BioGRID](https://thebiogrid.org) | Human physical interactions (latest release, "organisms" tab3 file) |
| [Reactome](https://reactome.org/download-data) | Functional interactions (most recent usable file) |
| [GeDiPNet](https://gedipnet.bicnirrh.res.in/disease.php) | Gene-disease associations (GDAs) |
| [HGNC](https://www.genenames.org/tools/multi-symbol-checker/) | Gene symbol checks |
| [DGIdb](https://dgidb.org) | Drug-gene interactions (latest `interactions.tsv`) |

Save downloaded files in `data/raw/`. Git ignores this folder, and downloaded data must also be left out of the submission archive.

## Workflow

1. **Data and networks**
   - Build the BioGRID and Reactome interactomes. For BioGRID, keep only physical interactions where both organisms are human (9606).
   - Remove redundant interactions and self-loops, then isolate each interactome's largest connected component (LCC).
   - Collect the GDAs for each disease and check the gene symbols with HGNC.
   - Find each disease's LCC in both interactomes. For every node in it, compute degree, betweenness, eigenvector and closeness centrality, and the betweenness/degree ratio.
2. **Algorithm comparison**
   - Run [DIAMOnD](https://github.com/dinaghiassian/DIAMOnD) with default parameters and a diffusion-based algorithm with times `t = 1.0` and `t = 10.0`.
   - Run 5-fold cross-validation for every disease and interactome. In the diffusion rankings, exclude the training seed genes but keep the probe genes.
   - Report precision, recall and F1-score (mean ± SD) for the top `n/5` and top `n` positions, where `n` is the number of seed genes.
3. **New disease genes**
   - Choose the disease, algorithm and interactome with the highest average of the mean F1-scores at `n/5` and `n`. For this choice, the brief defines `n` as the number of disease genes mapped in the interactome.
   - Run that configuration with all known disease genes as seeds and keep the top 100 candidates. If it uses diffusion, exclude the seed genes from the ranking.
   - Use [Enrichr](https://maayanlab.cloud/Enrichr/) (GO-BP, GO-MF, GO-CC, Reactome and KEGG) to analyse the original and predicted genes separately. Compare the terms with an adjusted p-value below 0.05.
4. **Drug repurposing**
   - Use DGIdb to find approved drugs for the top 20 candidates. Rank the drugs by how many of these genes they are associated with.
   - Search [ClinicalTrials.gov](https://clinicaltrials.gov) for trials that test each of the top three drugs for the selected disease, and record the number of trials.

**Optional:** compare the top 20 genes from PROCONSUL with those from the best algorithm, and carry out a hypergraph analysis (details to be announced in the brief).

## Deliverables

Submit both files by **18 January 2027, 23:59**, replacing `<nn>` with the two-digit group number:

- `BNM_proj_group_<nn>.pdf`: a report of up to 6 pages, in Arial 9–11 pt, following the template in the brief.
- `BNM_proj_group_<nn>.zip` (or `.rar` / `.7z`): code, full results and any relevant intermediate material, organised into subfolders by type.

Follow the [scientific writing slides](docs/Scentific_writing.pdf) for the report's style, figures and tables. Where they differ from the brief, follow the brief.

The report must state the programming language and functions used, and acknowledge all sources, including third-party code. See the brief for the email submission instructions.
