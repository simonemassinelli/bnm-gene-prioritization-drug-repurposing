# Network-based disease gene prioritization and drug repurposing

A comparative multi-disease study for the **Bioinformatics and Network Medicine** course (Master's Degree in Data Science, a.y. 2026/2027).

We compare two algorithms for predicting disease genes on two human interactomes and 20 diseases. We then use the best-performing combination of disease, algorithm and interactome to predict new disease genes and identify drugs that could be repurposed.

The full requirements are in the [project brief](docs/BNM_project_ay_26_27.md).

## Repository structure

```text
.
├── environment.yml     # Conda environment "bnm"
├── config.py           # Group info, folder and file paths, parameters
├── bnm_utils.py        # Loaders shared by the step 2, 3, 4 and OPT1 notebooks
├── 1_0_download.py         # Step 1.0: check or download raw datasets into data/raw/
├── 1_1_clean.py            # Step 1.1: interactome LCCs
├── 1_2_gda.py              # Step 1.2: disease genes checked against HGNC
├── 1_3_lcc_analysis.ipynb              # Step 1.3: LCC analysis, disease modules, Tables 1 and 2
├── 2_algorithm_comparison.ipynb        # Step 2: 5-fold CV for DIAMOnD and heat diffusion
├── 3_disease_gene_identification.ipynb # Step 3: top 100 candidates and Enrichr enrichment
├── 4_drug_repurposing.ipynb            # Step 4: DGIdb ranking, ClinicalTrials.gov, hypergraph centrality
├── opt1_proconsul.ipynb                # OPT1: PROCONSUL vs. DIAMOnD top-20 comparison
├── opt2_hypergraph.ipynb               # OPT2: Reactome pathway hypergraph analysis
├── figure_for_report.ipynb             # Figures and tables of the report and slides, from results/ only
├── data/
│   ├── malattie_geni.csv   # The 20 diseases and their gene counts
│   ├── raw/                # Downloaded files, ignored by Git (see "Data setup")
│   └── clean/              # Written by 1_1_clean.py and 1_2_gda.py
├── results/            # <task>/ tables and figures of each step; report_slide/ for the report and slides
└── docs/               # Project brief and report notes
```

## Setup and run

Create the conda environment once (Miniforge):

```bash
mamba env create -f environment.yml
```

Then register the Jupyter kernel once. It fixes `PYTHONHASHSEED=44`, so Python sets keep the same order in every run. DIAMOnD and PROCONSUL break p-value ties in set order, so without this their rankings can change from run to run. `environment.yml` sets the same variable for `conda activate bnm`, and `config.py` warns when it is missing.

```bash
conda run -n bnm python -m ipykernel install --user --name bnm --display-name "Python (bnm, PYTHONHASHSEED=44)" --env PYTHONHASHSEED 44
```

Then, after placing the data as described in "Data setup", run the steps from the project root in this order:

```bash
conda activate bnm
python 1_0_download.py --check   # or omit --check to download missing raw files
python 1_1_clean.py
python 1_2_gda.py
jupyter nbconvert --to notebook --execute --inplace 1_3_lcc_analysis.ipynb
jupyter nbconvert --to notebook --execute --inplace 2_algorithm_comparison.ipynb
jupyter nbconvert --to notebook --execute --inplace 3_disease_gene_identification.ipynb
jupyter nbconvert --to notebook --execute --inplace 4_drug_repurposing.ipynb
jupyter nbconvert --to notebook --execute --inplace opt1_proconsul.ipynb
jupyter nbconvert --to notebook --execute --inplace opt2_hypergraph.ipynb
jupyter nbconvert --to notebook --execute --inplace figure_for_report.ipynb
```

`figure_for_report.ipynb` reads only the CSV files in `results/` and writes every figure (PDF and PNG) and table (CSV and LaTeX) shown in the report and in the slides to `results/report_slide/`, with one colour scheme. It takes seconds, so anyone can redraw the figures without re-running the analysis. `report/build_report.py` and `slides/build_slides.py` take their figures and tables from there.

### Report (local LaTeX)

The report is built locally with TeX Live (LuaLaTeX, through `latexmk`); it is not on GitHub.

1. Redraw figures and tables: `jupyter nbconvert --to notebook --execute --inplace figure_for_report.ipynb`.
2. Copy them into the report: `python report/build_report.py`.
3. Compile: `cd report && latexmk main.tex`. The PDF is `report/main.pdf`; `latexmk -c` removes the build files.
4. Edit and preview in VS Code: open the project folder from WSL (`code .`), open `report/main.tex`, and use the LaTeX Workshop extension. Saving rebuilds the PDF, and **View LaTeX PDF** opens it next to the source.

The notebooks select the `bnm` kernel, Python (bnm, PYTHONHASHSEED=44), on their own. In Jupyter or VS Code, choose that kernel, not the plain "Python 3" one.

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

## Data setup

Downloaded files go in `data/raw/`. Git ignores this folder, and downloaded data must also be left out of the submission archive. Each team member downloads the files and places them as shown below.

```text
data/raw/
├── biogrid/    BIOGRID-ORGANISM-LATEST.tab3.zip
│               BIOGRID-ORGANISM-Homo_sapiens-5.0.264.tab3.txt
├── reactome/   FIsInGene_09092026_with_annotations.txt.zip
│               FIsInGene_09092026_with_annotations.txt
│               ReactomePathways.gmt.zip
├── gedipnet/   filtered_diseases.tsv
└── hgnc/       hgnc_complete_set.txt
```

Run `python 1_0_download.py` to fetch BioGRID, Reactome FI, Reactome GMT, and HGNC into `data/raw/` (or `python 1_0_download.py --check` to verify existing files). `filtered_diseases.tsv` must be exported manually from GeDiPNet. Scripts read these locations from `config.py` (`DISEASES_CSV`, `BIOGRID_HUMAN_FILE`, `REACTOME_FI_FILE`, `REACTOME_GMT_ZIP`, `GEDIPNET_FILE`, and `HGNC_FILE`). If BioGRID or Reactome publish a newer release, update `BIOGRID_RELEASE` or `REACTOME_FI_VERSION` in `config.py`.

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

Group 03 plans to deliver on **21 December 2026**. The deadline is **18 January 2027, 23:59**. Submit both files (names and dates are also in `config.py`):

- `BNM_proj_group_03.pdf`: a report of up to 6 pages, in Arial 9–11 pt, following the template in the brief.
- `BNM_proj_group_03.zip` (or `.rar` / `.7z`): code, full results and any relevant intermediate material, organised into subfolders by type.

The report must state the programming language and functions used, and acknowledge all sources, including third-party code. See the brief for the email submission instructions.
