

| Master Degree: Data Sciencea.y. 2026/2027 | 25 November 2026 |
| :----------------------------------------- | ---------------: |
| BIOINFORMATICS AND NETWORK MEDICINE        |                  |

Network-based disease gene prioritization and drug repurposing: a comparative multi-disease study

Simone Massinelli, Andrea Saccol (2268256), Elisa ...

GROUP \<GROUP_ID>

Delivered: 21 dicembre 2026

**ABSTRACT** 

Brief and clear paragraph: it should be a miniature of the manuscript including a brief description of scientific issue and aim, methods, main result, and conclusion.

**INTRODUCTION**

This section includes: the definition of the scientific issue; the summary of main results in the scientific literature (state of the art) and of the principles needed for the comprehension of the new hypothesis; the identification of the hypothesis, the disclosure of the relevance of the results and the overview of contents of following sections. In the introduction the aims of the study must be clearly stated. It does not include conclusions and recommendations.

**MATERIALS AND METHODS**

Describe in this section the experimental procedures and resources, data analysis procedures and statistical methods. Give enough detail to replicate the experiment but do not overwhelm the reader with too many details. For what concerns the specific work, please follow these main steps:

1. **PPI/functional Interaction/GDA data gathering and interactome reconstruction**  
   1. **Download binary interaction data** from   
      * BioGRID latest release to build the human interactome  
        * use “organisms” tab3 file, unzip and get “Homo sapiens” only  
        * filter out all non-human interactions, i.e., both “organism A” and “B” fields must be \= 9606 (Homo sapiens)  
        * keep only “physical” interactions” (“Experimental System Type” \= physical)

        

        

      * Reactome Functional Interactions ([https\://reactome.org/download-data](https://reactome.org/download-data)):  
        * Download the most recent usable file among those available (versions 202X)  
        * Use Gene1 Gene2 columns

		  
For all the interactomes, purge out redundant interactions and self loops and isolate the largest connected component (interactome LCCs).

2. **Gather gene-disease associations** (GDAs) from GeDiPNet selecting the diseases associated with each group:  
   * From [https\://gedipnet.bicnirrh.res.in/disease.php](https://gedipnet.bicnirrh.res.in/disease.php) download the complete GDA file (“All Matching (8805)”) or get the data from [https\://gedipnet.bicnirrh.res.in/api.php](https://gedipnet.bicnirrh.res.in/api.php)   
     * For each disease, GDAs are reported in the 2nd column, “Associated genes”:  
       * Report the number of genes associated to each disease  
       * verify on [HGNC](https://www.genenames.org/tools/multi-symbol-checker/) the correctness of gene names, report deviations and inconsistencies, resolve conflicting information.

       \* Note that gene symbols can be converted in any other ID type, and viceversa, by using the conversion tool at [https\://biit.cs.ut.ee/gprofiler/convert](https://biit.cs.ut.ee/gprofiler/convert) 

     

   3. **Compute and characterize the disease LCCs and their basic network measures in each interactome (BioGRID, Reactome)**

      * Check for the presence of disease genes in the LCCs of each interactome (got at point 1.1) and identify the disease interactomes by getting the interactions among disease genes

      * Summarize the Interactome and GDA-related data as in table 1

      * For each disease, compute the following network metrics on each node in the disease LCC and store the results accordingly:  
        * Node degree  
        * Betweenness centrality   
        * Eigenvector centrality   
        * Closeness centrality   
        * ratio Betweenness/Node degree

      * Only for the disease with the highest fraction of disease genes in the LCC (regardless of the interactome):  
        *  Report in a table the above network measures of the first 20 genes ordered for node degree from higher to lower, as in table 2  
        * Represent node degree and node betweenness in a scatterplot

*Table 1 Summary of GDAs and basic network data*

|                         |                    | BioGRID Interactome LCC size (19456, 998603\) |                                    |                                           | Reactome Interactome LCC size (nodes, links)  |                                    |                                           |
| :---------------------- | :----------------: | :-------------------------------------------: | :--------------------------------: | :---------------------------------------: | :-------------------------------------------: | :--------------------------------: | :---------------------------------------: |
| Disease name  (col. 1\) | Number of GDAs (2) | Number of GDAs present in the interactome (3) | LCC size of the disease module (4) | Percentage of GDAs in the disease LCC (5) | Number of GDAs present in the interactome (6) | LCC size of the disease module (7) | Percentage of GDAs in the disease LCC (8) |
| DISEASE 1               |        300         |                      267                      |                180                 |             67% (col.4/col.3)             |                       …                       |                 …                  |                     …                     |
| DISEASE 2               |         …          |                       …                       |                ...                 |                     …                     |                       …                       |                 …                  |                     …                     |
| ….                      |                    |                                               |                                    |                                           |                                               |                                    |                                           |

*Table 2 Main network metrics of the top 20 genes belonging to the disease with the highest fraction of disease genes in the LCC*

| Ranking | Gene name | Degree | Betweenness | Eigenvector centrality | Closeness centrality | ratio Betw./Degree |
| :------ | :-------- | :----: | :---------: | :--------------------: | :------------------: | :----------------: |
| 1       | EWSR1     |   91   |  0.138182   |        0.001465        |       0.296849       |       0.0015       |
| 2       | BRCA1     |   81   |  0.104515   |       0.0395061        |       0.284398       |       0.0013       |
| 3       | …         |   …    |      …      |           …            |          …           |         …          |

2. **Comparative analysis of the disease genes identification algorithms**

**For each disease:**

1. Use the following algorithms to infer and then validate (point 2.2) putative disease genes: 

   * DIAMOnD (python code available [here](https://github.com/dinaghiassian/DIAMOnD)), default parameters

     * Diffusion-based algorithm, diffusion times (arbitrary unit): t=\[1.0, 10.0\]

   2. Computational validation

      * For each interactome: perform a 5-fold cross validation in the following way: 

        * split the disease genes set *S0* into 5 subsets. 

        * For each fold, select one subset as probe set *SP* and the remaining four subsets as training set *ST*. 

        * For every fold, run both algorithms on the 2 interactomes using the training *ST* sets

        * Evaluate each run by checking how many genes from the **probe set**  *SP* appear in the algorithm’s output. 

        * IMPORTANT: in the Diffusion ranking you will find the seed genes (origin heat input=1) and the putative disease genes (origin heat input=0) predicted by the algorithm mixed together, because the ranking is based on the amount of heat at the end of the process: you need to exclude the seed genes from the test set (whilst, of course, retaining those from the probe set) before carrying out the cross validation (this is also valid for the output at point 3.1 if the best performing algorithm is Diffusion). 

      * Compute the following performance metrics for all the combinations algorithm/interactome/disease:

        * precision (average $\pm$ SD)

        * recall (average $\pm$SD)

        * F1-score (average $\pm$SD)

      * Provide the performance measures selecting the top X positions where X \= (1/5)n, and X \= n, with n=number of known GDAs (i.e., number of disease’s seed genes).

Note that, given the number of runs, this stage should be implemented using a batch script, and it is suggested to present the results for all the diseases summarising them using box plots or heatmaps in the main text of the report, whilst keeping the complete numerical tables in a supplementary file or in an appendix).

3. **Putative disease gene identification**

   1. According to the performance metrics obtained in the validation phase at point 2.2:

      * select the triplet (disease, algorithm, interactome) achieving the highest combined F1-score, defined as the average of the mean F1-scores obtained at the thresholds $X=(1/5)n$ and $X=n$ (where $n$ is the number of disease genes mapped in the interactome). 

      * Using this winning configuration, apply the algorithm to the full set of known GDAs (${S}_{0}$) as seed genes to predict new putative disease genes, and 

      * extract the top 100 ranked candidates.

   2. Enrichment analysis

      * perform the enrichment analysis (via [EnrichR](https://maayanlab.cloud/Enrichr/): GO-BP, GO-MF, GO-CC, Reactome and KEGG pathways) over the putative disease genes 

      * perform the enrichment analysis (via [EnrichR](https://maayanlab.cloud/Enrichr/): GO-BP, GO-MF, GO-CC, Reactome and KEGG pathways) for the original disease genes gathered at point 1.2

      * evaluate the overlap (if any) between enriched functions (i.e. terms associated with *adjusted p-value\<0.05*) of original disease genes and putative disease genes

4. **Drug repurposing**  
   1. Drug identification  
      * Select the first 20 putative disease genes in the ranking obtained at point 3.1  
      * Use DGIdb ([dgidb.org](https://dgidb.org)) latest “interactions.tsv” file to associate such 20 genes (column “gene\_name”) to approved drugs (column “drug\_name”, column “approved”=True) (access the db file manually or via API at your own convenience).  
      * Compile a ranking of identified drugs, starting with the drug associated with the most of the above 20 genes, moving downward.

      

   2. Clinical Trials validation

      * Take the first three drugs and for each of them taken individually check on [https\://clinicaltrials.gov](https://clinicaltrials.gov) if there are clinical trials testing the drug (search field: “other terms”) for the disease of interest (search field: “condition or disease”) and note the number of clinical trials, optionally reporting the title and ID (NCT…) of one of them that cites drug name and disease name.

5. ***OPTIONAL TASKS*** 

OPT1: Run PROCONSUL (temp=1 or best configuration of your choice) and compare top 20 genes with top 20 from the best performer algorithm chosen at point 3.1.

OPT2: Hypergraph analysis, details available soon.

**RESULTS AND DISCUSSION**

Describe the obtained results with the help of figures and tables, when needed. 

For each algorithm, report the performance metrics and justify your choice.

Provide a discussion of the results (e.g. interpretation, considerations, relationship of your findings with other published findings) and implications that can be drawn from your findings.

Example of possible figures: putative disease module (disease genes \+ putative disease genes).

**AUTHOR CONTRIBUTIONS**

Provide a short description of the contribution to the project of each author, for example: A.S.: data gathering; A.S., B.S., C.S.: algorithm implementation; A.S., B.S., C.S.: task x; B.S., C.S.: cross-validation; A.S., B.S., C.S.: writing—original draft preparation, A.S., B.S.: writing—review & editing, 

**REFERENCES**

Use the following format:

Author A, et al.. Title. Journal name, year; volume number: from page-to page. DOI. PMID.

example:

Einstein A. Time, space, and gravitation. Science, 1920; 51(1305): 8-10. doi: 10.1126/science.51.1305.8. PMID: 17820331\.

**FURTHER INSTRUCTIONS (do not include this section in the report)**

Produce a short report (up to 6 pages, please use Arial text size from 9 to 11\) following the above guidelines and this template. 

Please specify the used programming language, the available functions and, if necessary, those implemented. Do acknowledge any source you used, such as software code, third party figures, cited text and articles, contribution by non-authors, etc.

**Project evaluation criteria**

The mark will be based on the clarity of writing, accuracy of the methods’ description, completeness, and appropriate presentation of results (including quality of figures and tables, that must have self-explanatory captions), appropriate discussion of the outcome of comparisons, overall structure and format of the report.

**Submission procedure**

Each group will submit to [manuela.petti@uniroma1.it](mailto:manuela.petti@uniroma1.it) and [paolo.tieri@uniroma1.it](mailto:paolo.tieri@uniroma1.it) an email stating in the Subject field: *BNM 2026 project group \<nn\>*, where \<nn\> is the two-digit group number and with all the co-authors in cc, and attaching two files: 

1. a PDF file containing the report; 

2. a compressed archive (zip, rar, 7z) containing, coherently divided by typology in subfolders, the software code used to perform the analyses, the full results, and, if present/appropriate/of interest, intermediate results or other relevant material (unedited figures, raw output files, etc). Do not include downloaded data in the archive. Please manage and check the final dimensions of the email, if larger than 10MB use a file sender (FileSender, WeTranfer, etc.).

The attached files must be named according to the following scheme:

BNM\_proj\_group\_\<nn\>.\<ext\>, 

where \<ext\> is either ‘pdf’ or {‘zip’\|‘rar’\|‘7z’}, e.g. BNM\_proj\_group\_01.pdf

| Delivery date deadline: Thu. 18 January 2027 h 23:59 |
| :---- |

