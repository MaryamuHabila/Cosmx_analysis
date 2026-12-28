# CosMx SMI analysis: DRP-HCB Internship Programme 2026

Analysis of CosMx Spatial Molecular Imager (SMI) 6K-panel data from human aorta: a control slide (non-diseased supra-infrarenal abdominal aorta, 7 tissue sections), a thoracic aortic aneurysm (TAA) slide (6 tissue sections) and an abdominal aortic aneurysm (AAA) slide (6 tissue sections).

**Workbook (website):** https://maryamuhabila.github.io/Cosmx_analysis/

Intern: Maryamu Habila · Supervisor: Shaun Webb · Bioinformatics Core, University of Edinburgh
PhD supervisor: Tijana Mitic, Affiliation: Andrea Caporali

## Folders

The five folders follow the steps of the workbook; each holds one subfolder per page, with the scripts of that page (R scripts, Quarto pages `.qmd`, shell and Python scripts, configuration files).

| Folder | Subfolders (pages of the workbook) |
|---|---|
| `01_AtoMx_download/` | Control, TAA, AAA |
| `02_Loading_preQC_and_data_exploration/` | Control, TAA, AAA, TAA_set1 (first TAA CosMx run), TAA_set2 (Sec_001 removed) |
| `03_Quality_control/` | Control, TAA, AAA, TAA_set1 (first TAA CosMx run), TAA_set2 (Sec_001 removed) |
| `04_InSituType_unsupervised_clustering_and_cell_typing/` | Control, AAA, Combined Control and AAA, TAA_set2 (complete 6 tissue sections), Combined Control, TAA and AAA, TAA_set1 (first TAA CosMx run), TAA_set2 (Sec_001 removed), Combined TAA_set1 (first TAA CosMx run) Control and AAA, Combined TAA_set2 (Sec_001 removed) Control and AAA |
| `05_Differential_expression/` | Combined Control and AAA, Combined Control, TAA and AAA, Separate clustering and cell typing |

The rendered website is on the `gh-pages` branch. No data are stored in this repository; the paths to the data are set at the top of each script and in each `config_<study>.yaml`.


This repository holds the scripts as they were run, including the lncRNA probes. Version 2 of the workbook, without them: https://github.com/MaryamuHabila/Cosmx_analysis2 (website https://maryamuhabila.github.io/Cosmx_analysis2/).
