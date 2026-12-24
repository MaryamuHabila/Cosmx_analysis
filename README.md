# CosMx SMI analysis: DRP-HCB Internship Programme 2026

Analysis of CosMx Spatial Molecular Imager (SMI) 6K-panel data from human aorta: a control slide
(non-diseased supra-infrarenal abdominal aorta, 7 tissue sections), a thoracic aortic aneurysm (TAA) slide
(6 tissue sections) and an abdominal aortic aneurysm (AAA) slide (6 tissue sections).

**Workbook (website):** https://MaryamuHabila.github.io/Cosmx_analysis/

Intern: Maryamu Habila · Supervisor: Shaun Webb · Bioinformatics Core, University of Edinburgh
PhD supervisors: Tijana Mitic, Andrea Caporali

| Folder | Content |
|---|---|
| `Control/`, `TAA/`, `AAA/` | `scripts/`: download script, R scripts, configuration and helper functions; `workbook/`: the Quarto pages (.qmd) |
| `Differential_expression/` | R scripts and Quarto pages of the differential expression (with smiDE applied and without smiDE) |
| `docs/` | The rendered website (served by GitHub Pages) |

Steps: 01 AtoMx download · 02 Loading, pre-QC and data exploration · 03 Quality control ·
04 InSituType unsupervised clustering and cell typing · 05 Differential expression.
No data are stored in this repository; paths to the data are set in each `config_<study>.yaml`.
