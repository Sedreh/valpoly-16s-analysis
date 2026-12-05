# valpoly-16s-analysis

**Added diagnostic information from 16S rRNA amplicon sequencing beyond ePCR/Sanger in normally sterile-site specimens**


Analysis code (R Markdown) for the VALPOLY manuscript, target journal *Clinical Microbiology and Infection*.
This repository holds **code only**. No patient data, identifiers or rendered outputs belong here.

## Notebook order

| Order | File | Content |
|---|---|---|
| 1 | `VALPOLY_Section1_2.Rmd` | Cohort, data loading, diagnostic performance vs ePCR (Sections 1 and 2) |
| 2 | `VALPOLY_Section3_polymicrobial.Rmd` | Polymicrobial specimens: reference recovery and taxonomic resolution |
| 3 | `VALPOLY_Section4_Expert_evaluation.Rmd` | Expert clinical adjudication, agreement (Fleiss' kappa) |
| 4 | `VALPOLY_Section5_decontamination_effect.Rmd` | Effect of microDecon/decontam on diagnostic detections |
| 5 | `VALPOLY_06_taxonomic_landscape_CMI_FINAL.Rmd` | Taxonomic landscape and determinants of clinical relevance |
| 6 | `VALPOLY_07_pathogen_distribution_complexity_CMI_FINAL.Rmd` | Distribution of adjudicated pathogens, infection complexity |
| 7 | `VALPOLY_08_context_incremental_value_FROZEN.Rmd` | Exploratory clinical-context analysis (136 curated specimens) |

Later notebooks reuse objects created by earlier ones (for example `dir_tab`, `dir_fig`, bridge `.rds` files), so run them in this order.

## Data and identifiers

Input data stay on institutional storage. Paths are set in each notebook's `params` / path variables and point to local folders.
No identifier file is used. Where a chunk needs a specimen's laboratory accession, it looks it up from the study
SampleID with `accession_for_sample()` (defined in `VALPOLY_Section1_2.Rmd`), so no accession number or patient name is written in the code.

`.gitignore` blocks data and output formats (`.tsv`, `.csv`, `.xlsx`, `.rds`, rendered `.html`/`.docx`/figures).
Do not force-add them. If something sensitive is ever committed, deleting it in a later commit is not enough: it stays in the history.

## Output folders: previous results are never overwritten

- `out_dir` (YAML params of `VALPOLY_Section1_2.Rmd`) = the **previous** results folder. It is only read.
- `new_out_dir` = the **new** results folder. Every table, figure, audit file and bridge `.rds` of a run is written here.
  The notebook stops if `new_out_dir` is the previous folder or inside it.
- `prev_path()` reads a file from the new folder if it exists, otherwise from the same place in the previous folder
- `curated_input()` reads hand-curated inputs (manual Table 2 calls, 71-specimen metadata, reviewed trait list) **always** from the previous folder and checks required columns, so an automatic file with the same name in the new folder is never used by mistake.
  (hand-curated inputs such as the manual Table 2 calls). Each such read is logged in `inputs_read_from_previous_results.tsv`.
- `check_prev_untouched()` (end of notebook 06) stops if any file in the previous folder was added or changed during the run.

## Final figures and tables

All final CMI figures and tables are copied into one folder, `FINAL_CMI_figures_tables/` inside `new_out_dir`
(subfolders `Main/` and `Supplementary/`, plus `MANIFEST.tsv` listing each file and the notebook that made it).
To put it elsewhere, set `final_dir` in the YAML `params` of `VALPOLY_Section1_2.Rmd`.
Notebooks register their outputs with `save_final()`; working, audit and source-data files stay in `tables/` and `figures/`.

## Version workflow

- `v1.0-baseline` is the first version of the code as received (identifiers removed). It never changes.
- After each change: `git add <files>` → `git commit -m "what changed and why"` → `git push`.
- Tag milestones, for example `git tag -a v1.1-submission-CMI -m "Code as submitted to CMI"` then `git push --tags`.
- Compare any version with the baseline: `git diff v1.0-baseline -- VALPOLY_Section4_Expert_evaluation.Rmd`.
