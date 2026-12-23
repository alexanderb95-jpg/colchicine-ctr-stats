# STUDY-21-001175 — Colchicine CTR Statistical Outputs

Public companion site for the Colchicine pilot trial (Protocol 2101175). Tables 3 to 8 and Figures 1 to 4 on the results page have the same numbers and content as in the paper. Items marked S are supplementary.

## Live pages

| Page | URL |
|------|-----|
| **Statistical results (methods, tables, figures)** | https://alexanderb95-jpg.github.io/colchicine-ctr-stats/ |
| **Main results and full R code** | https://alexanderb95-jpg.github.io/colchicine-ctr-stats/statistical-analysis.html |
| **R script (download, full code)** | https://github.com/alexanderb95-jpg/colchicine-ctr-stats/blob/main/colchicine_ctr_statistical_code.R |
| **Source R Markdown** | https://github.com/alexanderb95-jpg/colchicine-ctr-stats/blob/main/CTR_Submission_Results_Protocol2101175.Rmd |

## Render modes

One R Markdown source (`CTR_Submission_Results_Protocol2101175.Rmd`) supports two outputs via `params$public_site`:

| Mode | Command | Output | Contents |
|------|---------|--------|----------|
| **Public GitHub Pages** | `Rscript scripts/render_public_site.R` | `index.html` | The paper's analyses in the paper's order, then supplementary output |
| **Full CTR manuscript** | `rmarkdown::render("CTR_Submission_Results_Protocol2101175.Rmd", output_file = "CTR_Submission_Results_Protocol2101175.html")` | `CTR_Submission_Results_Protocol2101175.html` | Public content plus abstract, lessons learned, trial/drug info, discussion, acknowledgments, references |

Narrative sections excluded from the public site live under `sections/` and are included only when `public_site = FALSE`.

## Repository contents

- `index.html` — slim public stats companion (GitHub Pages root)
- `CTR_Submission_Results_Protocol2101175.Rmd` — source R Markdown for all tables/figures
- `sections/` — narrative CTR sections (abstract, discussion, back matter, etc.)
- `scripts/render_public_site.R` — one-command public-site knit; also writes the results summary on the code page
- `scripts/protocol2101175_redcap_helpers.R` — REDCap helper functions used by the R Markdown
- `colchicine_ctr_statistical_code.R` — concatenated helpers + all R chunks
- `scripts/extract_stats_code.py` — rebuild `colchicine_ctr_statistical_code.R` from the Rmd

## Trial context

- Protocol STUDY-21-001175 (IND 156493), v3.0 (22 May 2023)
- NCT05279690
- Cohort 1 low dose: colchicine 0.6 mg orally twice daily, planned to continue beyond 2 weeks (original schedule, n = 7) or for 2 weeks (amended schedule, n = 4)
- Primary endpoint: one-sided one-sample *t*-test at the protocol threshold of α = 0.025 (Section 12.4). Not met (p = 0.028). A threshold of 0.05 was applied post hoc.
- Sensitivity analyses are post hoc

Place the REDCap export at `data/clinical/protocol_2101175/ProtocolNo2101175PRM_DATA_2026-05-18_2135.csv` and the REDCap label script (`ProtocolNo2101175PRM_R_2026-05-18_2135.r`) in the repository root before knitting. The trial data export is **not** in this repository.

## Rebuild public site

```bash
# Requires local REDCap CSV (see path above)
Rscript scripts/render_public_site.R
python3 scripts/extract_stats_code.py
```

## Rebuild full CTR HTML (internal)

```r
rmarkdown::render(
  "CTR_Submission_Results_Protocol2101175.Rmd",
  output_file = "CTR_Submission_Results_Protocol2101175.html",
  params = list(public_site = FALSE)
)
```
