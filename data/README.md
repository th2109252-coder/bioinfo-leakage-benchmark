# Real datasets (public GEO cohorts)

Downloaded 2026-12-28 from NCBI GEO FTP, no login, zero cost. Series-matrix
files are cached here but gitignored (`data/*.gz`); re-download from the URLs
below to reproduce.

| Accession | Cohort | n | Probes (p) | Label used | Pos/Neg | Batch metadata |
|---|---|---|---|---|---|---|
| GSE2034 | Breast cancer, lymph-node-negative (Wang et al. 2005) | 286 | 22,283 (GPL96) | `bone relapses (1=yes, 0=no)` | 69 / 217 | none in series matrix |
| GSE7390 | Breast cancer, TRANSBIG validation (Desmedt et al. 2007) | 198 | 22,283 (GPL96) | `e.rfs` relapse-free-survival event indicator | 91 / 107 | `hospital`: GUY 36, IGR 50, JRH 24, KAR 51, RH 37 |

URLs:
- https://ftp.ncbi.nlm.nih.gov/geo/series/GSE2nnn/GSE2034/matrix/GSE2034_series_matrix.txt.gz (14 MB)
- https://ftp.ncbi.nlm.nih.gov/geo/series/GSE7nnn/GSE7390/matrix/GSE7390_series_matrix.txt.gz (24 MB)

Processing notes (declared in `src/run_real_data.py`):
- GSE2034 values are on raw intensity scale → `log2(x+1)` applied (fixed,
  unsupervised, per-value transform; cannot leak label information).
- GSE7390 values are already on a log scale → used as-is.
- Probes with any missing value dropped (none dropped in either dataset;
  p = 22,283 retained in both).
- GSE7390 label caveat: `e.rfs` is the event indicator of a censored
  time-to-event endpoint used as a binary label. Patients censored early
  without an event are labelled negative. This is a known simplification;
  it affects the honest AUC level (likely downward) but applies identically
  to honest and leaky pipelines, so the inflation contrast remains valid.
- Dataset selection: the first two candidates tried (GSE2034, GSE7390) both
  downloaded and parsed successfully and were both kept. No dataset was
  tried and dropped; no selection was made after seeing results.
- GSE2034 has no batch/site field in its series matrix, so the
  leave-one-batch-out contrast (d) is reported for GSE7390 only
  (leave-one-hospital-out), and stated as unavailable for GSE2034.

## Expansion cohorts (2026-12-28, JBI strengthening)

Inclusion criteria declared before running any leakage contrast on new
cohorts: public GEO series-matrix downloadable without login, file
<100 MB, binary label parseable from sample characteristics, n>=100,
>=20 samples per class, different disease/task from existing breast
cohorts preferred. Candidates attempted in order and disposition:

| Accession | Disease/task | Disposition |
|---|---|---|
| GSE39582 | Colon cancer | Excluded before download: series matrix 172 MB exceeds declared <100 MB limit |
| GSE31210 | Lung adenocarcinoma relapse | **Included**: tumor samples n=226, relapse 64/162, GPL570 |
| GSE15459 | Gastric cancer | Downloaded (42 MB); excluded: no outcome label in series-matrix characteristics |
| GSE16757 | Hepatocellular carcinoma | Downloaded (6.8 MB); excluded: no outcome label in series-matrix characteristics |
| GSE48060 | Myocardial infarction recurrent events | Downloaded (16 MB); excluded: n=52 and only 5 recurrent-event cases, fails n/class criteria |
| GSE81540 | Pancreatic islet RNA-seq | Excluded: series-matrix URL returns 404 (no matrix file) |
| GSE60450 | Lactation RNA-seq | Excluded: series matrix is a 2.6 KB stub (counts only in supplementary files; also non-disease task) |
| GSE17536 | Colon cancer overall death | **Included**: n=177, death 73/104, GPL570 |
| GSE19188 | NSCLC tumor vs healthy | **Included**: n=156, tumor 91 / healthy 65, GPL570 |

URLs follow the same pattern:
https://ftp.ncbi.nlm.nih.gov/geo/series/GSE31nnn/GSE31210/matrix/GSE31210_series_matrix.txt.gz
https://ftp.ncbi.nlm.nih.gov/geo/series/GSE17nnn/GSE17536/matrix/GSE17536_series_matrix.txt.gz
https://ftp.ncbi.nlm.nih.gov/geo/series/GSE19nnn/GSE19188/matrix/GSE19188_series_matrix.txt.gz
(and analogously for the excluded downloads, which are cached locally but
gitignored like all data/*.gz).

Processing (declared in src/run_expanded.py): label fields are
`relapse` (GSE31210, primary-tumor samples only; 20 normal-lung samples
excluded by tissue field), `overall_event (death from any cause)`
(GSE17536), `tissue type` (GSE19188). Scale rule: if max value >100 the
matrix is treated as raw intensity and log2(x+1) applied, else used as
log-scale as-is; probes with any missing value dropped. No cohort was
dropped after seeing leakage results; exclusions above are on
availability/label/size criteria only.
