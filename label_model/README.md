# Early-entry label model

This optional analysis requires an authorized, row-ordered extract of the private survey and trajectory records. The public trajectory file alone lacks the original labels, questionnaire scores and fitted speed hinges. This directory contains only the estimator and its documentation. It does not identify which input version an earlier execution read.

## Run privately

Use Python 3.11.8 in a separate environment. From the repository root run

```sh
python -m pip install -r label_model/requirements.txt
python label_model/reconstruct.py "$PRIVATE_CSV" --out "$NEW_PRIVATE_DIRECTORY"
```

Set the two environment variables to a readable input CSV and a new output directory under an existing private parent. Both paths must be outside the repository. The program reads local files only. Use `--detail` to retain compressed draw-level files for authorized review. Use `--draws 20` for a smoke test and omit that option for the 2,000-draw analysis. Use a new output directory for each run.

**Keep all files private, including summary tables.** Omitting individual positive cases can reveal information even in aggregate results. Use access-controlled storage and keep the input, output and correspondence between rows and drivers outside version control.

## Input schema

Provide a UTF-8 comma-separated file with this exact header and one row per driver.

```csv
Y,A3,hinge_s,ttsl_v4_s,ttsl_v5_s,provisional
```

| Field | Meaning |
| --- | --- |
| Y | Original binary early-entry label, encoded as 0 or 1. Signal phase is unobserved. |
| A3 | Numerically coded comfort with driving an automated vehicle, integer 0–4. |
| hinge_s | Nonnegative latency in seconds to the slope change from the historical piecewise-linear speed fit, measured from the first retained sample. |
| ttsl_v4_s | Initial projected time to the stop line in seconds from the earlier input. Leave its one missing field empty. |
| ttsl_v5_s | Complete later version of the same measure. Positive and identical to every observed v4 time. |
| provisional | 1 for each of the two provisional questionnaire links and 0 otherwise. |

Use full stored precision. Historical initial time uses the first rounded position in feet and speed in mph, calculated as `(position_ft - 1074) / (1.46667 * speed_mph)`. Use the archived fitted hinge, which differs from the acceleration-based slowing event. Preserve the original ascending driver order in the linked extract. Verify uniqueness and alignment before removing identifiers. The program cannot check linkage or sort anonymous rows. Row order affects the seeded draws. Both versions must describe the same drivers and differ only in the single missing time. The analysis requires two classes and nonconstant predictors in each full scenario.

## Computation

The two primary analyses use the earlier and later times. For each version the script also exchanges only the two provisional comfort scores, then separately excludes both provisional records. For the earlier version it omits each positive case in turn. The suffix in `v4_omit_positive_k` is the one-based rank of that case among positives in input order.

For each scenario the procedure first applies any exclusions, imputes a missing time with the remaining observed median and standardizes the three predictors using their full-scenario means and population standard deviations. It holds predictor choice, hinge locations and scales fixed across resamples. NumPy PCG64 restarts at seed 42 for each scenario. Each unstratified draw samples as many rows as the retained cohort, with replacement. Single-class draws are skipped and counted. Statsmodels minimizes the summed negative logistic log likelihood with an L1 penalty of 0.1 on all coefficients, including the intercept, and a limit of 1,000 iterations.

## Private outputs

- `scaling.csv` reports retained and positive counts, any imputation median, means and population standard deviations.
- `full_sample.csv` gives an additional fit on each full scenario. These estimates are separate from bootstrap medians.
- `diagnostics.csv` counts attempted, skipped, failed and converged draws. Warnings can overlap those counts. A sparse draw contains at most two distinct positive drivers. The maximum absolute L1 score-condition violation treats coefficients of magnitude at most 1e-10 as zero. Inspect residuals above 1e-4, optimizer problems and discrepancies between inclusion filters before interpreting results.
- For the two primary versions only, the script tests strict separation on the full design and every two-class draw. A linear program checks whether all signed margins can reach one. This checks strict separation only. Separated draws remain eligible. Blank separation fields indicate an untested case.
- `summaries.csv` gives medians and 2.5th and 97.5th percentiles under the historical nonmissing-intercept filter and the finite, converged filter. The `exp` columns use exponentiation before percentile interpolation. They describe baseline odds at the predictor means for the intercept and odds ratios per standard deviation for slopes. The ranges condition on the selected inputs and cannot quantify uncertainty in the archived labels.
- `environment.json` records versions, settings and input and script digests. It is written last. A partial directory without this file is incomplete.
- Optional `*.csv.gz` files give coefficients, status, optimizer iterations, warning and exception types, trimming, score residuals and sampled indices. Indices are zero-based within the retained scenario in input order. The same index can refer to different drivers after exclusions.
