# Conditional timing analysis

This optional analysis fits a timing distribution to the first qualifying slowing event on each completed search grid. It uses the rounded public trajectories and the measurement functions in `../core/confirmation.py`. The JSON output contains aggregate statistics only.

## Run from the project root

Use a fresh Python 3.11 or 3.12 environment. Supply the pinned public CSV through `--input`.

```sh
python -m pip install -r timing/requirements.txt
python timing/timing.py --input data/trajectories.csv --output results/check --check-only
python timing/timing.py --input data/trajectories.csv --output results/m1 --model M1 --retry
python timing/timing.py --input data/trajectories.csv --output results/m2 --model M2 --retry
```

The quick check needs only NumPy and SciPy. It validates the trajectory checksum and grid coverage, then compares cumulative log normalization with direct SciPy density sums at four starting points for each model. The primary rule should yield 31 events with a median of 4.2 s, an interquartile range of 3.4 s and a maximum of 8.1 s. The check writes `check.json`. Each fit writes `fit.json`. Choose a new output directory for each specification. Sampling can be slow, especially for M2. A C++ compiler helps PyTensor accelerate the calculations.

## Models and input rules

The default rule is `P`. Each driver with a primary event contributes one event on a grid from sample 11 through the inclusive window endpoint minus five samples, at ten samples per second. We condition on the event being available and on that completed grid. The missing event contributes no censoring term. For sensitivity runs, pass `--rule R7`, `--rule D075` or `--rule M8`. These timing fits keep the same 31 drivers. M8 reserves eight samples for confirmation, shortening each grid by 0.3 s.

M1 uses a log-normal density evaluated in seconds. M2 adds two such densities with weights π and 1 − π. Each kernel includes the reciprocal-time factor. For each driver, divide the kernel value at the observed event by its sum over that driver's grid. In M2 the sum uses the entire mixture.

Under the default prior P0, the means of log time have normal priors with mean zero and standard deviation 2. The standard deviations of log time have half-normal priors with scale 1. M2 orders its two locations, includes the twofold density normalization and assigns π a Beta(2, 2) prior. The option `--prior P1` changes these three settings to 4, 2 and Beta(1, 1).

## Sampling and interpretation

Four dispersed PyMC chains run sequentially. Each uses 2,000 warmup and 2,000 retained draws, a target acceptance probability of 0.95 and maximum tree depth 12. With `--retry`, a failed diagnostic check triggers one fresh attempt with 4,000 draws of each kind and target 0.99. The attempts remain separate. The default seed is 20260916. Set `--seed` to change it. The retry and predictive checks use the base seed plus one and two, respectively.

A fit requires zero retained divergences, maximum rank and folded split R-hat of 1.01 or less, and bulk and tail effective sample sizes of at least 400 for parameters and joint log likelihood. Each chain needs an energy Bayesian fraction of missing information of at least 0.3 and maximum-depth saturation below 1%. The maximum Monte Carlo standard error for the mean grid cumulative distribution function (CDF) and, in M2, mean component responsibilities must be at most 0.01. Errors use the larger estimate from within-chain batches of 50 and 100 draws.

Read `status` before interpreting a fit. An `unsupported` result reports diagnostics only. Divergences prevented a reliable comparison of M1 and M2 in the original analysis. A successful fit here alone cannot establish driver groups or a warning threshold.

For a supported fit, 500 evenly spaced draws per chain generate 2,000 replicated event vectors with one event on each eligible grid. The maximum absolute difference between the empirical and mean grid CDFs is evaluated for both observed and simulated events at the same parameter draw. The report also compares medians, interquartile ranges and extremes. Quantile arrays give the 2.5th, 50th and 97.5th percentiles. Each exceedance proportion has a separate precision flag using the 0.01 benchmark. A constant indicator has an undefined error, recorded as `null`.

This is a fresh full-data analysis. Monte Carlo results may vary with the software environment and input precision. It omits leave-one-driver-out refits, the additional center–gap fit and individual classifications.

## Example with the rounded trajectories

The [M1 example](example_m1.json) records a complete run of the command above with the default seed. The first attempt had one retained divergence. The prescribed retry passed the fit checks. Across 2,000 replicated vectors the median of the maximum event times was 10.6 s, compared with an observed maximum of 8.1 s. The discrepancy exceedance estimate had a Monte Carlo standard error of 0.0112, above the 0.01 precision target. The file preserves the precision flag for every comparison. Use it to inspect the calculation and diagnostics. Independent runs can give different draws.
