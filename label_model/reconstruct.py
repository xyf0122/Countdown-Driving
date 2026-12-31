"""Reconstruct the penalized early-entry label model from an authorized private CSV."""
import argparse
import csv
import hashlib
import io
import json
import os
import platform
import warnings
from collections import Counter
from pathlib import Path

# Match the numerical reference environment before importing numerical libraries.
for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "VECLIB_MAXIMUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
import pandas as pd
import scipy
import sklearn
import statsmodels
import statsmodels.api as sm
from scipy.optimize import linprog
from scipy.special import expit
from sklearn.preprocessing import StandardScaler

COLUMNS = ["Y", "A3", "hinge_s", "ttsl_v4_s", "ttsl_v5_s", "provisional"]
PREDICTORS = ["A3", "hinge_s", "ttsl_s"]
TERMS = ["const", *PREDICTORS]
SEED, PENALTY, MAXITER = 42, 0.1, 1000


def load_records(raw):
    """Validate a row-ordered, numeric projection of the two linked input versions."""
    rows = csv.reader(io.StringIO(raw.decode("utf-8-sig")), strict=True)
    if next(rows, None) != COLUMNS:
        raise ValueError("Expected the six columns in README.md, in that order.")
    for number, row in enumerate(rows, 2):
        if len(row) != len(COLUMNS):
            raise ValueError(f"Wrong field count on line {number}.")
    df = pd.read_csv(io.BytesIO(raw), dtype=float, keep_default_na=False,
                     na_values=[""], skip_blank_lines=False)
    if not np.isfinite(df.drop(columns="ttsl_v4_s").to_numpy()).all():
        raise ValueError("Only ttsl_v4_s may be missing. All other values must be finite.")
    if not df.Y.isin([0, 1]).all() or min((df.Y == j).sum() for j in (0, 1)) < 2:
        raise ValueError("Expected binary labels and at least two observations per class.")
    if not df.A3.isin(range(5)).all() or (df.hinge_s < 0).any() or (df.ttsl_v5_s <= 0).any():
        raise ValueError("Check the A3 range, hinge latency and initial TTSL.")
    if not df.provisional.isin([0, 1]).all() or df.provisional.sum() != 2:
        raise ValueError("Mark exactly two provisional links.")
    observed = df.ttsl_v4_s.notna()
    if (~observed).sum() != 1 or not (df.ttsl_v4_s[observed] == df.ttsl_v5_s[observed]).all():
        raise ValueError("Expect one missing v4 time and matching observed times.")
    return df


def scenarios(df):
    pair = df.index[df.provisional == 1].tolist()
    for version in ("v4", "v5"):
        base = df[["Y", "A3", "hinge_s", f"ttsl_{version}_s"]].copy()
        base.columns = ["Y", *PREDICTORS]
        yield version, base, True
        swap = base.copy()
        swap.loc[pair, "A3"] = base.loc[pair[::-1], "A3"].to_numpy()
        yield version + "_swap", swap, False
        yield version + "_omit_pair", base.drop(pair), False
        if version == "v4":
            for j, index in enumerate(base.index[base.Y == 1], 1):
                yield f"v4_omit_positive_{j}", base.drop(index), False


def separated(design, y):
    """A strict separator can be rescaled to give every row a margin of at least one."""
    signed = (2 * y - 1)[:, None] * design
    result = linprog(np.zeros(design.shape[1]), A_ub=-signed, b_ub=-np.ones(len(y)),
                     bounds=(None, None), method="highs")
    if result.status == 2:
        return False
    if not result.success or (signed @ result.x).min() < 1 - 1e-6:
        raise RuntimeError("Strict separation test was inconclusive.")
    return True


def fit(x, y, check_separation):
    record = dict(status="single_class", n_pos=int(y.sum()), iterations="",
                  warnings="", error="", trimmed="", max_kkt="", strict_separation="",
                  **dict.fromkeys(TERMS, np.nan))
    if y.min() == y.max():
        return record
    design = sm.add_constant(x, has_constant="add")
    if check_separation:
        record["strict_separation"] = separated(design, y)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            model = sm.Logit(y, design)
            result = model.fit_regularized(method="l1", alpha=PENALTY,
                                           maxiter=MAXITER, disp=False)
        except Exception as exc:
            record.update(status="exception", error=type(exc).__name__)
        else:
            stats = result.mle_retvals
            beta = result.params
            record.update(zip(TERMS, beta))
            record["iterations"] = stats.get("iterations", "")
            record["trimmed"] = " ".join(np.array(TERMS)[stats["trimmed"]])
            if np.isfinite(beta).all():
                record["status"] = "converged" if stats["converged"] else "nonconverged"
                score = design.T @ (y - expit(design @ beta))
                # Maximum absolute violation of the L1 score conditions.
                err = np.where(np.abs(beta) <= 1e-10, np.maximum(0, np.abs(score) - PENALTY),
                               np.abs(score - PENALTY * np.sign(beta)))
                record["max_kkt"] = float(err.max())
            else:
                record["status"] = "nonfinite"
        record["warnings"] = " ".join(w.category.__name__ for w in caught)
    return record


def summarize(case, draws):
    for scope, mask in (("historical_filter", draws["const"].notna()),
                        ("finite_converged", draws.status == "converged")):
        for term in TERMS:
            values = draws.loc[mask, term].to_numpy(float)
            row = dict(scenario=case, scope=scope, term=term, draws=len(values))
            for prefix, vector in (("coef", values), ("exp", np.exp(values))):
                quantiles = (np.nanpercentile(vector, [2.5, 50, 97.5]) if len(vector)
                             else [np.nan] * 3)
                row.update(zip([prefix + "_" + q for q in ("lower", "median", "upper")],
                               quantiles))
            yield row


def analyze(case, data, check_separation, count, out, detail):
    x = data[PREDICTORS].copy()
    y = data.Y.to_numpy(dtype=int)
    if y.min() == y.max():
        raise ValueError("Every full analysis must contain both classes.")
    imputed = x.ttsl_s.isna()
    median = x.ttsl_s.median()
    x["ttsl_s"] = x.ttsl_s.fillna(median)
    scale = StandardScaler().fit(x.to_numpy())
    if (scale.var_ == 0).any():
        raise ValueError("A scenario has a constant predictor.")
    z = scale.transform(x.to_numpy())
    settings = dict(scenario=case, n=len(y), positives=int(y.sum()),
                    imputation_median_s=median if imputed.any() else "",
                    **dict(zip((k + "_mean" for k in PREDICTORS), scale.mean_)),
                    **dict(zip((k + "_sd" for k in PREDICTORS), scale.scale_)))
    full = dict(scenario=case, **fit(z, y, check_separation))
    rng = np.random.default_rng(SEED)
    records = []
    for j in range(count):
        idx = rng.integers(0, len(y), size=len(y))
        record = fit(z[idx], y[idx], check_separation)
        record.update(replicate=j + 1, unique_drivers=len(np.unique(idx)),
                      unique_positives=len(np.unique(idx[y[idx] == 1])))
        if detail:
            record["row_indices"] = " ".join(map(str, idx))
        records.append(record)
    draws = pd.DataFrame(records)
    if detail:
        draws.to_csv(out / (case + ".csv.gz"), index=False, compression="gzip")
    good = draws[draws.status == "converged"]
    tally = Counter(draws.status)
    diagnostics = dict(
        scenario=case, attempted=count, converged=len(good), single_class=tally["single_class"],
        exceptions=tally["exception"], nonfinite=tally["nonfinite"],
        nonconverged=tally["nonconverged"], warnings=int((draws.warnings != "").sum()),
        historical_mask=int(draws["const"].notna().sum()),
        sparse_converged=int((good.unique_positives <= 2).sum()),
        max_iterations=good.iterations.max() if len(good) else "",
        max_kkt=good.max_kkt.max() if len(good) else "",
        separation_checked=count - tally["single_class"] if check_separation else "",
        strictly_separated=int(draws.strict_separation.sum()) if check_separation else "")
    return settings, full, diagnostics, list(summarize(case, draws))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("records", type=Path, help="Private ordered input CSV")
    parser.add_argument("--out", type=Path, required=True, help="New private output directory")
    parser.add_argument("--draws", type=int, default=2000, help="Resamples per analysis")
    parser.add_argument("--detail", action="store_true", help="Save restricted draw-level files")
    args = parser.parse_args()
    if args.draws <= 0:
        parser.error("--draws must be positive")
    root = Path(__file__).resolve().parent.parent
    if any(p.resolve().is_relative_to(root) for p in (args.records, args.out)):
        parser.error("Keep inputs and outputs outside the repository.")
    raw = args.records.read_bytes()
    records = load_records(raw)
    args.out.mkdir(mode=0o700, parents=False, exist_ok=False)
    tables = {k: [] for k in ("scaling", "full_sample", "diagnostics", "summaries")}
    for case, data, check in scenarios(records):
        settings, full, diagnostics, summary = analyze(case, data, check, args.draws,
                                                        args.out, args.detail)
        tables["scaling"].append(settings)
        tables["full_sample"].append(full)
        tables["diagnostics"].append(diagnostics)
        tables["summaries"].extend(summary)
    for name, rows in tables.items():
        pd.DataFrame(rows).to_csv(args.out / (name + ".csv"), index=False)
    metadata = dict(python=platform.python_version(), platform=platform.system(),
                    packages={m.__name__: m.__version__ for m in
                              (np, pd, scipy, sklearn, statsmodels)},
                    seed=SEED, draws=args.draws, alpha=PENALTY, maxiter=MAXITER,
                    detail=args.detail, rng="PCG64, restarted per scenario",
                    input_sha256=hashlib.sha256(raw).hexdigest(),
                    script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
    (args.out / "environment.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print("Completed. Check diagnostics.csv before interpreting the estimates.")


if __name__ == "__main__":
    main()
