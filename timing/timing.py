"""Conditional timing models on the completed slowing-event search grids."""
import argparse
import json
import sys
from pathlib import Path

import numpy as np
from scipy.special import expit
from scipy.stats import lognorm

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "core"))
from confirmation import RULES, detect, public_tracks, window

FIRST = 11
STARTS = {
    "M1": [(-.5, .4), (.5, .8), (1.5, 1.2), (2.5, 1.8)],
    "M2": [(-.5, .5, .4, .8, .2), (0, 2, .8, .4, .8),
           (1, 1.2, 1, 1, .5), (2, 3, 1.8, 1.2, .5)],
}


def inputs(path, rule):
    """Use the primary cohort even for alternatives. Exclude unavailable events."""
    pairs = []
    tracks = public_tracks(path)
    for key in sorted(tracks):
        track = tracks[key]
        end = window(track)
        primary = detect(track, end, "P")
        if primary is None:
            continue
        event = detect(track, end, rule)
        last = end - RULES[rule][2]
        if event is None or not FIRST <= event <= last:
            raise ValueError("Missing event or event outside the timing grid.")
        pairs.append((event, last))
    if len(pairs) != 31:
        raise ValueError("Expected 31 primary events.")
    return np.asarray(pairs, dtype=int).T


def kernel(ticks, params):
    """Rows contain (mu, sigma) or (mu1, mu2, sigma1, sigma2, pi)."""
    log_t = np.log(ticks / 10)
    def component(mu, sigma):
        return -log_t - np.log(sigma) - .5 * np.log(2*np.pi) - .5*((log_t-mu)/sigma)**2
    cols = np.atleast_2d(params).T[:, :, None]
    if len(cols) == 2:
        return component(*cols)
    m1, m2, s1, s2, p = cols
    return np.logaddexp(np.log(p) + component(m1, s1), np.log1p(-p) + component(m2, s2))


def check_inputs(obs, ends):
    """Compare cumulative log normalization with a direct density sum per grid."""
    ticks = np.arange(FIRST, ends.max()+1)
    result = {}
    for model, starts in STARTS.items():
        log_g = kernel(ticks, starts)
        norm = np.logaddexp.accumulate(log_g, axis=1)
        lp = log_g[:, obs-FIRST] - norm[:, ends-FIRST]
        for j, row in enumerate(starts):
            def density(mu, sigma):
                return lognorm.pdf(ticks / 10, s=sigma, scale=np.exp(mu))
            if model == "M1":
                g = density(*row)
            else:
                m1, m2, s1, s2, p = row
                g = p*density(m1, s1) + (1-p)*density(m2, s2)
            expected = [np.log(g[t-FIRST] / g[:e-FIRST+1].sum()) for t,e in zip(obs, ends)]
            np.testing.assert_allclose(lp[j], expected, rtol=1e-10, atol=1e-10)
        result[model] = lp.sum(axis=1).tolist()
    return result


def build(model, prior, obs, ends):
    """The mixture is normalized once, after summing both weighted components."""
    import pymc as pm
    import pytensor.tensor as pt

    loc, scale, beta = (2., 1., 2.) if prior == "P0" else (4., 2., 1.)
    ticks = np.arange(FIRST, ends.max()+1)
    log_t = pt.constant(np.log(ticks/10))
    with pm.Model() as spec:
        if model == "M1":
            mu = pm.Normal("mu", 0, loc)
            sigma = pm.HalfNormal("sigma", scale)
            lg = -log_t - pt.log(sigma) - .5*np.log(2*np.pi) - .5*((log_t-mu)/sigma)**2
        else:
            mu = pm.Normal("mu", 0, loc, shape=2, initval=np.array([0., 1.]),
                           transform=pm.distributions.transforms.ordered)
            pm.Potential("ordered_density", pt.constant(np.log(2.)))
            sigma = pm.HalfNormal("sigma", scale, shape=2)
            pi = pm.Beta("pi", beta, beta)
            lt = log_t[:, None]
            lf = -lt - pt.log(sigma) - .5*np.log(2*np.pi) - .5*((lt-mu)/sigma)**2
            lg = pt.logaddexp(pt.log(pi)+lf[:, 0], pt.log1p(-pi)+lf[:, 1])
        valid = ticks[None, :] <= ends[:, None]
        log_z = pt.logsumexp(pt.where(valid, lg[None, :], -np.inf), axis=1)
        pm.Potential("observations", pt.sum(lg[obs-FIRST] - log_z))
    return spec


def batch_error(a):
    """Larger within-chain batch-means MCSE, with batches of 50 and 100."""
    c, n = a.shape[:2]
    def estimate(size):
        batches = a.reshape((c, n//size, size) + a.shape[2:]).mean(axis=2)
        return np.sqrt(batches.var(axis=1, ddof=1).sum(axis=0)/(n//size))/c
    return np.maximum(estimate(50), estimate(100))


def mean_cdf(prefix, ends):
    """Average of grid-specific CDFs, each extended by one above its own end."""
    result = np.zeros_like(prefix)
    for end, count in zip(*np.unique(ends, return_counts=True)):
        n = end-FIRST+1
        result[:, :n] += count*np.exp(prefix[:, :n] - prefix[:, n-1, None])
        result[:, n:] += count
    return result / len(ends)


def exceedance(x):
    constant = bool(np.ptp(x.astype(int)) == 0)
    err = None if constant else float(batch_error(x.astype(float)))
    return dict(proportion=float(x.mean()), mcse=err,
                precision_pass=err is not None and err <= .01)


def statistics(ticks):
    quartiles = np.quantile(ticks/10, [.25, .5, .75], axis=-1)
    return dict(median_s=quartiles[1], iqr_s=quartiles[2]-quartiles[0],
                min_s=np.min(ticks, axis=-1)/10, max_s=np.max(ticks, axis=-1)/10)


def predictive(parameters, obs, ends, seed):
    """Generate a matched predictive sample and compare at the same parameter draw."""
    draws = parameters[:, np.linspace(0, parameters.shape[1]-1, 500, dtype=int)]
    ticks = np.arange(FIRST, ends.max()+1)
    prefix = np.logaddexp.accumulate(kernel(ticks, draws.reshape(2000, -1)), axis=1)
    mean = mean_cdf(prefix, ends)
    uniforms = np.random.default_rng(seed).random((2000, len(obs)))
    samples = np.empty(uniforms.shape, dtype=int)
    for i,end in enumerate(ends):
        n = end-FIRST+1
        cdf = np.exp(prefix[:, :n] - prefix[:, n-1, None])
        cdf[:, -1] = 1.
        samples[:, i] = FIRST + (uniforms[:, i, None] > cdf).sum(axis=1)
    empirical = (obs[:, None] <= ticks).mean(axis=0)
    replicated = (samples[:, :, None] <= ticks).mean(axis=1)
    d_obs = np.max(np.abs(empirical - mean), axis=1)
    d_rep = np.max(np.abs(replicated - mean), axis=1)
    checks = dict(vectors=2000, seed=seed,
                  discrepancy_ge_observed=exceedance((d_rep>=d_obs).reshape(4, 500)))
    observed = statistics(obs)
    for name, values in statistics(samples).items():
        checks[name] = dict(observed=float(observed[name]),
                            replicated_quantiles=np.quantile(values,[.025,.5,.975]).tolist(),
                            replicated_ge_observed=exceedance((values>=observed[name]).reshape(4,500)))
    return checks


def fit(spec, model, obs, ends, seed, retry=False):
    import arviz as az
    import pymc as pm

    draws, target = (4000, .99) if retry else (2000, .95)
    initial = [dict(mu=x[0], sigma=x[1]) if model == "M1" else
               dict(mu=np.array(x[:2], dtype=float), sigma=np.array(x[2:4]), pi=x[4])
               for x in STARTS[model]]
    with spec:
        step = pm.NUTS(target_accept=target, max_treedepth=12, early_max_treedepth=12)
        trace = pm.sample(draws=draws, tune=draws, chains=4, cores=1, step=step,
                          initvals=initial[::-1] if retry else initial, random_seed=seed,
                          progressbar=False, compute_convergence_checks=False,
                          discard_tuned_samples=True, return_inferencedata=True, blas_cores=1)

    posterior = trace.posterior
    if model == "M1":
        params = np.stack([posterior.mu.values, posterior.sigma.values], axis=-1)
    else:
        params = np.concatenate([posterior.mu.values, posterior.sigma.values,
                                 posterior.pi.values[..., None]], axis=-1)
    flat = params.reshape(4*draws, -1)
    log_g = kernel(np.arange(FIRST, ends.max()+1), flat)
    prefix = np.logaddexp.accumulate(log_g, axis=1)
    joint = (log_g[:, obs-FIRST] - prefix[:, ends-FIRST]).sum(axis=1)
    posterior["joint_log_likelihood"] = (("chain", "draw"), joint.reshape(4, draws))
    names = ["mu", "sigma", "joint_log_likelihood"] + (["pi"] if model == "M2" else [])
    scores = []
    for test, methods in ((az.rhat, ["rank", "folded"]), (az.ess, ["bulk", "tail"])):
        values = [test(posterior, var_names=names, method=method) for method in methods]
        scores.append(np.concatenate([ds[k].values.ravel() for ds in values for k in names]))
    rhat, ess = float(np.max(scores[0])), float(np.min(scores[1]))
    div = int(trace.sample_stats.diverging.values.sum())
    depth = (trace.sample_stats.tree_depth.values >= 12).mean(axis=1)
    bfmi = az.bfmi(trace)
    cdf = mean_cdf(prefix, ends).reshape(4, draws, -1)
    cdf_error = float(batch_error(cdf).max())
    resp_error = None
    if model == "M2":
        a, b, s, t, p = flat.T[:, :, None]
        x = np.log(obs / 10)
        left = np.log(p) - np.log(s) - .5*((x-a)/s)**2
        right = np.log1p(-p) - np.log(t) - .5*((x-b)/t)**2
        resp = expit(left-right).reshape(4, draws, -1)
        resp_error = float(batch_error(resp).max())
    metrics = dict(seed=seed, warmup=draws, draws_per_chain=draws, chains=4,
                   target_accept=target, divergences=div, max_rhat=rhat, min_ess=ess,
                   bfmi=bfmi.tolist(), max_depth_fraction=depth.tolist(),
                   max_mean_cdf_mcse=cdf_error, max_responsibility_mcse=resp_error)
    finite = all(np.all(np.isfinite(v)) for v in metrics.values() if v is not None)
    metrics["supported"] = bool(finite and div == 0 and rhat <= 1.01 and ess >= 400
                                and np.all(depth < .01) and np.all(bfmi >= .3)
                                and cdf_error <= .01 and (resp_error is None or resp_error <= .01))
    return metrics, params


def clean(value):
    """Represent undefined diagnostic values as JSON null."""
    if isinstance(value, dict):
        return {k:clean(v) for k,v in value.items()}
    if isinstance(value, list):
        return [clean(v) for v in value]
    if isinstance(value, float) and not np.isfinite(value):
        return None
    return value


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--model", choices=STARTS, default="M1")
    parser.add_argument("--rule", choices=RULES, default="P")
    parser.add_argument("--prior", choices=["P0", "P1"], default="P0")
    parser.add_argument("--seed", type=int, default=20260916)
    parser.add_argument("--check-only", action="store_true", help="Validate inputs and both likelihoods without sampling")
    parser.add_argument("--retry", action="store_true", help="Allow one longer fresh attempt if diagnostics fail")
    args = parser.parse_args()
    obs, ends = inputs(args.input, args.rule)
    out = args.output
    out.mkdir(parents=True, exist_ok=True)
    report = dict(rule=args.rule, events=len(obs), observed=statistics(obs),
                  log_likelihood_at_starts=check_inputs(obs, ends), status="checked")
    path = out / ("check.json" if args.check_only else "fit.json")
    if path.exists():
        parser.error(f"{path.name} already exists. Choose a separate output directory.")
    if not args.check_only:
        import pymc as pm
        import arviz as az
        import pytensor
        import scipy

        spec = build(args.model, args.prior, obs, ends)
        report.update(model=args.model, prior=args.prior, seed=args.seed,
                      versions=dict(python=sys.version.split()[0], pymc=pm.__version__,
                                    pytensor=pytensor.__version__, numpy=np.__version__,
                                    arviz=az.__version__, scipy=scipy.__version__),
                      attempts=[], status="unsupported")
        for attempt in range(2 if args.retry else 1):
            diagnostics, params = fit(spec, args.model, obs, ends, args.seed+attempt, bool(attempt))
            report["attempts"].append(diagnostics)
            if diagnostics["supported"]:
                report["status"] = "supported"
                report["predictive"] = predictive(params, obs, ends, args.seed+2)
                break
    with path.open("x", encoding="utf-8") as stream:
        json.dump(clean(report), stream, indent=2, allow_nan=False)
        stream.write("\n")
    print(path.name, report["status"])


if __name__ == "__main__":
    main()
