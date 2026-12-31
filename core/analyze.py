"""Compute aggregate measurements from the pinned public simulator trajectories."""
import argparse
import csv
from fractions import Fraction
from pathlib import Path
from statistics import median, stdev

if __package__:
    from . import confirmation as core
    from .check_entry import entry_counts
else:
    import confirmation as core
    from check_entry import entry_counts

METRICS = ("speed_fts", "distance_ft", "ttsl_s", "demand_fts2")
PAIRS = (("initial", "event"), ("event", "confirm"), ("initial", "confirm"),
         ("prior", "event"))
GRAVITY_FTS2 = Fraction("9.80665") / Fraction("0.3048")


def changes(a, b):
    """The loss and distance used are positive when the quantity decreases."""
    loss = a["ttsl_s"] - b["ttsl_s"]
    return dict(speed_change_fts=b["speed_fts"] - a["speed_fts"],
                distance_used_ft=a["distance_ft"] - b["distance_ft"],
                ttsl_loss_s=loss, ttsl_loss_pct=100 * loss / a["ttsl_s"],
                demand_change_fts2=b["demand_fts2"] - a["demand_fts2"])


def stats(values):
    """Inclusive quartiles, sample SD, and signs before rounding."""
    v = sorted(values)

    def quantile(quarter):
        i, rem = divmod((len(v) - 1) * quarter, 4)
        return v[i] if not rem else v[i] + Fraction(rem, 4) * (v[i+1] - v[i])

    return dict(n=len(v), mean=sum(v) / len(v), sd=stdev(v), minimum=v[0],
                q1=quantile(1), median=median(v), q3=quantile(3), maximum=v[-1],
                positive=sum(x > 0 for x in v), negative=sum(x < 0 for x in v),
                zero=v.count(0))


def eligible(row, stage):
    return row[stage]["ttsl_s"] is not None


def entry_order(results):
    for rule in core.RULES:
        rows = [driver[rule] for driver in results]
        events = [x for x in rows if x["event"]["index"] is not None]
        pre = sum(x["event"]["order"] == "before" for x in events)
        confirmed = sum(x["confirm"]["order"] == "before" for x in events)
        yield dict(rule=rule, approaches=len(rows), events=len(events),
                   event_pre=pre, event_post=len(events) - pre,
                   confirm_pre=confirmed, confirm_post=len(events) - confirmed,
                   no_event=len(rows) - len(events))


def event_timing(tracks, by_driver):
    """Event-time summaries and changes with respect to the primary definition."""
    for rule in core.RULES:
        times, shifts = [], []
        repeated = 0
        for key, trace in tracks.items():
            row = by_driver[key][rule]
            starts = list(core.episodes(trace, row["window_end"], rule))
            if not starts:
                continue
            repeated += len(starts) > 1
            event = row["event"]["time_s"]
            times.append(event)
            primary = by_driver[key]["P"]["event"]["time_s"]
            if primary is not None:
                shifts.append(abs(event - primary))
        summary = stats(times)
        yield dict(rule=rule, **{k: summary[k] for k in
                                ("n", "mean", "sd", "minimum", "q1", "median", "q3", "maximum")},
                   multiple_episodes=repeated, paired_primary=len(shifts),
                   within_0_2_s=sum(z <= Fraction(1, 5) for z in shifts),
                   shift_at_least_0_5_s=sum(z >= Fraction(1, 2) for z in shifts))


def common(results, stage):
    """Intersect first so each contrast pairs measurements from the same driver."""
    return [driver for driver in results if all(eligible(row, stage) for row in driver.values())]


def summarize(rule, cohort, comparison, records):
    for key in records[0]:
        yield dict(rule=rule, cohort=cohort, comparison=comparison, metric=key,
                   **stats(record[key] for record in records))


def summaries(results):
    shared = {s: common(results, s) for s in ("event", "confirm")}
    for rule in core.RULES:
        rows = [driver[rule] for driver in results]
        cohorts = {
            "all_initial": rows,
            "eligible_event": [r for r in rows if eligible(r, "event")],
            "eligible_confirm": [r for r in rows if eligible(r, "confirm")],
            "common_event": [d[rule] for d in shared["event"]],
            "common_confirm": [d[rule] for d in shared["confirm"]],
        }
        for cohort, sample in cohorts.items():
            stages = ["initial"]
            if cohort != "all_initial":
                stages.extend(["prior", "event"])
            if cohort.endswith("confirm"):
                stages.append("confirm")
            for stage in stages:
                records = [{k: r[stage][k] for k in (*METRICS, "speed_mph", "time_s")}
                           for r in sample]
                yield from summarize(rule, cohort, stage, records)
            for start, end in PAIRS:
                if start in stages and end in stages:
                    pairs = [changes(r[start], r[end]) for r in sample]
                    yield from summarize(rule, cohort, f"{start}_to_{end}", pairs)
            if "confirm" in stages:
                contrasts = []
                for r in sample:
                    prior = changes(r["prior"], r["event"])
                    later = changes(r["event"], r["confirm"])
                    contrasts.append({k: later[k] - prior[k] for k in later})
                yield from summarize(rule, cohort, "post_minus_prior_change", contrasts)

    for rule in core.RULES:
        if rule == "P":
            continue
        for stage, sample in shared.items():
            pairs = [changes(d["P"][stage], d[rule][stage]) for d in sample]
            yield from summarize(rule, "common_" + stage, "primary_to_rule_" + stage, pairs)


def extra_delay(results):
    """Isolate three additional samples of persistence for identical event times."""
    sample = common(results, "confirm")
    if any(d["P"]["event"]["index"] != d["M8"]["event"]["index"] for d in results):
        raise ValueError("Longer persistence also changed the selected events.")
    pairs = [changes(d["P"]["confirm"], d["M8"]["confirm"]) for d in sample]
    for key in pairs[0]:
        yield dict(extra_delay_s=Fraction(core.RULES["M8"][2] - core.RULES["P"][2], 10),
                   metric=key, **stats(pair[key] for pair in pairs))


def sensitivity(tracks, by_driver):
    """Shift the observations read from each track without rerunning detection."""
    for rule in core.RULES:
        for dj, dc in ((0, 0), (-1, -1), (1, 1), (0, -1), (0, 1)):
            for offset in ((-3, -1, 0, 1, 3) if dj == dc else (0,)):
                observed = []
                for key, track in tracks.items():
                    row = by_driver[key][rule]
                    if row["event"]["index"] is None:
                        continue
                    k, _ = core.first_entry(track, offset)
                    event = core.state(track, row["event"]["index"] + dj, k, offset)
                    confirm = core.state(track, row["confirm"]["index"] + dc, k, offset)
                    observed.append((event, confirm, k))
                events = [a for a, _, _ in observed if a["order"] == "before"]
                paired = [(a, b) for a, b, _ in observed if b["order"] == "before"]
                diff = [changes(a, b) for a, b in paired]
                out = dict(rule=rule, event_shift_samples=dj, confirm_shift_samples=dc,
                           offset_ft=offset, n_event=len(observed), event_pre=len(events),
                           confirm_pre=len(paired), confirm_post=len(observed) - len(paired),
                           grid_ties=sum(b["index"] == k for _, b, k in observed),
                           ttsl_down=sum(d["ttsl_loss_s"] > 0 for d in diff),
                           demand_up=sum(d["demand_change_fts2"] > 0 for d in diff))
                for field in ("ttsl_loss_s", "demand_change_fts2", "distance_used_ft"):
                    out["median_" + field] = median(d[field] for d in diff)
                for field in ("ttsl_s", "demand_fts2", "distance_ft", "speed_fts"):
                    out["median_confirm_" + field] = median(b[field] for _, b in paired)
                out["event_max_fts2"] = max(a["demand_fts2"] for a in events)
                out["confirm_max_fts2"] = max(b["demand_fts2"] for _, b in paired)
                yield out


def table_vi(results):
    """Reconstruct each panel independently to retain its population and sign convention."""
    rows = [d["P"] for d in results]
    events = [r for r in rows if eligible(r, "event")]
    confirms = [r for r in rows if eligible(r, "confirm")]
    for stage, sample in (("initial", rows), ("event", events)):
        for field in ("distance_ft", "speed_fts", "ttsl_s", "demand_fts2", "demand_g"):
            if field == "demand_g":
                values = [r[stage]["demand_fts2"] / GRAVITY_FTS2 for r in sample]
            else:
                values = [r[stage][field] for r in sample]
            yield dict(panel="A", comparison=stage, metric=field, **stats(values))

    pairs = [changes(r["initial"], r["event"]) for r in events]
    for field in ("ttsl_s", "ttsl_loss_s", "ttsl_loss_pct", "demand_fts2", "demand_change_fts2"):
        initial = field in METRICS
        values = [r["initial"][field] for r in events] if initial else [p[field] for p in pairs]
        yield dict(panel="B", comparison="initial" if initial else "initial_to_event",
                   metric=field, **stats(values))

    for field in METRICS:
        for stage in ("event", "confirm", "confirm_minus_event"):
            if stage == "confirm_minus_event":
                values = [r["confirm"][field] - r["event"][field] for r in confirms]
            else:
                values = [r[stage][field] for r in confirms]
            yield dict(panel="C", comparison=stage, metric=field, **stats(values))


def write_csv(path, rows):
    """Use LF line endings and one decimal representation across platforms."""
    rows = list(rows)
    with path.open("w", encoding="utf-8", newline="") as target:
        writer = csv.DictWriter(target, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: v if isinstance(v, (str, int)) else f"{float(v):.12f}"
                             for k, v in row.items()})


def analyze(source, output):
    tracks = core.public_tracks(source)
    by_driver = core.run(tracks)
    results = list(by_driver.values())
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    for name, rows in (("entry_counts", entry_counts(tracks)),
                       ("entry_order", entry_order(results)),
                       ("event_timing", event_timing(tracks, by_driver)),
                       ("summaries", summaries(results)),
                       ("sensitivity", sensitivity(tracks, by_driver)),
                       ("extra_delay", extra_delay(results)),
                       ("table_vi", table_vi(results))):
        write_csv(output / f"{name}.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="Pinned trajectories.csv")
    parser.add_argument("--output", type=Path, required=True, help="Folder for aggregate CSV files")
    args = parser.parse_args()
    analyze(args.input, args.output)
