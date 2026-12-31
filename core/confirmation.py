"""Stopping indicators at recorded slowing and confirmation. Python 3.10+, no dependencies."""
import argparse
import csv
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from io import StringIO
from pathlib import Path
from statistics import median

# SHA-256 of the UTF-8 public file with LF line endings.
CSV_SHA256 = "4035f6187066ab13ec57eea61b2f10609d0eeaf99c3dfc9fee9b5ba0fd0f0f85"

RULES = {"P": (11, F(1, 2), 5), "R7": (7, F(1, 2), 5),
         "D075": (11, F(3, 4), 5), "M8": (11, F(1, 2), 8)}
LINE = 1074  # ft. Input tuples are coordinate (ft), speed (mph), acceleration (ft/s²).


def public_tracks(path):
    text = Path(path).read_text(encoding="utf-8-sig")
    if sha256(text.encode()).hexdigest() != CSV_SHA256:
        raise ValueError("Expected the pinned public trajectories.csv file.")
    by_driver = defaultdict(list)
    for row in csv.DictReader(StringIO(text)):
        by_driver[row["participant_id"]].append(tuple(F(row[k]) for k in
                                                     ("time", "coord_2", "speed", "accel_1")))
    if len(by_driver) != 32 or sum(map(len, by_driver.values())) != 7151:
        raise ValueError("Unexpected trajectory count or coverage.")
    result = {}
    for key, rows in by_driver.items():
        rows.sort()
        if any(row[0] != F(i, 10) for i, row in enumerate(rows)):
            raise ValueError("Expected complete 10 Hz grid from zero.")
        result[key] = [row[1:] for row in rows]
    return result


def window(track):
    """Inclusive last index. Use the complete speed record to set the window."""
    # The low-speed endpoint uses one-sided differences at the record ends.
    v = [r[1] for r in track]
    low, rebound = len(v) - 1, len(v) - 1
    jmin, run = 0, 0
    for j, speed in enumerate(v):
        left, right = max(0, j - 1), min(j + 1, len(v) - 1)
        if speed < 3 and abs(v[right] - v[left]) * 10 < F(right - left, 2):
            low = j
            break
    # A sustained rebound ends the window at the most recent running minimum.
    for j, speed in enumerate(v):
        if speed <= v[jmin]:
            jmin = j
        run = run + 1 if v[0] - v[jmin] >= 5 and speed >= v[jmin] + 2 else 0
        if run == 6:
            rebound = jmin
            break
    return min(low, rebound)


def episodes(track, last, rule):
    """Yield nonoverlapping confirmed runs as inclusive (start, end) indices."""
    R, delta, m = RULES[rule]
    slow = [-r[2] * F(15, 22) for r in track[:last + 1]]
    j = 11
    while j + m <= last:
        cutoff = median(slow[j-R:j]) + delta

        def qualifies(i):
            return slow[i] > 0 and slow[i] >= cutoff

        if qualifies(j-1) or not qualifies(j):
            j += 1
            continue
        end = j
        while end < last and qualifies(end + 1):
            end += 1
        if end - j >= m:
            yield j, end
            j = end + 1
        else:
            # Recompute the local reference one sample later for short candidates.
            j += 1


def detect(track, last, rule):
    """Return the first confirmed start, or None if no event is available."""
    return next((start for start, end in episodes(track, last, rule)), None)


def first_entry(track, offset=0):
    """Positive offset adds remaining distance. Return first at/beyond index and linear time."""
    k = next((j for j, r in enumerate(track) if r[0] - LINE + offset <= 0), None)
    if k is None:
        raise ValueError("No coordinate entry within this track.")
    if k == 0:
        raise ValueError("No preceding sample at entry.")
    left, right = track[k-1][0], track[k][0]
    return k, (k-1 + (left - LINE + offset) / (left - right)) / 10


def state(track, index, k, offset=0):
    """Order is by first entry, including when the observation equals the first beyond sample."""
    if index is None:
        return dict(index=None, time_s=None, order="missing", speed_mph=None, speed_fts=None,
                    distance_ft=None, ttsl_s=None, demand_fts2=None)
    if not 0 <= index < len(track):
        raise ValueError("Observation outside the recorded approach.")
    q, v, _ = track[index]
    d, u = q - LINE + offset, v * F(22, 15)
    order = ("before" if index < k else
             "at_line" if index == k and d == 0 else "after")
    use = order == "before" and d > 0
    return dict(index=index, time_s=F(index, 10), order=order, speed_mph=v, speed_fts=u,
                distance_ft=d, ttsl_s=d/u if use and u > 0 else None,
                demand_fts2=u*u/(2*d) if use and u >= 0 else None)


def measure(track, last, rule):
    j = detect(track, last, rule)
    c = None if j is None else j + RULES[rule][2]
    k, linear = first_entry(track)
    prior = None if j is None else j - RULES[rule][2]
    return dict(window_end=last, entry_index=k, entry_linear_s=linear,
                prior=state(track, prior, k),
                initial=state(track, 0, k), event=state(track, j, k), confirm=state(track, c, k))


def run(tracks):
    out = {}
    for key, track in tracks.items():
        end = window(track)
        out[key] = {r: measure(track, end, r) for r in RULES}
    return out


def describe(results):
    """Aggregate only. Each interval compares exactly the participants with both states."""
    print("rule,events,events_pre,confirm_pre,confirm_after,missing,confirm_median_speed_fts,"
          "confirm_median_distance_ft,confirm_median_ttsl_s,confirm_median_demand_fts2,"
          "paired_median_ttsl_loss_s,paired_median_demand_change_fts2,ttsl_down,demand_up,"
          "prior_median_ttsl_loss_s,prior_median_demand_change_fts2,prior_demand_up,smaller_loss_after_event")
    for r in RULES:
        all_rows = [a[r] for a in results.values()]
        events = [a for a in all_rows if a["event"]["index"] is not None]
        before = [a for a in events if a["event"]["order"] == "before"]
        rows = [a for a in before if a["confirm"]["order"] == "before"]
        if len(before) != len(events) or any(a["confirm"]["order"] == "at_line" for a in events):
            raise ValueError("Check ordering before applying this study-specific summary.")
        losses = [a["event"]["ttsl_s"]-a["confirm"]["ttsl_s"] for a in rows]
        changes = [a["confirm"]["demand_fts2"]-a["event"]["demand_fts2"] for a in rows]
        preloss = [a["prior"]["ttsl_s"]-a["event"]["ttsl_s"] for a in rows]
        prechange = [a["event"]["demand_fts2"]-a["prior"]["demand_fts2"] for a in rows]
        metrics = [[a["confirm"][k] for a in rows] for k in
                   ("speed_fts", "distance_ft", "ttsl_s", "demand_fts2")]
        print(r, len(events), len(before), len(rows), len(events)-len(rows), len(all_rows)-len(events),
              *(f"{float(median(v)):.3f}" for v in metrics+[losses, changes]),
              sum(t > 0 for t in losses), sum(t > 0 for t in changes),
              f"{float(median(preloss)):.3f}", f"{float(median(prechange)):.3f}",
              sum(t>0 for t in prechange), sum(y<x for x,y in zip(preloss,losses)), sep=",")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trajectories", type=Path)
    describe(run(public_tracks(parser.parse_args().trajectories)))
