"""Check coordinate entry measured from the first sample in the public CSV."""
import argparse
from fractions import Fraction
from pathlib import Path

if __package__:
    from .confirmation import first_entry, public_tracks
else:
    from confirmation import first_entry, public_tracks


def entry_counts(tracks):
    """Classify the same trajectories with both entry measures at each cutoff."""
    entries = [first_entry(track) for track in tracks.values()]
    for cutoff in (12, 13):
        grid = [Fraction(index, 10) < cutoff for index, _ in entries]
        linear = [time < cutoff for _, time in entries]
        yield dict(cutoff_s=cutoff, approaches=len(entries), grid_before=sum(grid),
                   linear_before=sum(linear),
                   disagreements=sum(a != b for a, b in zip(grid, linear)))


def check(path):
    tracks = public_tracks(path)
    print(f"{len(tracks)} approaches, {sum(map(len, tracks.values()))} samples")
    for row in entry_counts(tracks):
        print(f"Before {row['cutoff_s']} s: grid {row['grid_before']}/{row['approaches']}, "
              f"interpolated {row['linear_before']}/{row['approaches']}")
    print("Elapsed times start at the first retained sample. Signal phase is unobserved.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trajectories", type=Path)
    check(parser.parse_args().trajectories)
