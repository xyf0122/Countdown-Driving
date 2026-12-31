# Simulator trajectory data

The file [trajectories.csv](trajectories.csv) contains 7,151 observations from 32 approaches to a simulated intersection. Each driver encountered an in-vehicle countdown programmed to announce green early. The file uses the public identifiers and precision of the earlier trajectory release. The analysis groups observations by identifier and sorts them by time.

| Field | Interpretation |
|---|---|
| `participant_id` | Pseudonymous grouping key assigned in the source dataset. |
| `time` | Elapsed seconds since the first retained observation, sampled every 0.1 s. |
| `coord_2` | Longitudinal coordinate in feet. It decreases toward the stop line at 1,074 ft. |
| `speed` | Vehicle speed in miles per hour. |
| `accel_1` | Recorded longitudinal acceleration in ft/s². Negative values indicate slowing. |

The position immediately before the retained segment and the traffic signal phase at entry are outside the published data. The analysis measures crossing of the stop-line coordinate. All timing calculations start at the first retained observation.

## Source and attribution

Yifan Xu, Zhixia Li, Heng Wei, Guohui Zhang, Chenxi Liu and Xiaopeng Li (2026). *Modeling Driver Responses to V2I Spoofing: A Cognition-Gated Framework With Physical Constraints*. [Source file at commit 8a69cc5](https://github.com/xyf0122/CGP-V2I-Spoofing/blob/8a69cc5c9de83821bc9148ade46d3caa9a8c16f6/data/trajectories.csv).

Copyright 2026 the six authors listed above. The [source data license](https://github.com/xyf0122/CGP-V2I-Spoofing/blob/8a69cc5c9de83821bc9148ade46d3caa9a8c16f6/LICENSE-data.md) is [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/). This copy is byte-identical to the pinned file. The measurements and aggregate tables in this repository were calculated separately for the countdown study. Credit the source authors, cite the original release and indicate any changes when reusing the data.

## Integrity

| Representation | SHA-256 |
|---|---|
| Source file, unchanged | `efac66890dd0c60455b96d5a8d221557443c539d14bc3be65a035399b4d5c816` |
| UTF-8 with LF line endings and no byte-order mark | `4035f6187066ab13ec57eea61b2f10609d0eeaf99c3dfc9fee9b5ba0fd0f0f85` |

The loader verifies the second digest so that the same records work across operating systems. No linkage between public identifiers and private study records is distributed.
