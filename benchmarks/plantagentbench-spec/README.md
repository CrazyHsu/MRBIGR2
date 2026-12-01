# PlantAgentBench-spec v0.1

**This repository is a proposed benchmark specification, not an implemented benchmark.**
It contains no leaderboard, no hidden test set and no validated thresholds. It exists so that the
evaluation design proposed in our Perspective can be inspected, criticised and reused.

| Component | Status in v0.1 |
|---|---|
| Capability profile (L1–L4 gates plus separate axes) | Specified; thresholds are design parameters, not validated |
| Task-family definitions, metrics, baselines, contamination and failure rules | Specified (`SPEC.md`) |
| Reference scorer (`scorer/`) | Implemented and unit-tested; not yet applied to a released task set |
| Task cards | Two illustrative cards for one maize locus (`tasks/`) |
| P1 blinded pilot | Pre-registered protocol (`tasks/p1_blinded_pilot/PREREGISTRATION.md`); a pilot, not a benchmark result |
| Public / hidden task sets, expert-adjudicated gold standards, baselines | Not yet built |

## Layout

```
SPEC.md                       the proposed specification
schema/task.schema.json       JSON Schema for task cards
scorer/plantagentbench_scorer metrics.py (formulas, denominators, tie rules), gates.py (L1–L4)
scorer/tests/                 unit tests (python -m pytest scorer/tests)
tasks/p1_positive_control/    guided reproduction of a published maize locus analysis
tasks/p1_blinded_pilot/       blinded pilot: task card, pre-registration, withheld gold standard
```

The analyses in `tasks/` are executed with MRBIGR2 (https://github.com/CrazyHsu/MRBIGR2); the run
harness that isolates agent inputs and records provenance is archived with the evidence package.

## Licence

Code (`scorer/`, schema) under the MIT License; specification text under CC BY 4.0 (see `LICENSE`).
