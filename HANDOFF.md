# PlanetFinder handoff · cycle 50

**Paused by request on 14 December 2026. No new planet is confirmed.** The automated goal is stopped. The last completed analysis is cycle 50. Cycle 51 has not started. This file is a checkpoint for a future session. Resume only on an explicit request.

## Restart prompt

Copy this block into a new PlanetFinder session when ready.

> Resume PlanetFinder as an active goal from the verified cycle 50 checkpoint on GitHub main. Read HANDOFF.md, hip8152/PLAN.md and the latest entries of hip8152/GOALS.md. Start cycle 51. Pursue defensible independent confirmation of a new planet, prioritizing the 5.839-day HIP 8152 d candidate.
>
> First verify the tools, pinned inputs and test harness. Review the evidence, search widely for free public observations and literature, and choose the most informative falsifiable test. Record the prediction and decision rule before fitting. Acquire useful data, deduplicate visits, check timing and host identity, quantify sensitivity with controls and injections, examine competing explanations and verify the results. Give independent time series and genuinely new observations priority. If a candidate is ruled out, record why and move to the strongest remaining PlanetFinder candidate. Carry forward the best untested lead after every cycle.
>
> Use only anonymous public data access. Never use personal identification, accounts for data access, outreach or email. Keep raw observations and caches local. Push reproducible code, references, updated documentation and compact derived results to GitHub main using project-only commit metadata. Verify the remote commit after every push.
>
> Completion requires reproducible independent evidence sufficient for defensible planetary confirmation, with plausible false positives tested and the verified work pushed. Reprocessing existing observations and conditional false-positive probabilities alone cannot establish confirmation. Distinguish prior claims from a new discovery and report inconclusive results honestly.

## Evidence to carry forward

| Target | Frozen prediction | Decision at the pause |
| --- | --- | --- |
| [HIP 8152 d](hip8152/README.md), TIC 164767175 | 5.839272260605495 d, epoch 1387.2586783357426 BTJD, duration 3.311398 h | First priority. TESS gives 187 ± 28 ppm. The velocity fit depends on the noise and Earth-motion model. All 19 inventory entries matched the previous snapshot. |
| [TOI-669 c](hip8152/TOI669.md), TIC 124573851 | 9.52923222053 d, epoch 1550.98744908 BTJD, duration 2.88914 h | Strongest alternative. TESS gives 484 ± 56 ppm and Keck 2.71 ± 0.50 m/s. Fraser already reported the signal from those observations. Unresolved eclipses and activity remain plausible. |
| [TOI-707 signal](hip8152/TOI707.md), TIC 167342439 | 28.98796579972 d, epoch 1336.045920192 BTJD, duration 2.441464617451 h | Distinct from b and the 17.476-day claim. TESS gives 248 ± 31 ppm. A deep eclipse 7.77″ away can fit. The ESPRESSO match does not survive the search correction. |

BTJD means BJD TDB minus 2,457,000. The digits preserve the original inputs. Account for uncertainty in predicted times when examining new epochs. Keep the original timing test separate from any refit.

### Most recent verified work

- **48** · [Southern surveys](hip8152/SOUTHERN.md) added five visits across TOI-669 and TOI-707. The RAVE pair is much too noisy. The published 203-star AAPS sample excludes the three targets. Raw AAT queries timed out on targets and controls, so raw UCLES coverage is unknown.
- **49** · [Gemini imaging](hip8152/TOI669.md#did-gemini-see-the-keck-feature-on-either-night) tested two nights and recovered three known binaries. No repeating companion was detected. Recovery for faint injections depended strongly on the response assumption.
- **50** · [Cool-star templates](hip8152/TOI669.md#does-a-different-cool-star-change-the-conclusion) reproduced the previous fits on the same 55 Keck nights. All 22 included forward fits fell below the three-error requirement after removing 7,132 Å. Exclude the misidentified GJ 667 C pointing from inference. Its rows are retained as controls.

## First test after resumption

1. Compare a fresh HIP 8152 inventory with the [saved snapshot](hip8152/measurements/inventory.csv) by source, status, count and identifier hash. Check current literature and new or newly public visits by position and alias. Separate failed requests from empty searches. Give raw archives a positive control.
2. For genuinely additional target data, project the fixed signals at the observed times before analyzing the outcome. Check the [precision estimates](hip8152/CONFIRMATION.md). HIP 8152 d needs roughly 37 ppm combined depth uncertainty for a five-error test of 187 ppm. This is a planning estimate. Model the known planets, instrument offsets and correlations. Check neighboring sources and alternative timings.
3. If the priority inventory is unchanged, retry the raw AAT search with τ Cet and μ Ara as controls. A useful alternative is resolved time-series photometry of TIC 736234566 during a predicted TOI-707 event. Test whether a deep eclipse on that neighbor is recoverable under the measured seeing, saturation and contamination. Do not count existing TESS sectors or repeated archive products as independent evidence.
4. Write the next decision and test to [the log](hip8152/GOALS.md). Keep the evidence for each target separate. The [research plan](hip8152/PLAN.md) links the stage runners and earlier studies.

## Replay and storage

Use a fresh checkout of main and Python 3.12. The following commands are for a future session. From the repository root, set up the environment and refresh the inventory.

```sh
git status --short --branch
git rev-parse HEAD
git ls-remote origin refs/heads/main
python3.12 -m venv .venv
. .venv/bin/activate
cd hip8152/analysis
python -m pip install -r survey-requirements.txt
python inventory.py
diff -u ../measurements/inventory.csv inventory.csv
```

The three recent stages passed separately, including a repeat of the cycle 50 analysis with freshly retrieved FEROS comparisons. The checks used cached public inputs for other observations. There was no new end-to-end replay of all 50 cycles. A fresh environment needs network access, disk space and the external programs listed in [the plan](hip8152/PLAN.md). Replay only the relevant stages.

```sh
sh survey_replay.sh southern
sh survey_replay.sh speckle669
sh survey_replay.sh templates
```

GitHub holds the [analysis scripts and manifests](hip8152/analysis/), [compact results](hip8152/measurements/) and [research log](hip8152/GOALS.md). Large FITS files, downloaded catalogs, scratch computations and virtual environments are outside the checkpoint. The local cache may disappear with the environment. Use the scripts and manifests to rebuild it. Investigate any checksum or live-catalog change before replacing a baseline.

Use the project identity `PlanetFinder <planetfinder@users.invalid>` for author and committer. Review the staged files explicitly, keep the raw directory out of Git and verify that the pushed main hash matches the local commit.
