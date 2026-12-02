# Conventions

foldbench's whole point is that numbers are only comparable when their
conventions are stated. This page is the normative list; the JSON report
carries the same information inline.

## Cohorts

| Name | Definition |
|---|---|
| `matrix` (full) | Every record loaded from the frozen bundle. |
| `retained` | Records **not** listed in the identity audit. Exclusion is a cohort change, never a claim about prediction quality on substituted inputs. |

Identity audit classes (RDKit, optional `chem` extra):

- `match` — canonical SMILES equal with stereochemistry.
- `stereochemistry` — equal after removing stereo, isotopes kept.
- `different_molecular_graph` — still different after removing stereo.

A record is excluded from `retained` if it is not `match` against any
affinity-task candidate row.

## Aggregations

Correlations are computed **per target**, then aggregated:

- `uniform` — unweighted mean over targets.
- `weighted` — per-target correlations weighted by compound count.
- `weighted_at_reference_mix` — weighted at a fixed historical mix (for the
  CASP16 #636 bundle: 17:123), reported on `retained` so cohort sensitivity is
  separated from weighting sensitivity.

None of these equals a correlation of pooled rows; foldbench never reports a
pooled correlation as if it were one of the above. A group with fewer than
two rows has no correlation and is omitted rather than zero-filled.

## Metrics

- `pearson` — `statistics.correlation` (CPython stdlib).
- `spearman` — Pearson on average ranks (ties share the mean rank).

Everything is pure stdlib; results depend only on CPython semantics, not on
numpy/SciPy versions. Verification runs on CPython 3.11; the M0 regression
must hold to `1e-12`.

## Ranking stability (bootstrap)

Optional (`--bootstrap`): 95% percentile intervals for per-target Pearson R
over row resampling *within each target* (2,000 resamples, linearly
interpolated percentiles, degenerate resamples — constant vector — skipped
and reported as `usable`).

- The RNG seed (default 20261130) and iteration count are **part of the
  convention**: same data + seed → byte-identical intervals.
- Targets with n < 3 report a point value only; a 2-row target's resamples
  either duplicate both rows or collapse to one, so an interval is vacuous.
- This is a stability diagnostic for the frozen cohort — how much the number
  moves under reweighting of the same rows — **not** a confidence interval
  about a population parameter, and not evidence about other prediction runs.

## Prediction fields (boltz-community636 adapter)

| Field | Meaning | Mass source |
|---|---|---|
| `raw` | Frozen double-head ensemble output | — |
| `mw_corrected_csv` | MW correction, frozen CSV mass column | CSV `mw` |
| `mw_corrected_cli` | MW correction recomputed in FP64 | CLI-recorded processed mass |
| `model1`, `model2` | Single-head outputs | — |

The correction is the upstream Boltz-2 transform
`1.03525938·raw − 0.59992683·mass^0.3 + 2.83288489` (frozen in the adapter),
applied after the fact; the CLI's own corrected values are cross-checked
row-wise to `≤ 1e-15` against the published MW JSON.

`probability_binary` is a classification probability, not a continuous
affinity prediction; it is deliberately **not** a scoreable field.

## Structure tracks (PXMeter packages)

`foldbench pxm` rescores Protenix PXMeter packages. Every track groups detail
rows by `cluster_id`; the row key is
`(model, eval_dataset, eval_type, ranker, subset)` for DockQ/LDDT and
`(model, eval_dataset, ranker, subset)` for RMSD (RMSD has no `eval_type`).
`eval_dataset` is required: PXM-Legacy mixes RecentPDB and AF3-AB in one table,
and dropping it silently overwrites 54 published rows.

| Track | Per-row value | Summary |
|---|---|---|
| `rmsd` | ligand RMSD; good = ≤ 2.0 Å. The 17 PoseBusters columns are per-row 0/1 indicators | cluster mean, then unweighted mean over clusters; all 17 per-check rates are reconciled |
| `dockq` | DockQ; acceptable = ≥ 0.23 | `avg_dockq_avg_sr` = threshold the cluster mean, then average clusters; `avg_dockq_sr_avg_sr` = threshold each row, cluster mean, then average clusters |
| `lddt` | LDDT | cluster mean, then unweighted mean over clusters |

- The two DockQ success rates are **different published conventions**, not
  alternatives foldbench chose between; both are emitted for every row.
- RMSD rows carry `pb_check_sr`: the 17 per-check pass rates under the same
  cluster-mean convention. These are reported next to `pb_all_valid_sr`, not
  collapsed into it — the failure profile is part of the result.
- Reconciliation tolerance is `1e-3` because published CSVs round to four
  decimals. This is a convention match, not the affinity track's `1e-12`
  bit-level reproduction.
- Upstream `ci_*` columns are bootstrap intervals produced by the PXMeter
  pipeline and are not recomputed. foldbench's own `--bootstrap` applies to
  the affinity cohorts only.

### Reporting rankings

foldbench does not emit a single leaderboard. Rankings are reported per
metric, ranker and subset, and the report keeps all of them. The six-package
fragility study (`artifacts/foldbench/m2-ranking-fragility-20261201/`) shows
why: at the `best` ranker the RMSD champion stays first under only 39% of the
other published rankers on average, and geometric success vs PoseBusters
validity rank models almost independently (Kendall τ 0.41). A top-model claim
without its metric, ranker and subset is not a foldbench result.

## Labels

Affinity labels are `log10(IC50 / µM)`. foldbench never refits, rescales, or
imputes labels; the label column is consumed as-is from the frozen data.
