# Datasets

## boltz-community636 (CASP16 affinity, frozen)

The frozen inputs for the Boltz #636 reproduction layer. Source: the community
reconstruction [AubakirovArman/boltz-h200-research] pinned at commit
`9b7284b164e6ee4f2ff6f95f2a79cdbb8139af44`; all rights remain with the original
authors (see their repository for licensing). foldbench does not redistribute
the files; fetch them yourself with `gh` (GitHub CLI):

```bash
pin=9b7284b164e6ee4f2ff6f95f2a79cdbb8139af44
mkdir -p boltz-community636 && cd boltz-community636
for path in reports/casp16-issue636/predictions-and-labels.csv \
            reports/casp16-issue636/MW_INPUT_CLARIFICATION.json; do
  name=${path##*/}
  gh api -H 'Accept: application/vnd.github.raw+json' \
    "repos/AubakirovArman/boltz-h200-research/contents/$path?ref=$pin" > "$name"
done
foldbench manifest . predictions-and-labels.csv MW_INPUT_CLARIFICATION.json
foldbench verify .
```

Expected SHA-256 (the manifest command pins them automatically):

| File | SHA-256 |
|---|---|
| `predictions-and-labels.csv` | `fac5ac37…f3d3bbfb` |
| `MW_INPUT_CLARIFICATION.json` | `004dc7aa…9f63a71c` |

The optional identity audit (19 excluded rows: 17 stereochemistry-only, 2
graph-different) can be regenerated from the M0 result.json `identity_mismatches`
mapping as a JSON list of `{id, target, type}`.

### Reference numbers (M0 audit, 2026-11-30)

Full cohort, `mw_corrected_cli`, Pearson: per-target L1000 0.5364802168647806,
L3000 0.6556319062104533; uniform 0.5960560615376169; weighted
**0.6411634867899073**. Retained 121: weighted 0.6184316738338826; at the
original 17:123 mix 0.6073489910362749. The full test
(`FOLDBENCH_M0_BUNDLE=… pytest -q tests/test_m0_regression.py`) asserts every
one of these to `1e-12`.

Ranking stability (`--bootstrap`, seed 20261130, 2000 resamples): full-cohort
95% intervals — L1000 `[-0.0004, 0.7801]` (n=17), L3000 `[0.5452, 0.7475]`
(n=123); retained 121 — L1000 `[-0.3368, 0.5931]` (n=12), L3000
`[0.5504, 0.7616]` (n=109). The L1000 interval touching zero at n=17 is the
quantitative form of the M0 sensitivity finding.

[AubakirovArman/boltz-h200-research]: https://github.com/AubakirovArman/boltz-h200-research

## pxm-structure (PXMeter benchmark packages, frozen)

Protenix's official benchmark packages (download links in Protenix's
`docs/model_1.0.0_benchmark.md`) carry per-prediction `*_details.csv` plus
published `*_results.csv` summaries. foldbench rescores the details and
reconciles against the summaries. Six result packages are verified (2026-12-01):

| Package | Tracks | Published rows | Numbers | Max deviation |
|---|---|---|---|---|
| `PXM-22to25-Ligand` | rmsd + dockq + lddt | 815 | 4,594 | 4.99e-05 |
| `PXM-2024` | rmsd + dockq + lddt | 2,553 | 10,010 | 5.00e-05 |
| `PXM-22to25-Ab-Ag` | dockq + lddt | 814 | 1,900 | 5.00e-05 |
| `PXM-2025` | rmsd + dockq + lddt | 1,833 | 6,970 | 5.00e-05 |
| `PXM-2025-H2` | rmsd + dockq + lddt | 2,159 | 8,422 | 5.00e-05 |
| `PXM-Legacy` | dockq + lddt | 538 | 1,292 | 4.99e-05 |
| **total** | | **8,712** | **33,188** | **5.00e-05** |

Pinned tarball SHA-256: Ligand `d4b67d1b…72a54ff`, PXM-2024 `b37fe6b4…d0ce23`,
Ab-Ag `a9180667…d4b57c`, PXM-2025 `83fc685b…352296`, PXM-2025-H2
`242cfdf2…e886ac`, Legacy `a5672ef0…9d782f`; per-file hashes are in each
package's manifest. Two further downloads are raw-only (no `*_results.csv`), so
`foldbench pxm` does not apply; they have their own adapters below.

```bash
# fetch a tar.gz, then:
tar -xzf PXM-2024.tar.gz -C pkg && cd pkg/PXM-2024
foldbench manifest . RMSD_details.csv RMSD_results.csv \
    DockQ_details.csv DockQ_results.csv LDDT_details.csv LDDT_results.csv
foldbench pxm . --track all --json report.json
# one track: --track rmsd | dockq | lddt  (default rmsd)
# --track all selects only the tracks whose files are present (Ab-Ag has no RMSD)
```

**Verified conventions** (published CSVs round to 4 decimals, hence the 1e-3
tolerance):

| Track | Convention |
|---|---|
| `rmsd` | group by `cluster_id`; per-row value (mean for averages, 0/1 indicator for success rates); cluster mean; unweighted mean over clusters. "Good pose" = ligand RMSD ≤ 2.0 Å, applied per row. Each of the 17 per-check PoseBusters columns is reconciled under the same 0/1 → cluster-mean convention (22 numbers per row). |
| `dockq` | group by `cluster_id` within `(model, eval_type, ranker, subset)`. `avg_dockq_avg_sr` thresholds the **cluster mean** DockQ at 0.23; `avg_dockq_sr_avg_sr` thresholds **each row**, averages within the cluster, then averages clusters. |
| `lddt` | group by `cluster_id` within `(model, eval_type, ranker, subset)`; cluster mean; unweighted mean over clusters. |

Additional details:

- `pb_all_valid` = all 17 PoseBusters check columns equal 1 for the row.
- DockQ's two success rates can disagree substantially, and how much is
  dataset-dependent: Ligand has 26/204 rows differing by ≥0.10 (max 0.50),
  while PXM-2024's max gap is 0.075 and Ab-Ag's is 0.050. Both are reported
  rather than picking one silently.
- PoseBusters failures are concentrated rather than diffuse: at `best`/`All`,
  `minimum_distance_to_protein`, `tetrahedral_chirality` and
  `internal_steric_clash` are the weakest checks on both the Ligand and
  PXM-2024 packages, and an invalid row fails only 1.2–1.4 checks on average.
  PB validity and RMSD success are close to independent (Pearson 0.237 on
  Ligand's 138 rows, 0.338 on PXM-2024). Profiles:
  `artifacts/foldbench/m2-pxm-recon-20261201/posebusters-profile.json` and
  `artifacts/foldbench/m2-multipkg-20261201/PXM-2024-posebusters-profile.json`.
- Row keys are `(model, eval_dataset, ranker, subset)` for RMSD and
  `(model, eval_dataset, eval_type, ranker, subset)` for DockQ/LDDT.
  `eval_dataset` is not optional: PXM-Legacy mixes RecentPDB and AF3-AB in one
  results table, and dropping that dimension collapses its 216 DockQ rows to
  162 unique keys (max cluster-count mismatch 61) before reconciliation.
  `eval_type` (Protein-Protein, DNA-Protein, DNA-DNA, DNA-RNA, RNA-Protein,
  RNA-RNA, Intra-Protein, Intra-Ligand, Intra-DNA, Intra-RNA) and `subset`
  (All, Antibody=False, Antibody=True, Monomer, Peptide, Cyclic-Peptide) are
  likewise part of the key; collapsing to `(model, ranker)` would mix
  conventions.
- Upstream `ci_*` bootstrap columns are not recomputed by foldbench.

Unlike the affinity track's `1e-12` bit-level reproduction, this track's
tolerance is `1e-3`: the reconciliation matches a convention against
4-decimal published numbers, not a full-precision artifact.

## foldbench-raw (external FoldBench benchmark package, frozen)

The external [FoldBench](https://github.com/BEAM-Labs/FoldBench) package
(Nature Communications 2025) as shipped by Protenix's benchmark page —
`foldbench.tar.gz`, pinned `5a4ba54f…20a1e0b4` (2026-12-02). It contains
`raw/<model>/*.csv` per-prediction metrics for 9 task families × 2 Protenix
versions (5 seeds × 5 samples per interface) and **no summary rows**: the
upstream leaderboard numbers come from the maintainers' own
`task_score_summary.py`, which is not shipped in the package.

`foldbench foldbench-raw <pkg-dir>` rescores every family under an explicit
convention (see the adapter docstring): group by interface, drop blank-metric
rows before best-row selection, best row = highest `ranking_score`
(`--ranker best_max`/`best_min` as alternatives), success = DockQ ≥ 0.23
(protein-DNA/RNA from the `*_dockqv2.csv` files) or, for protein-ligand,
RMSD < 2.0 Å **and** LDDT-PLI > 0.8; monomers report mean LDDT.

**This track reconciles against nothing.** Under the drop-missing convention
(matching upstream's `dropna` semantics) Protenix-v1 scores PP 75.54% /
Ab-Ag 53.29% / Lig 63.93% (interfaces = 278/167/549); counting interfaces
with no scored prediction as failures gives 75.27 / 51.74 / 62.90. The
upstream README row is 68.18 / 34.13 / 50.70, so the deltas are **+7.1 /
+17.6 / +12.2 pp — and they are not attributed**. What was tested and ruled
out: the failed/missing-prediction denominator (issue #23 moves the upstream
number *up*, the wrong direction), pdb-level aggregation, ranker choice
(`rank`/`best_max`/`best_min`), threshold boundary variants, the
`results/intersection_*` pair subsets, and seed/sample conventions. The
README's "targets released after 2023-01" cohort cannot be reconstructed
from the package (the CSVs carry no release dates), and deposit-date splits
from RCSB do not close the gap — so the remainder sits in the upstream
target set/clustering and evaluation run, outside the package. foldbench
reports its own numbers plus the delta and names the unexplained residue;
it does not claim reproduction.

```bash
# fetch foldbench.tar.gz, then:
tar -xzf foldbench.tar.gz -C pkg && cd pkg/foldbench
foldbench manifest . $(cd raw && find . -name '*.csv' | sed 's|^\./|raw/|')
foldbench foldbench-raw . --model-dir Protenix-v1 --json out.json
# --ranker rank (default) | best_max | best_min
```

## runs-n-poses (per-pose protein-ligand package, frozen)

`runs-n-poses.tar.gz` from the same page, pinned `bc635679…9088bdb`
(2026-12-02). One CSV per model (~108k rows; a pose is
`(target, ligand_instance_chain)`, one row per pose per ligand instance),
again with no published summaries.

`foldbench runs-n-poses <pkg-dir> --csv Protenix-v1.csv` scores poses
(RMSD < 2.0 Å) under three selection rules side by side:

| Selection | Protenix-v1 | Protenix-v0.5.0 |
|---|---|---|
| `rank` (highest ranking_score) | 67.75% | 64.78% |
| `min_rmsd` (oracle best pose) | 77.77% | 75.30% |
| `first` (file order) | 66.63% | 64.29% |

The ~10 pp rank-to-oracle gap is the point of this track: "a correct pose
was sampled" and "the ranker put it first" are different claims, and only a
raw per-pose layer can separate them.

```bash
tar -xzf runs-n-poses.tar.gz -C pkg && cd pkg/runs-n-poses
foldbench manifest . Protenix-v1.csv Protenix-v0_5_0.csv
foldbench runs-n-poses . --csv Protenix-v1.csv
```

## chai-1 (no results-level package; not adapter-able yet)

Chai Discovery publishes model weights and exactly one evaluation asset,
`chaiassets.com/chai-1/paper/assets/posebusters_predictions.zip` (pinned
`a99f1812…f9fc`, 427 predicted PDB structures for the PoseBusters V2 set,
ligands as ATOM records, B-factor column = confidence). There are no
per-target score tables anywhere official (repo, HuggingFace, chaiassets),
and third-party rescoring requires PoseBusters reference structures + RDKit —
the same path as chai-lab#280 ("Reproducibility of benchmark evaluation",
open). A structure-level Chai adapter is therefore deferred until either a
PXMeter-style results package or an in-scope structure-scoring track exists.

## Adding a dataset / adapter

1. Add a loader `load_records(bundle) -> Sequence[Record]` under
   `src/foldbench/adapters/`, register it in `registry.py`.
2. Pin every input file in a manifest; verify in `load_records` via
   `FrozenBundle`.
3. Add synthetic tests plus (where reference numbers exist) a frozen-cohort
   regression with a `1e-12` tolerance.
4. Document the fields and their provenance in `docs/conventions.md` and here.

## Convention-comparison reports (`foldbench compare`)

`foldbench compare` builds a report from the same frozen bundles without
ever producing a leaderboard. Its three blocks are separated by convention
kind and never merged:

- **selection** — same frozen units under different selection rules (e.g.
  runs-n-poses rank vs in-package oracle vs first valid row). The block
  states that the spread measures selection sensitivity, not model quality.
- **denominator** — same selection with missing units counted as failures
  vs excluded; coverage (units with a valid metric) is attached to every
  rate.
- **external** — numbers published outside the frozen package, each with a
  closed-vocabulary status: `reconciled` (matched against a published
  artifact), `partially_comparable` (same family, documented convention
  difference), or `not_comparable` (upstream cohort/pipeline not
  reconstructable — currently the FoldBench README row, per
  `artifacts/foldbench/m3-raw-layer-20261202/AUDIT.md`).

Cross-model comparisons are computed only over the common unit key set and
state its size; no winner is declared anywhere in the output, and golden
fixture tests pin these invariants.

```bash
foldbench compare <pkg-dir> \
    --rnp-csv Protenix-v1.csv --rnp-csv2 Protenix-v0_5_0.csv \
    --rnp-label1 Protenix-v1 --rnp-label2 Protenix-v0.5.0 \
    --fbr-family interface_protein_protein --ext-readme 68.18 \
    --json report.json --html report.html
```
