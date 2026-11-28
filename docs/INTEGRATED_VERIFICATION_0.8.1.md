# Integrated numerical verification — v0.8.1

**Scope:** integrated numerical, application, documentation and reproducibility corrections, followed by qualification of the versioned v0.8.1 candidate. The evidence applies to the explicitly identified source trees.

## Tested revisions and environment

| Item | Value |
| --- | --- |
| Published baseline | `196a38e4b05e73ab7d2b8a97db16968706e9f670` |
| Original-solver regeneration branch | `68eb97b54b1925ba5821fa8a7df9322443ea4667` |
| Original-solver CI checkout | `4c6be008767d3f002d7f95c9cf291c3c70a5c24b` |
| Integrated branch | `ed74e2042ab78a236d961155ad6f4705d2aba4c4` |
| Integrated CI checkout | `299af0ab3fd0b77546ca4da8812bdc44c6c78152` |
| Integrated tree | `7a7f4bb40ec0a23782a4a12e9702f2f02d163fae` |
| Regeneration environment | Linux; Python 3.12.16; NumPy 2.5.5; SciPy 1.18.1; Matplotlib 3.11.2; Pillow 13.0.0 |

The merge checkout trees were checked against the corresponding branch trees. The original-solver control includes the reproducibility infrastructure and editorial changes to selected scripts, but not the numerical or application corrections. Matching third-party dependency versions were recorded in both regeneration artifacts.

- [Original-solver regeneration](https://github.com/MehdiSoroush/thermofem2d/actions/runs/46182141346)
- [Integrated push CI](https://github.com/MehdiSoroush/thermofem2d/actions/runs/46182184675)
- [Integrated pull-request CI](https://github.com/MehdiSoroush/thermofem2d/actions/runs/46182191805)
- [Integrated regeneration and artifacts](https://github.com/MehdiSoroush/thermofem2d/actions/runs/46182191701)

## Results

All four workflows completed successfully. The integrated regeneration job reported 223 passing tests and one skipped test. All 17 generation commands completed.

| Output classification against tracked reference | Original-solver control | Integrated solver |
| --- | ---: | ---: |
| Reference inventory | 119 | 119 |
| Byte-identical | 46 | 53 |
| Within numerical tolerance | 46 | 31 |
| Review required | 27 | 35 |
| Missing | 0 | 0 |
| New | 0 | 6 |
| Total generated | 119 | 125 |

The comparison uses relative tolerance 1e-8, general absolute tolerance 1e-12, and heat-flux component absolute tolerance 2e-11 W/m². Elapsed wall-clock time is treated as nondeterministic. These tolerances describe reproducibility rather than continuum error.

The 27 review-required paths in the control are also flagged in the integrated regeneration. They include 22 PNGs, the energy-timestep CSV, three thermal-shock CSV files with expanded schemas, and the thermal-shock JSON summary with additional fields. The eight additional flagged paths are four application summary JSON files and four overview figures with corrected version/validation metadata. The six additional outputs consist of four connectivity tables and two transient nodal temperature histories.

The presence of a shared flag is not evidence that the underlying outputs are identical. Review of original-versus-regenerated figures and complete disposition of numerical and structural differences are required before replacing the tracked reference outputs. Successful completion of the workflow alone is not acceptance of every difference.

## Scientific scope

The results provide regression and reproducibility evidence for the tested finite element implementation. They do not establish continuum accuracy for arbitrary coupled thermal shocks, external FEM agreement, convergence of continuous stress maxima, or design allowables. The original 2016 numerical solution remains unreproduced.

This record is retained independently of subsequent maintenance candidate versioning and regeneration. Workflow artifacts are subject to GitHub Actions retention limits.

## Versioned candidate qualification

The versioned candidate `0f4cf9471895d5fa20e4bb5825867770135ba290` and its pull-request checkout `cc835702e3f369c67070975ff277aac48d4d4425` have the identical tree `bd1758655f715242d6c475d3f11ac6aaaa4ccebc`. Both [push CI](https://github.com/MehdiSoroush/thermofem2d/actions/runs/46183075297) and [pull-request CI](https://github.com/MehdiSoroush/thermofem2d/actions/runs/46183079311) succeeded. [Full regeneration](https://github.com/MehdiSoroush/thermofem2d/actions/runs/46183079321) also succeeded, producing reference and candidate archives. All 119 reference and 125 candidate output SHA-256 hashes were independently checked against the comparison manifest.

| Classification | Versioned candidate |
| --- | ---: |
| Byte-identical | 52 |
| Within numerical tolerance | 31 |
| Review required | 36 |
| Additional exports | 6 |
| Missing | 0 |

All 36 review flags were inspected. The four application summaries and four overview images contain the corrected version and validation metadata; the manufactured-solution JSON contains a revised description of the analytical reference. The 22 nonidentical scientific PNGs were inspected alongside their published counterparts. The plotted trends, axes, legends and scientific interpretations were consistent, including roundoff-level differences in the manufactured-solution figures. Seven scientific PNGs have differing pixel dimensions; visual agreement is not pixel equivalence.

The three thermal-shock CSV tables retain all 22 cases and add four diagnostic columns; all common values satisfy the declared numeric comparison tolerance. The associated JSON contains the corresponding 88 additional fields. The energy-budget CSV contains 16 cases, with 23 numerical differences outside the general comparison tolerance confined to residual diagnostics. Maximum absolute differences are 1.175e-11 J (energy identity), 4.427e-12 (relative identity), 1.530e-6 N (mechanical residual), and 5.446e-5 W (thermal residual). These are precision-sensitive discrete residuals rather than evidence of a material change in the computed fields or energy terms.

The four new connectivity arrays have shapes 1792×3, 640×6, 1792×3 and 240×6 for the steady T3, steady T6, offset transient T3 and coupled transient T6 models, respectively. Indices are integral, in bounds and distinct within each element. The two temperature histories have 11 and 26 time rows, respectively; all values are finite, time coordinates increase strictly and the final temperatures agree exactly with the corresponding nodal output.

The reviewed artifact set was staged in a restricted review branch by [workflow run 46183753150](https://github.com/MehdiSoroush/thermofem2d/actions/runs/46183753150). All 125 regenerated output hashes were checked against the pinned comparison manifest, and the resulting 73 added or modified result-file blobs were transferred into the integration branch. The temporary staging workflow is excluded from the integration. The original v0.8.0 tag is retained. It does not establish independent external FEM validation or physical convergence of the coupled thermal-shock or continuous peak-stress predictions.

The comparison manifest SHA-256 is `a7910fb30255e8ae6e2eb9cdd1016f099cf3627eafe5e19c36123b15661ff8b9`. The reference and regenerated archives were obtained from workflow run 46183079321 (artifact IDs 15278731347 and 15278387380). Artifact retention is time limited.

## Regeneration after incorporation of reviewed outputs

At integration commit `7b2c73dd48774e6fe4a545f6576fd3134f099da5`, the [push numerical CI](https://github.com/MehdiSoroush/thermofem2d/actions/runs/46183839376), [pull-request numerical CI](https://github.com/MehdiSoroush/thermofem2d/actions/runs/46183843174) and [complete regeneration](https://github.com/MehdiSoroush/thermofem2d/actions/runs/46183843159) completed successfully. The regeneration job reported 223 passed tests and one skipped test. All 17 generation commands completed and the release integrity check passed for version 0.8.1 and 22 Markdown documents.

| Comparison against incorporated output inventory | Files |
| --- | ---: |
| Byte-identical | 123 |
| Within declared comparison criteria | 2 |
| Review required | 0 |
| Missing | 0 |
| New | 0 |
| Total | 125 |

The comparison used the tolerances and nondeterministic-field policy defined above. This result demonstrates reproducibility of the incorporated inventory under the recorded workflow environment; it does not establish independent physical validation. The subsequent documentation-only publication wording update does not change solver code or result files.
