# Integrated numerical verification — v0.8.1 development baseline

**Scope:** pre-version-update integration of numerical, application, documentation and reproducibility corrections. This record concerns the tested source tree and is not a validation certificate for a later release.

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
