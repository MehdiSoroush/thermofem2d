# v0.8 numerical-output reproducibility audit

**Status:** Reproducibility demonstrated for selected outputs within documented tolerances, with four qualified graphical comparisons.  
**Repository:** `MehdiSoroush/thermofem2d`  
**Audited commit:** [merged PR #10, `ba29e63abb6d84fa267029ea3391ba9a348f4d32`](https://github.com/MehdiSoroush/thermofem2d/commit/ba29e63abb6d84fa267029ea3391ba9a348f4d32)  
**Historical result comparison:** `6d4dcb000c321858ae6a4fb22582041896c7098f` → `91a1566a63172b37767a7412458748dd786c8641`  
**Evidence basis:** execution logs, machine-readable comparison reports and visual inspection of four figures. The assessment concerns numerical-output reproducibility rather than independent physical validation.

## Method

An isolated repository checkout at the audited commit was used to regenerate 77 tracked numerical and graphical outputs with the 12 commands specified in the results-generation workflow. The target files were removed from the isolated checkout before regeneration. The 77 files comprised 73 outputs modified in the previous automated results commit and four Kirsch verification outputs introduced by PR #10.

**Local comparison environment:** Windows; CPython 3.14.10; NumPy 2.5.4; SciPy 1.18.1; Matplotlib 3.11.2; Pillow 13.0.0. The published results were produced in the repository's GitHub Actions workflow under a potentially different Python and plotting environment. Exact image bytes were not assumed to be portable.

## Results

| Check | Observed result | Disposition |
| --- | ---: | --- |
| Clean regeneration commands | 12 / 12 succeeded | Pass |
| Target outputs present after regeneration | 77 / 77 | Pass |
| CSV/JSON structured output comparisons | 31 / 31 passed under declared tolerances | Pass |
| PNG images identical at pixel level | 42 / 46 | Pass |
| PNG images nonidentical but visually reviewed | 4 / 46 | Qualified acceptance |

The refined structured-output comparison used `rtol=1e-8` and general `atol=1e-12`. Only heat-flux components were given a separate near-zero absolute tolerance `2e-11 W/m²`. The original strict comparison had flagged two heat-flux CSV files because reference values of order `1e-11 W/m²` regenerated as zero. The largest absolute differences recorded in those files were below `9e-10 W/m²`, on fields with representative nonzero fluxes of order `10^3 W/m²`. Allowing a near-zero tolerance is a reproducibility convention, **not** an accuracy bound for the continuum model.

## Four graphical differences

The following files were regenerated but were **not pixel-identical**:

1. `results/verification/coupled_manufactured_displacement.png`
2. `results/verification/coupled_manufactured_temperature.png`
3. `results/verification/kirsch_hole_angular_stress.png`
4. `results/verification/kirsch_stress_convergence.png`

A three-column montage (published, regenerated, enhanced difference) was reviewed for curve agreement, axis values, labels, markers and benchmark trend interpretation. The curves and scientific interpretations were visually consistent. The enhanced differences were concentrated at text, grid/line and marker edges and numerically tiny traces. The precise cause of the pixel differences was **not established**, and they are not described as pixel-identical.

Near-machine-precision manufactured-field errors are numerical precision checks and must not be extrapolated to general continuum accuracy.

## Boundary of this conclusion

The audit supports **reproducibility of the selected outputs at the audited commit within documented tolerances**. It does **not** demonstrate agreement against a matched external FEM solver, certify continuous stress maxima, prove curved-hole dynamic convergence, or validate thermal-shock material failure predictions. Original 2016 MATLAB model results were not recovered.

**Release-head qualification:** An automated results-publishing commit following PR #10 modified three generated verification outputs. This regeneration audit applies to `ba29e63`, whereas v0.8.0 was released at `196a38e4b05e73ab7d2b8a97db16968706e9f670` on 19 November 2026. The [release-head CI workflow](https://github.com/MehdiSoroush/thermofem2d/actions/runs/44530688227) completed successfully. The regeneration audit was not repeated at the final tag; byte-level provenance of the three subsequent changes remains outside this assessment.
