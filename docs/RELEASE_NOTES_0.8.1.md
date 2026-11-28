# ThermoFEM-2D v0.8.1 — Numerical robustness and reproducibility

**Mehdi Soroush**

Version 0.8.1 provides maintenance improvements to the thermal and linear plane-stress thermoelastic finite element research package. The application-supported model remains a rectangular plate with a rectangular opening. Circular-hole and curved-field calculations remain dedicated verification modules.

## Changes

- Scale-aware element geometry and Jacobian evaluation; consistent integration of volumetric thermal loading on curved elements; validation of finite prescribed data and transient step counts.
- Input and reference-state checks in the Q4 solver, half-space thermal-shock comparison, energy audit and affine monotone thermal reference.
- Successful command-line exit status, package-derived version labels, and consistent management of optional outputs when an output directory is reused.
- Streamlit solution persistence for unchanged configurations; invalidation when inputs change.
- Zero-based element connectivity for all CLI cases and nodal temperature histories for transient analyses.
- Scientific editorial revisions and an artifact-based workflow for clean regeneration of all 17 numerical and graphical generation commands.

## Verification evidence

The integrated pre-version-update source tree passed both platform-matrix CI workflows and the complete results-generation workflow. The latter reported 223 passing tests and one skipped test, 119 existing outputs regenerated and six additional exports. The exact tested revisions, run links, output classifications and limitations are recorded in [Integrated verification](INTEGRATED_VERIFICATION_0.8.1.md).

The versioned candidate subsequently passed both numerical CI workflows and all 17 regeneration commands. The generated inventory and original published outputs were compared using their recorded hashes, structured numerical values and visual review of all 26 nonidentical figures. See [the candidate qualification](INTEGRATED_VERIFICATION_0.8.1.md#versioned-candidate-qualification). The reviewed result artifacts have been incorporated from the hash-verified regeneration archive. The [subsequent regeneration of the incorporated outputs](https://github.com/MehdiSoroush/thermofem2d/actions/runs/46183843159) reproduced all 125 files: 123 were byte-identical and two satisfied the declared comparison criteria, with no unresolved flags.

## Scope

The release does not establish independent external-FEM validation, convergence of continuous peak stresses, general curved-hole dynamic accuracy, or material failure predictions. The historical 2016 MATLAB numerical results have not been independently reproduced. No new experimental data are introduced.
