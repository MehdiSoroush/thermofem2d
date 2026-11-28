# Change history

## 0.8.1 — Numerical robustness and reproducibility

- Improved scale-aware affine and curved element calculations, volumetric heat-source integration, and input validation.
- Strengthened independent Q4, thermal-shock, monotone-reference and coupled-energy verification safeguards.
- Corrected command-line exit status, version metadata and Streamlit result persistence; added connectivity and transient temperature exports.
- Refined scientific documentation and replaced automatic result publication with reviewable full-inventory regeneration.
- Documented integrated regression and regeneration evidence; external physical validation and continuum peak-stress convergence remain outstanding.

## 0.8.0 — November 2026 (circular-hole and curved T6 research verification)

- Added a standalone circular-hole geometry utility with eccentric-hole placement, T3 polygonal boundaries, and conforming quadratic T6 geometric edges.
- Added sampled isoparametric-Jacobian checks, numerical area/perimeter integration, exact-geometric convergence datasets and figures, and dedicated regression tests.
- Added an explicit circular geometry-to-field assembly adapter, curved T6 Jacobian and higher-order volume quadrature, and geometric-metric integration of quadratic boundary heat fluxes and tractions.
- Extended thermal conductivity/capacity, plane-stress stiffness, consistent mechanical mass, thermal expansion/coupling, and centroid stress/heat-flux sampling to curved T6 elements, while retaining the affine discretization path for existing rectangular-hole models.
- Verified harmonic steady conduction, elastic constant-strain and thermal-expansion patches, consistent thermal/structural mass, reciprocal coupling work, and curved-boundary load resultants; added reproducible tables and figures.
- Added independent x-loaded Kirsch plane-stress displacement/stress formulas, one-sided hole-edge stress sampling for T3/T6, an analytical-exterior Dirichlet convergence study, and a separate finite-width uniform-traction comparison. Published raw stress and displacement error tables, angular plots, and gross/net normalized sampled stress factors. Continuous peak-stress certification, external cross-FEM validation, and curved two-way transient accuracy remain outside the verified scope.
- Kept circular geometry separate from general CLI/Streamlit model dispatch.

## 0.7.0 — November 2026 (experimental thermal-shock verification)

- Investigated abrupt versus smooth mechanical excitation and dynamic Q4/T6 mode and field convergence on perforated plates.
- Added geometrically graded thermal-shock verification meshes, local semi-infinite analytical profiles and surface-flux comparisons.
- Added an explicitly **lower-order** monotone heat-conduction reference with lumped capacity and graph diffusion, preserving pure-conduction bounds and discrete heat accounting; it does not replace quadratic T6 heat interpolation in the ordinary solver.
- Added reciprocal thermoelastic energy-budget postprocessing and adiabatic strain-rate feedback sign checks; reported persistent numerical sensitivity of short-time coupled cooling.
- Documented limitations of Q4–T6 cross-discretization agreement, numerical thermal diffusion, unresolved coupled-field convergence, and use for engineering design.
- Extended automated tests and reproducible numerical datasets, with independent high-cost research refinements separated from the fast release regression suite.

### Coupled-energy audit details

- Added independent post-processing of mechanical kinetic energy, strain energy, quadratic thermal perturbation energy, thermal boundary reaction power, conductivity loss, backward-Euler numerical damping, and mixed-time coupling correction.
- Added analytic adiabatic tensile-strain cooling sign benchmark and tests covering T3, T6 and independently assembled Q4 for both consistent and monotone thermal schemes.
- Recorded 64-to-2048-step time refinements exposing severe discretization sensitivity of sub-reference temperatures despite closure of the discrete energy identity.
- Retained the previous production solver API and numerical kernels; independent validation of coupled thermal-shock design predictions remained outstanding.

## 0.6.0 — 13 November 2026 (continuum-manufactured coupled transient verification)

- Added analytically derived strong-form coupled continuum body forces and heat sources for a smooth quadratic-in-space exact solution; implemented a dedicated all-boundary time-dependent Dirichlet verification harness for T3, T6 and independently assembled Q4.
- Added a nonzero-acceleration variant to exercise consistent structural inertia as well as thermal strain-rate feedback; added a feedback-disabled negative control.
- Measured convergent T3/Q4 spatial RMS errors and T6 recovery of exactly representable quadratic fields to numerical precision.
- Investigated the earlier abrupt-load T6/Q4 discrepancy separately: static differences shrink below 1%, but the short-time dynamic difference persists under time-step refinement; the discrepancy remained unresolved at this milestone.
- Added reproducible error/diagnostic CSVs and scientific plots, dedicated tests, CI regeneration, and transparent methodology.
- Corrected the stale package `__version__` string and added a version-consistency check.



## 0.5.0 — November 2026 (independent spatial Q4 comparison)

- Implemented a separately assembled Q4 reference finite element solver for rectangular perforated plates with two-way plane-stress thermoelastic coupling.
- Added Q4 quadrature, geometry, matrix, thermodynamic-feedback and analytical patch tests; 10 new automated tests.
- Produced matched-vertex T3/T6–Q4 transient temperature and displacement difference plots and CSV tables.
- Explicitly documented significant unresolved spatial disagreement, especially T6–Q4 displacement differences; not presented as independent continuum validation.


## 0.4.0 — November 2026 (temporal reference, energy budget, refinement)

- Added independently implemented DOP853 time integration of the *same* T3/T6 coupled semi-discrete equations for assessing Newmark/BE temporal accuracy.
- Added physically derived source-free/insulated thermoelastic energy/dissipation diagnostic and temporal convergence checks.
- Added controlled affine initial-temperature fields to the transient T3/T6 paths.
- Added machine-readable temporal/energy tables, exploratory spatial-sensitivity data and figures.
- Validated positive absolute reference temperatures for the coupled model; expanded tests and CI.
- Explicitly documented the limits of shared spatial matrices and the unresolved independent FE comparison.


## v0.3.0 — 12 November 2026

- Added a monolithic **two-way coupled transient plane-stress** solver for T3 and T6.
- Assembled a consistent mechanical mass and reciprocal thermal/mechanical matrices; implemented a combined Newmark average-acceleration and backward-Euler time integrator.
- Added a reproducible coupled T6 case, transient field histories, heat and mechanical-response plots, and a Streamlit mode selector.
- Added dedicated coupling/residual tests and documentation of the plane-stress reduction and historical-source distinctions.
- Preserved the sequential thermal/quasi-static baseline; no historical MATLAB or Abaqus reproduction is claimed.

## v0.2.0 — 12 November 2026

- Added conforming quadratic T6 elements with globally shared midside nodes,
  exact quadratic-edge constant loads and degree-four triangular quadrature.
- Generalized thermal conductivity/capacity, plane-stress stiffness,
  thermal-expansion loading, heat flux and centroid stress recovery to T3/T6.
- Added a T6 selector in the Streamlit interface and CLI JSON configurations.
- Added source-accurate T6 formulation notes and T3-versus-T6 numerical comparison.
- Added nine analytical and numerical T6 verification tests; graphical interface checks are exercised separately in CI.
- Retained **one-way** coupling; historical 2016 fully coupled three-field T6 not reconstructed.


## v0.1.1 — 12 November 2026

- Added analytically specified harmonic thermal and affine constant-strain patch tests on perforated meshes.
- Added quadratic manufactured heat-conduction benchmark with reproducible six-level convergence data and plot.
- Added transient diffusion energy-decay verification, CLI/export and plotting tests (27 passing numerical/post-processing tests).
- Added Fourier heat-flux recovery and raw element CSV, magnified deformed-mesh visualization, and a six-panel results overview.
- Introduced a Streamlit end-to-end smoke test, subsequently incorporated into the GitHub Actions workflow.
- Retained the documented scope: T3, one-way heat-to-mechanics coupling, quasi-static plane stress; historical T6 two-way coupling not yet recovered.

## v0.1.0 — 12 November 2026

- Established a standalone Python package and optional Streamlit interface.
- Implemented a geometry-conforming triangular mesh for a rectangular plate with a movable/resizable rectangular opening.
- Added T3 steady/transient thermal FEM, one-way plane-stress mechanical FEM and thermal-expansion loading.
- Added numerical tests, synthetic verification cases, CSV export and computed scientific plots.
- Documented the 2016 source and differences between the historical coupled T6 formulation and this narrower 2026 baseline.
