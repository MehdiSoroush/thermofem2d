# ThermoFEM-2D

**Mehdi Soroush** · Finite Element Research Software

[![Numerical verification](https://github.com/MehdiSoroush/thermofem2d/actions/workflows/ci.yml/badge.svg)](https://github.com/MehdiSoroush/thermofem2d/actions/workflows/ci.yml)

**Parametric finite element analysis of a perforated plate under thermal loading**

> **v0.8.1 maintenance release candidate — numerical robustness and reproducibility.** See the [maintenance release notes](docs/RELEASE_NOTES_0.8.1.md) and [integrated verification record](docs/INTEGRATED_VERIFICATION_0.8.1.md). The v0.8.0 baseline introduced circular-hole and curved-element verification. This version adds circular-hole geometry, curved T6 isoparametric field assembly, and static analytical Kirsch/finite-width stress benchmarks. The CLI and Streamlit interface support rectangular openings; circular-hole models are dedicated verification utilities. Sampled peak stresses and short-time coupled thermal-shock responses remain outside the validated engineering-design scope.

![Six-panel computational overview: temperature, displacement, element-centroid von Mises stress, Fourier heat flux, T3 mesh and displayed deformed geometry](results/figures/overview.png)

## Overview

ThermoFEM-2D is a Python finite element research package for thermal and thermoelastic analysis of perforated plates. Its research origins date to a 2016 MATLAB study of classical coupled thermoelasticity using six-node quadratic triangles with three nodal unknowns (`u_x`, `u_y`, `theta`).

The Python formulation, developed in 2026, is an independent implementation of a reduced plane-stress model. Version 0.2 introduced verified straight-sided T6 elements; v0.3 added **dynamic mechanical inertia and two-way thermoelastic coupling**; v0.4 added **independent-in-time reference integration and energy-budget checks** for both T3 and T6; v0.5 added an **independently assembled Q4 quadrilateral reference** for spatial comparisons; v0.6 added a **continuum-manufactured exact coupled transient benchmark** and diagnoses the outstanding abruptly loaded T6–Q4 disagreement. Algebraic and analytical limiting cases provide numerical verification. Reproduction of the original 2016 matrices and numerical results remains outstanding. See [coupled dynamics](docs/COUPLED_DYNAMICS.md), [source audit](docs/SOURCE_AUDIT.md), and [formulation](docs/FORMULATION.md).

## v0.8 circular-hole and curved-field research extensions

Version 0.8 extends the **verification modules**, not the ordinary model-configuration interface. A separate circular-hole mesh utility supports polygonal T3 and quadratically curved T6 geometry, with numerical area/perimeter and Jacobian checks. An explicit adapter provides curved T6 finite-element field assembly for steady thermal and linear plane-stress operators, consistent mass and reciprocal thermoelastic coupling terms. Analytical harmonic conduction and elastic patch tests assess these operators.

The [Kirsch benchmark](docs/KIRSCH_STRESS_CONCENTRATION.md) compares unsmoothed, one-sided hole-edge stresses against an exact plane-stress solution under **analytically prescribed exterior displacements**. A second study applies uniform exterior tractions to finite-width plates; those sampled stress factors describe a different boundary-value problem and must not be equated with the infinite-plane value of three. See the [v0.8 release notes](docs/RELEASE_NOTES_0.8.0.md), [verification status](docs/VALIDATION_STATUS.md), and [reproducibility audit](docs/REPRODUCIBILITY_AUDIT_0.8.0.md) for evidence and limits.

## Experimental v0.7 verification extensions

Version 0.7 includes reproducible [dynamic-wave comparisons](docs/DYNAMIC_WAVE_VALIDATION.md), [graded-mesh thermal-shock benchmarks](docs/THERMAL_SHOCK_BOUNDARY_LAYER.md), a [monotone pure-conduction reference](docs/POSITIVITY_AND_THERMAL_CONSERVATION.md), and a [discrete coupled-energy audit](docs/COUPLED_ENERGY_BUDGET.md). These studies explain why a coarse transient Q4–T6 comparison exhibited large differences and quantify time-integration sensitivity. The monotone T6-node thermal reference uses **piecewise-linear subtriangles**; it is not a bound-preserving quadratic T6 method. The coupled energy ledger is an algebraic identity check, not a continuum accuracy certificate. The application CLI and Streamlit interface retain their existing capabilities; the new graded-mesh models are research verification modules rather than supported general-purpose configuration options.

See the [v0.7.0 release notes](docs/RELEASE_NOTES_0.7.0.md) and [validation evidence and unresolved limitations](docs/VALIDATION_STATUS.md) before reusing numerical results.

## Circular-hole geometry and curved-element verification

The experimental [`circular_geometry`](src/thermofem2d/circular_geometry.py) module generates conforming T3 polygonal and curved T6 isoparametric **geometry-only** meshes for a centred or eccentric circular opening. It includes geometric Jacobian sampling and independently reproducible plate-area and hole-perimeter convergence checks. The implementation and its validation are described in [circular-hole geometry](docs/CIRCULAR_GEOMETRY.md).

**Field-assembly extension:** The explicit [`circular_field_mesh`](src/thermofem2d/curved_field.py) adapter permits the standalone circular geometry to be used in the thermal conductivity/capacity, elastic stiffness, structural mass, and reciprocal coupling assembly functions. These functions account for curved T6 Jacobians and integrate loads along curved edges. Analytical steady-conduction and elastic patch checks are documented in [curved-field verification](docs/CURVED_FIELD_ASSEMBLY.md) and [the computed heat-convergence plot](results/verification/circular_curved_heat_convergence.png).

**Stress verification extension:** The [Kirsch stress-concentration benchmark](docs/KIRSCH_STRESS_CONCENTRATION.md) tests the raw one-sided circular-boundary T3/T6 stresses against an exact infinite-plane solution with prescribed analytical exterior displacements. It separately studies uniformly loaded finite-width plates and explicitly distinguishes gross from net stress normalization. The [computed stress-convergence figure](results/verification/kirsch_stress_convergence.png) and [angular stress plot](results/verification/kirsch_hole_angular_stress.png) show the results without smoothing inferred stress maxima.

**Scope restriction:** Circular geometry is not selectable in the normal CLI or Streamlit solver. Continuous peak-stress convergence, matched independent FEM validation, and curved transient coupled responses remain unresolved; these studies do not certify engineering design stresses or arbitrary transient loads.

## Current capabilities

- Rectangular plate with one **movable and resizable rectangular through-hole** (geometry-fitted mesh; all coordinates in metres).
- Selectable **three-node linear (T3)** and **six-node quadratic (T6)** triangular elements, with shared midside nodes, consistent quadratic edge loads, and sparse global assembly and correct element orientation.
- **Steady-state** isotropic Fourier heat conduction and **transient** conduction using a consistent heat capacity matrix and implicit backward Euler.
- **Monolithic fully coupled linear transient plane-stress thermoelasticity:** consistent structural mass, reciprocal thermal expansion and strain-rate feedback matrices, and Newmark/backward-Euler integration for T3 and T6.
- Prescribed temperatures on named boundaries; constant imposed inward heat flux and uniform volumetric heat sources.
- Linear, small-strain **plane-stress** elasticity with thermal-expansion loads and optional constant mechanical tractions.
- Separately prescribed `ux` and `uy` on named boundaries with incompatible thermal corner values rejected.
- Temperature, displacement magnitude, and **element-centroid** von Mises stress contour plots; **element-centroid Fourier heat-flux maps**, deformed-mesh visualization with a stated magnification factor, mesh inspection, zero-based element connectivity, transient nodal temperature histories, and CSV/JSON results.
- Optional interactive Streamlit interface (geometry sliders and interactive parameter configuration).
- Reproducible analytical checks, high-accuracy independent **temporal** reference integration, a **separate Q4 reference FEM** for spatial cross-checks (not an application-selectable element yet), a **continuum-manufactured coupled transient benchmark**, linearized thermoelastic energy-budget diagnostics, mesh/time-step sensitivity studies, and GitHub Actions tests.

## Quick start

Requires Python 3.11+.

```bash
python -m venv .venv
# Windows PowerShell: .venv\Scripts\Activate.ps1
# Linux/macOS: source .venv/bin/activate
python -m pip install -e ".[dev]"
python -m pytest -q
python -m thermofem2d.cli --config examples/steady_plate.json --out results
python -m thermofem2d.cli --config examples/offset_hole_transient.json --out results-offset
python -m thermofem2d.cli --config examples/steady_plate_t6.json --out results-t6
python -m thermofem2d.cli --config examples/coupled_plate_t6.json --out results-coupled
python examples/scripts/mesh_study.py
python examples/scripts/verify_manufactured.py
python examples/scripts/compare_elements.py
python examples/scripts/verify_coupled_convergence.py
python examples/scripts/verify_q4_spatial.py
python examples/scripts/verify_manufactured_coupled.py
python examples/scripts/verify_curved_fields.py
python examples/scripts/verify_kirsch.py
python examples/scripts/check_release_integrity.py
```

Optional graphical interface:

```bash
python -m pip install -e ".[app]"
streamlit run app.py
```

**Streamlit is an optional interface.** The numerical solver and command-line verification do not require it; dedicated UI smoke tests run separately in GitHub Actions.

## Geometry and boundary configuration

All inputs are in JSON files in `examples/`:

```json
{
  "geometry": {"width": 2.0, "height": 2.0,
               "hole_width": 0.24, "hole_height": 0.20,
               "hole_cx": 0.0, "hole_cy": 0.0,
               "per_side": 16, "radial": 14, "element_type": "T6"}
}
```

The hole centre is specified by `hole_cx` and `hole_cy`; `hole_width` and `hole_height` define its size. Mesh resolution is controlled by `per_side` and `radial`, and `element_type` selects `"T3"` or `"T6"`. The opening must remain strictly inside the plate. These configuration changes require **no modification to the FEM kernel**.

Boundary identifiers are `left`, `right`, `top`, `bottom`, `hole`. Prescribed thermal values are given under `temperature_bc`, and mechanical displacement components under `displacement_bc` (`ux` and `uy`). Any unconstrained thermal boundary has zero natural flux; unconstrained mechanical boundaries are traction-free. The sample fixes horizontal displacements on the left edge and vertical displacements on the bottom edge to remove rigid-body modes. These prescribed conditions define the 2026 verification examples independently of the historical boundary-value problem.

**Units:** m, kg, s, K, Pa, W, J; temperatures are absolute Kelvin and thermal strains use `T - T_ref`. Plots display displacement in mm and stress in MPa for readability. The geometry and thermal loading define illustrative numerical examples; the material coefficients follow those documented in the 2016 study.

## Visualization and export

The T3 computed 6-panel overview above shows the **actual perforated geometry**. Individual figures are available under `results/figures/`, including `heat_flux.png` and `deformed_mesh.png`. Thermal flux is sampled at parent-element centroids as the vector `q = -k grad(T)` in W/m². The deformed-mesh diagram **magnifies** the displacement field; its amplification factor is shown in the plot title. Original and displaced meshes are overlaid. Raw element heat flux vectors and centroids are exported to `results/data/element_heat_flux.csv`. The CLI also exports zero-based element connectivity (`element_connectivity.csv`) and, for transient runs, nodal temperature histories (`temperature_history.csv`, time in seconds and temperature in kelvin). The tracked result files are retained from the published baseline pending review of the regenerated candidate outputs. Stress is evaluated at each **parent element centroid**, without nodal smoothing. T6 plots are subdivided into four visualization triangles so all midside temperatures/displacements contribute to the displayed field; replicated centroid stresses are not a higher-resolution stress evaluation.

### Coupled transient analysis (v0.3)

The two-way formulation is selected with `analysis.thermoelastic_mode="coupled_dynamic"` and `thermal_mode="transient"`, together with a positive `time_step`, integer `steps`, and `initial_temperature`. The initial temperature can be a constant in K, or an affine field `{"type":"affine", "base":310.0,"gx":6.0,"gy":-3.0}` with gradients in K/m. The full example is [`examples/coupled_plate_t6.json`](examples/coupled_plate_t6.json). The older solver remains available as `"one_way_quasistatic"`. Setting `thermoelastic_feedback` to `false` provides a dynamic **one-way** reference. Transient pure-Neumann thermal boundaries are permitted.

The coupled formulation assumes linear small-strain plane stress, constant coefficients, and time-invariant boundary data; initial displacement and velocity at free mechanical degrees of freedom are zero. Its reference-temperature linearization and the reduced plane-stress heat-capacity requirement are explained in [Coupled Dynamics](docs/COUPLED_DYNAMICS.md). The coupled model requires a positive absolute `T_ref` in kelvin. Version 0.4 adds a separate high-accuracy method-of-lines ODE reference and an insulated energy/dissipation audit, described in [Independent Verification](docs/INDEPENDENT_VERIFICATION.md). Both checks share the finite element spatial matrices and assess temporal and energy consistency; independent spatial and external engineering validation require separate benchmarks.

### Temporal and energy validation (v0.4)

The coupled solver has been compared against an independently implemented **SciPy DOP853 method-of-lines time integrator**, using the same finite-element matrices. Measured T3/T6 temperature and displacement differences decrease as `dt` is refined. An independent energy-budget calculation checks the expected dissipation identity for a source-free, insulated system; its discretization defect also decreases with refinement. These are **temporal and thermodynamic consistency checks**, not proof of continuum-level or independent spatial FEM validation. See [v0.4 verification and convergence results](docs/INDEPENDENT_VERIFICATION.md).

### Independent spatial Q4 cross-check (v0.5)

A separate, bilinear isoparametric Q4 reference uses an independently constructed quadrilateral mesh, 2×2 Gauss integration, consistent material matrices, coupled thermal–mechanical assembly and its own monolithic stepper. **Q4 is currently a verification tool, not a selectable element in the app.** Affine thermal and mechanical patch tests pass to numerical precision. T3–Q4 field differences decrease under the tested refinements; T6–Q4 displacement disagreement remains substantial even at the finest investigated resolution. See [Q4 formulation, independent results and limitations](docs/Q4_SPATIAL_REFERENCE.md), [temperature comparison](results/verification/q4_temperature_comparison.png), and [displacement comparison](results/verification/q4_displacement_comparison.png). These cross-discretization checks quantify differences between numerical approximations; they do not establish continuum convergence.

### T6 numerical checks

The T6 implementation uses affine triangular geometry, polynomial quadratic Lagrange interpolation, degree-four six-point quadrature for the thermal capacity matrix, and fully integrated thermal and mechanical matrices. In a manufactured steady heat problem with exact quadratic temperature and a constant source, T6 reproduces the nodal field to numerical tolerance while T3 retains a nonzero spatial-discretization error. See [T6 elements](docs/T6_ELEMENTS.md), [T6 computed visualization](results-t6/figures/overview.png), and [element comparison](results/verification/t3_t6_comparison.png).

### Continuum-manufactured transient verification (v0.6)

The [manufactured coupled benchmark](docs/MANUFACTURED_COUPLED.md) prescribes smooth quadratic exact displacement and temperature fields on a perforated geometry. Its **analytic continuum body force and heat-source terms** are derived independently of finite element matrices and include reciprocal thermal/strain-rate coupling. A second case adds **nonzero mechanical inertia**. T6 reproduces the chosen exactly representable fields to floating-point tolerance; T3/Q4 converge under refinement. Time-dependent displacement and temperature conditions are implemented in the dedicated verification harness; arbitrary time functions are outside the general application interface.

The earlier **63–67% abrupt-load T6–Q4 discrepancy** has been investigated in controlled v0.7 studies. It is strongly associated with a severely under-resolved thermal boundary layer; graded meshes reduce the cross-formulation difference to approximately 3.5–4.6% in tested cases. This is not a continuum error bound and does not establish mesh-independent coupled shock stresses or temperatures. See the [dynamic-wave analysis](docs/DYNAMIC_WAVE_VALIDATION.md) and [graded-mesh results](docs/THERMAL_SHOCK_BOUNDARY_LAYER.md).

## Verification status

The automated tests include:

- Mesh orientation, conforming inner boundary, displaced-hole geometry, rejection of invalid geometries.
- Symmetry and constant-field nullspace of heat conduction matrices.
- Isothermal problem: zero temperature gradients and numerically negligible thermal stress under compatible supports.
- Uniform temperature rise: exact free thermal expansion, with zero stress to numerical tolerance (plane-stress patch test).
- Thermal temperature bounds, free-DOF residuals, conservation of global conductive reactions.
- Transient backward Euler convergence to the steady solution and monotonic decay of the thermal energy norm under fixed-temperature homogeneous conditions.
- Exact affine-temperature field and constant-strain plane-stress patch test on a perforated mesh.
- Manufactured quadratic heat equation with explicitly prescribed boundary temperatures and constant volumetric source: **RMS free-node error decreases by 37.9×** across six mesh levels (`results/verification/`).
- Conflicting BC and invalid timestep errors; numerical postprocessing smoke tests.

**Not yet verified:** external established-FEM benchmarking for the abrupt dynamic wave problem; original 2016 numerical outputs/matrices; independent external-FEM benchmarking of static circular-hole stress factors and curved-hole coupled transient predictions (despite analytical static Kirsch and curved-field assembly checks); general time-varying boundary conditions; contact or nonlinear/temperature-dependent constitutive response. The two-way dynamics and structural inertia have internal tests and a continuum-manufactured exact-solution benchmark, but not independent engineering validation for arbitrary transient loads. Stress peaks near corners and constraints must be studied through mesh convergence; isolated element-centroid maxima are not certified as mesh-independent physical values. See [verification and limitations](docs/VERIFICATION.md).

## Repository layout

```text
src/thermofem2d/geometry.py   Parametric T3 mesh and conforming T6 conversion
src/thermofem2d/circular_geometry.py  Circular-hole T3/T6 geometric verification
src/thermofem2d/curved_field.py  Explicit geometry-to-field-assembly adapter
src/thermofem2d/kirsch.py        Exact circular-hole plane-stress benchmark and stress sampling
src/thermofem2d/element.py    Quadratic shape functions, Gauss quadrature, plotting subdivisions
src/thermofem2d/fem.py        Physical element matrices and boundary assembly
src/thermofem2d/solve.py      Sequential and coupled-mode dispatch
src/thermofem2d/q4_reference.py  Independently assembled Q4 spatial benchmark (not an app solver)
src/thermofem2d/manufactured.py  Continuum-forced dynamic exact-solution verification harness
src/thermofem2d/coupled.py    Consistent inertia, reciprocal coupling, monolithic transient solve
src/thermofem2d/plot.py       Scientific post-processing and six-panel dashboard
src/thermofem2d/cli.py        Reproducible command-line runner
app.py                        Optional Streamlit user interface
examples/                     Baseline and offset-hole models
results/                      Computed baseline CSV, plots, verification data
tests/                        Automated unit and physical-limit checks
docs/                         Original-source audit, derivations, verification
```

## Roadmap

- **0.2 (complete):** Verified T3/T6 elements, documentation and cross-element tests.
- **0.3 (complete):** New, plane-stress two-way coupled dynamic T3/T6 system and synthetic numerical tests; not historical MATLAB model replication.
- **0.4 (complete):** Independent temporal ODE reference, energy balance and exploratory mesh sensitivity.
- **0.5 (complete):** Independently assembled Q4 reference for a rectangular-hole plate and spatial cross-comparisons.
- **0.6 (complete):** Analytically forced coupled transient quadratic benchmark, including a nonzero-inertia variant and Q4/T6 diagnostic comparisons.
- **0.7 (complete):** Mechanical wave studies, graded thermal-shock verification, a separate monotone thermal reference, and a discrete coupled-energy audit; short-time coupled thermal-shock predictions retain documented limitations.
- **0.8 (complete):** Circular-hole geometry, curved T6 assembly, analytical-exterior Kirsch benchmarks, and finite-width sampled stress studies. Continuous stress-peak certification, independent cross-solver comparison, and application integration remain future work.
- **1.0:** Independently benchmarked dynamic coupling, richer initial/boundary conditions, numerical diagnostics, and reproducible technical reports.

Future releases are contingent on mathematical and numerical verification.

## Provenance, citation, and license

Original MATLAB study: 2016. Independent Python implementation and numerical verification: 2026. Cite *ThermoFEM-2D* with the exact release version, commit, model configuration and verification status. Version 0.8.0 was published on 19 November 2026. Circular-hole results are research verification examples, not validated design allowables. MIT License.
