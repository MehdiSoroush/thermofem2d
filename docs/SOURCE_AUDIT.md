# Research provenance and historical formulation

## Original research documentation

The 2016 finite element study, *Thermoelasticity of a Square Plate with a Square Opening*, is documented in a 39-page report with a partial MATLAB appendix.

## Documented formulation and numerical parameters

- The title and figure identify a square plate with a square/rectangular central opening, a thermal boundary-value problem and mechanical surface tractions.
- The mathematical exposition proposes a **classical coupled thermoelastic** formulation. Its governing equations include dynamic momentum balance and thermal strain-rate feedback into the heat equation.
- The original element is a **quadratic triangle with six nodes and three nodal fields**: two mechanical displacements and temperature.
- The MATLAB appendix identifies illustrative steel properties: `E = 200e9 Pa`, `nu = 0.3`, `alpha = 11.7e-6 K^-1`, `rho = 7830 kg/m^3`, `k = 54 W/(m K)`, `cv = 452 J/(kg K)`, `T0 = 298 K`.
- The appendix shows an initial geometry of square outer bounds x,y∈[-1,1] and half-hole dimensions `a = 0.12`, `b = 0.10`, and a code fragment assembling thermal/mechanical matrices.
- The surviving code ends during boundary-condition specification, before final load assembly, initial conditions, time marching, numerical results and complete post-processing are shown.

## Limitations of historical numerical reproduction

1. Historical interpolation, node ordering, Jacobians and quadrature remain subject to independent derivation and matrix-level verification.
2. The historical three-dimensional Lamé representation does not uniquely establish the two-dimensional constitutive reduction.
3. The dimensional interpretation of thickness and coordinates requires verification before historical numerical results can be reproduced.
4. Historical tractions and thermal boundary conditions are not sufficiently specified by the surviving final script fragment for an exact run.
5. Sequential thermal and mechanical solution does not reproduce reciprocal strain-rate feedback in the heat equation.

## Explicit scope of v0.2.0

Version 0.2.0 introduced conforming T3 and affine T6 elements, Fourier conductivity and capacity matrices, steady and transient conduction, and sequential quasi-static plane-stress thermoelasticity. Its independently derived T6 formulation differs from the historical coupled element with 18 degrees of freedom. The prescribed boundary conditions and thermal histories define independent verification cases. Experimental and Abaqus comparisons were not completed for this baseline.

## Version 0.3 constitutive and numerical formulation

The archival manuscript's printed equations (21) and (22) are the classical
momentum and heat equations, including inertia and thermoelastic strain-rate
feedback, using the three-dimensional coefficient
`beta=alpha*(3*lambda+2*mu)`. Version 0.3 assembles a reduced plane-stress system using the corresponding reduced constitutive
operator, a consistent mass matrix, and a monolithic Newmark/BE algorithm.
The surviving source does not establish this numerical implementation,
its timestep method, or its material heat-capacity reduction. Full historical
T6 matrix and MATLAB numerical comparisons remain outstanding.
