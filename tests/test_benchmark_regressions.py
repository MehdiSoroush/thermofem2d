"""Regression tests for benchmark parameter consistency and scope restrictions."""
from dataclasses import replace
import numpy as np
import pytest

from thermofem2d.q4_reference import quad_mesh, assemble_quad, solve_q4_coupled
from thermofem2d.thermal_shock_reference import (
    solve_thermal_shock, shock_error, halfspace_surface_flux, halfspace_temperature,
    assemble_graded_wave_system,
)
from thermofem2d.circular_geometry import make_circular_mesh
from thermofem2d.curved_field import circular_field_mesh
from thermofem2d.monotone_thermal import (
    assemble_monotone_thermal, assemble_subtriangle_thermal_coupling,
)
from thermofem2d.dynamic_diagnostics import integrate_wave
from thermofem2d.coupled_energy_audit import audit_coupled_energy


@pytest.mark.parametrize("field", ["E", "conductivity", "density", "heat_capacity", "thickness", "alpha"])
@pytest.mark.parametrize("bad", [np.nan, np.inf])
def test_q4_rejects_nonfinite_material(base_config, field, bad):
    mesh = quad_mesh(base_config["geometry"])
    with pytest.raises(ValueError):
        assemble_quad(mesh, dict(base_config["material"], **{field: bad}))


@pytest.mark.parametrize("key,value", [
    ("volumetric_heat_source", np.nan),
    ("initial_temperature", np.inf),
    ("displacement_bc", {"ux": {"left": 0.}, "uz": {"top": 0.}}),
])
def test_q4_rejects_invalid_analysis(base_config, key, value):
    base_config["analysis"].update(thermoelastic_mode="coupled_dynamic",
                                   thermal_mode="transient", steps=2, time_step=1e-4)
    base_config["analysis"][key] = value
    with pytest.raises(ValueError):
        solve_q4_coupled(base_config)


def test_shock_error_uses_simulated_time_and_temperatures(base_config):
    base_config["geometry"].update(per_side=4, radial=4)
    result = solve_thermal_shock(base_config, "T3", steps=2,
                                final_time=4e-4, ambient=280., hot=320.)
    error = shock_error(result, base_config)
    expected = halfspace_surface_flux(4e-4, base_config["material"],
                                     ambient=280., hot=320.)
    assert error["surface_flux_exact_W_per_m2"] == pytest.approx(expected)
    assert error["undershoot_K"] == pytest.approx(max(0., 280.-result.min_temperature_K))
    assert error["overshoot_K"] == pytest.approx(max(0., result.max_temperature_K-320.))
    with pytest.raises(ValueError, match="reference time"):
        shock_error(result, base_config, final_time=1.6e-4)


@pytest.mark.parametrize("time", [0., -1., np.nan, np.inf])
def test_halfspace_rejects_invalid_time(base_config, time):
    mat = base_config["material"]
    with pytest.raises(ValueError):
        halfspace_temperature(0., time, mat)
    with pytest.raises(ValueError):
        halfspace_surface_flux(time, mat)


def test_affine_subtriangle_reference_rejects_curved_geometry(base_config):
    geo = make_circular_mesh(per_side=3, radial=3, element_type="T6")
    mesh = circular_field_mesh(geo)
    with pytest.raises(ValueError, match="affine"):
        assemble_monotone_thermal(mesh, base_config["material"], "T6")
    with pytest.raises(ValueError, match="affine"):
        assemble_subtriangle_thermal_coupling(mesh, base_config["material"])


def test_energy_audit_rejects_nonfinite_load_history(base_config):
    base_config["geometry"].update(per_side=3, radial=3)
    system = assemble_graded_wave_system(base_config, "T3", 1.)
    result = integrate_wave(system, steps=2, final_time=1e-4,
                            profile="step", feedback=True)
    loads = result.load_history.copy()
    loads[-1] = np.nan
    with pytest.raises(ValueError, match="nonfinite"):
        audit_coupled_energy(system, replace(result, load_history=loads))
