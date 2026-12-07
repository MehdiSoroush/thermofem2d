"""Regression tests for geometric scaling, source integration and input validation."""
import numpy as np
import pytest
from scipy.sparse import eye

from thermofem2d.circular_geometry import make_circular_mesh, integrated_geometry_area
from thermofem2d.curved_field import circular_field_mesh
from thermofem2d.element import shape_and_gradients, has_curved_elements
from thermofem2d.fem import assemble_elastic, solve_dirichlet, stresses
from thermofem2d.geometry import Mesh, make_mesh
from thermofem2d.solve import _heat_load, solve_model


@pytest.mark.parametrize("kind", ["T3", "T6"])
def test_jacobian_is_translation_and_scale_invariant(kind):
    nodes = np.array([[0., 0.], [2., 0.], [0., 3.]])
    if kind == "T6":
        nodes = np.vstack((nodes, [1., 0.], [1., 1.5], [0., 1.5]))
    N, g, area = shape_and_gradients(nodes, kind, .2, .3)
    for factor, shift in [(1., 1e8), (1e-8, 0.)]:
        N2, g2, area2 = shape_and_gradients(nodes*factor+shift, kind, .2, .3)
        np.testing.assert_allclose(N2, N, atol=1e-14)
        np.testing.assert_allclose(g2*factor, g, atol=1e-13)
        assert area2/factor**2 == pytest.approx(area)


def test_degenerate_jacobian_still_rejected():
    with pytest.raises(ValueError, match="Jacobian"):
        shape_and_gradients(np.array([[0., 0.], [1., 0.], [2., 0.]]), "T3", .2, .3)


def test_curvature_detection_uses_local_scale():
    nodes = 1e-12*np.array([[0., 0.], [2., 0.], [0., 2.],
                            [1., -.1], [1., 1.], [0., 1.]])
    mesh = Mesh(nodes, np.arange(6).reshape(1, 6), {}, {})
    assert has_curved_elements(mesh)


def test_curved_uniform_source_integrates_over_mapped_area(base_config):
    geom = make_circular_mesh(width=2., height=2., hole_radius=.35,
                              per_side=3, radial=3, element_type="T6")
    mesh = circular_field_mesh(geom)
    mat = base_config["material"]
    source = 127.
    load = _heat_load(mesh, mat, {"volumetric_heat_source": source})
    expected = source*mat["thickness"]*integrated_geometry_area(geom)
    assert load.sum() == pytest.approx(expected, rel=1e-11)


@pytest.mark.parametrize("steps", [True, 2.0, 0, -1, 10001])
def test_sequential_solver_requires_integer_steps(base_config, steps):
    base_config["analysis"].update(thermal_mode="transient", time_step=1., steps=steps)
    with pytest.raises(ValueError, match="step count"):
        solve_model(base_config)


def test_fully_constrained_nonfinite_prescription_rejected():
    with pytest.raises(ValueError, match="finite"):
        solve_dirichlet(eye(1, format="csr"), np.zeros(1), {0: np.nan})


def test_nonfinite_temperature_and_displacement_rejected(base_config):
    mesh = make_mesh(per_side=2, radial=2)
    mat = base_config["material"]
    temp = np.full(len(mesh.nodes), mat["T_ref"])
    u = np.zeros(2*len(mesh.nodes))
    bad_temp = temp.copy()
    bad_temp[0] = np.nan
    with pytest.raises(ValueError, match="finite temperature"):
        assemble_elastic(mesh, mat, bad_temp)
    with pytest.raises(ValueError, match="finite temperature"):
        stresses(mesh, mat, bad_temp, u)
    u[0] = np.inf
    with pytest.raises(ValueError, match="finite displacement"):
        stresses(mesh, mat, temp, u)
