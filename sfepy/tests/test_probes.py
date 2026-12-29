import numpy as nm
import pytest

import sfepy.base.testing as tst

def _eval_linear(coors):
    return coors @ nm.array([1.0, -2.0, 3.0])

@pytest.fixture(scope='module')
def variable():
    from sfepy.discrete import FieldVariable
    from sfepy.discrete.fem import FEDomain, Field
    from sfepy.mesh.mesh_generators import gen_block_mesh

    mesh = gen_block_mesh([2, 2, 2], [5, 5, 5], [0, 0, 0], name='block',
                          verbose=False)
    domain = FEDomain('domain', mesh)
    omega = domain.create_region('Omega', 'all')
    field = Field.from_args('linear', nm.float64, 'scalar', omega,
                            approx_order=1)
    u = FieldVariable('u', 'parameter', field,
                      primary_var_name='(set-to-None)')
    u.set_data(_eval_linear(field.get_coor()))

    return u

@pytest.mark.parametrize('tilt', [0, 1e-6, 0.1, 2, 5.7, 5.8, 45, 90,
                                  174.2, 174.3, 178, 180])
def test_circle_probe_normal(variable, tilt):
    """
    The probe points have to lie on the circle given by the normal, for any
    angle between the normal and the z axis.
    """
    from sfepy.discrete.probes import CircleProbe

    centre = nm.array([0.1, -0.05, 0.02])
    radius = 0.8

    theta, phi = nm.deg2rad([tilt, 30])
    normal = nm.array([nm.sin(theta) * nm.cos(phi),
                       nm.sin(theta) * nm.sin(phi),
                       nm.cos(theta)])

    probe = CircleProbe(centre, normal, radius, 50)
    pars, points, vals = probe.probe(variable, ret_points=True)

    vecs = points - centre
    offsets = vecs @ normal
    tst.report('max. distance from the circle plane:', abs(offsets).max())

    assert nm.allclose(offsets, 0.0, rtol=0.0, atol=1e-12)
    assert nm.allclose(nm.linalg.norm(vecs, axis=1), radius,
                       rtol=0.0, atol=1e-12)
    assert nm.allclose(vals.ravel(), _eval_linear(points),
                       rtol=0.0, atol=1e-10)
