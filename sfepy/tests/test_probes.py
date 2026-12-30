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

    # Do not use the geometry cached by the probes of other meshes.
    probe = CircleProbe(centre, normal, radius, 50, share_geometry=False)
    pars, points, vals = probe.probe(variable, ret_points=True)

    vecs = points - centre
    offsets = vecs @ normal
    tst.report('max. distance from the circle plane:', abs(offsets).max())

    assert nm.allclose(offsets, 0.0, rtol=0.0, atol=1e-12)
    assert nm.allclose(nm.linalg.norm(vecs, axis=1), radius,
                       rtol=0.0, atol=1e-12)
    assert nm.allclose(vals.ravel(), _eval_linear(points),
                       rtol=0.0, atol=1e-10)

@pytest.mark.parametrize('noise', [[1e-9, 0], [0, 1e-9], [-1e-9, 1e-9]])
@pytest.mark.parametrize('nz', [-1, 1])
def test_circle_probe_normal_noise(noise, nz):
    """
    Rounding errors in a normal parallel to the z axis must not change the
    starting point and direction of the circle.
    """
    from sfepy.discrete.probes import CircleProbe

    points0 = CircleProbe([0, 0, 0], [0, 0, nz], 0.8, 8).get_points()[1]
    points = CircleProbe([0, 0, 0], noise + [nz], 0.8, 8).get_points()[1]

    assert nm.allclose(points, points0, rtol=0.0, atol=1e-8)

@pytest.mark.parametrize('normal', [[0, 0, 1], [0.05, 0, 1], [1, 0, 1],
                                    [0, 1, 2]])
def test_vtk_circle_probe_normal(normal):
    """
    The same as above for the VTK probe. The normals need not be normalized.
    """
    pytest.importorskip('vtk')
    from sfepy.base.base import Struct
    from sfepy.mesh.mesh_generators import gen_block_mesh
    from sfepy.postprocess.probes_vtk import Probe

    mesh = gen_block_mesh([2, 2, 2], [5, 5, 5], [0, 0, 0], name='block',
                          verbose=False)
    out = {'u' : Struct(name='output_data', mode='vertex',
                        data=_eval_linear(mesh.coors)[:, None], dofs=None)}

    centre = nm.array([0.1, -0.05, 0.02])

    probe = Probe(out, mesh)
    probe.add_circle_probe('circle', centre, normal, 0.8, 50)
    pars, points, vals = probe('circle', 'u', ret_points=True)

    # VTK stores the points in single precision.
    vecs = points - centre
    assert nm.allclose(vecs @ normal, 0.0, rtol=0.0, atol=1e-6)
    assert nm.allclose(nm.linalg.norm(vecs, axis=1), 0.8, rtol=0.0, atol=1e-6)
    assert nm.allclose(vals.ravel(), _eval_linear(points),
                       rtol=0.0, atol=1e-6)

def test_vtk_circle_probe_zero_normal():
    pytest.importorskip('vtk')
    from sfepy.mesh.mesh_generators import gen_block_mesh
    from sfepy.postprocess.probes_vtk import Probe

    mesh = gen_block_mesh([2, 2, 2], [3, 3, 3], [0, 0, 0], name='block',
                          verbose=False)
    probe = Probe({}, mesh)
    with nm.errstate(invalid='ignore'), pytest.raises(ValueError):
        probe.add_circle_probe('circle', [0, 0, 0], [0, 0, 0], 0.8, 50)

@pytest.mark.parametrize('kind', ['line', 'circle'])
def test_probe_size_hint(variable, kind):
    """
    With `size_hint`, adaptive probes are refined until the distances of the
    neighboring points are not greater than the hint.
    """
    from sfepy.discrete.probes import CircleProbe, LineProbe

    size_hint = 0.1
    if kind == 'line':
        probe = LineProbe([-0.8, 0, 0], [0.8, 0, 0], -5, share_geometry=False)

    else:
        probe = CircleProbe([0, 0, 0], [0, 1, 0], 0.8, -5,
                            share_geometry=False)

    probe.set_options(size_hint=size_hint)
    pars, points, vals = probe.probe(variable, ret_points=True)

    if kind == 'circle':
        points = nm.r_[points, points[:1]]

    dist = nm.linalg.norm(points[1:] - points[:-1], axis=1)
    tst.report('number of points: %d, max. distance: %f'
               % (len(pars), dist.max()))

    assert (nm.diff(pars) > 0.0).all()
    assert (dist <= size_hint).all()
