import os.path as op

import numpy as nm

import sfepy
from sfepy.discrete.common import Field
import sfepy.discrete.common.global_interp as gi
import sfepy.base.testing as tst

def test_ref_coors_fem():
    from sfepy.discrete.fem import Mesh, FEDomain

    mesh = Mesh.from_file('meshes/3d/special/cross3d.mesh',
                          prefix_dir=sfepy.data_dir)
    domain = FEDomain('domain', mesh)

    omega = domain.create_region('Omega', 'all')

    field = Field.from_args('linear', nm.float64, 'scalar', omega,
                            approx_order=1)


    mcoors = field.domain.get_mesh_coors()
    conn = field.domain.get_conn()

    bbox = field.domain.get_mesh_bounding_box()
    ray = nm.linspace(bbox[0, 0], bbox[1, 0], 7)
    coors = nm.zeros((ray.shape[0], 3), dtype=nm.float64)

    def gen_rays():
        coors[:, 0] = ray
        yield coors

        coors.fill(0.0)
        coors[:, 1] = ray
        yield coors

        coors.fill(0.0)
        coors[:, 2] = ray
        yield coors

    ok = True

    ctx = field.create_basis_context()._geo_ctx

    for ir, coors in enumerate(gen_rays()):
        tst.report('ray %d' % ir)
        ref_coors, cells, status = gi.get_ref_coors(field, coors,
                                                    strategy='general',
                                                    close_limit=0.0,
                                                    verbose=False)
        tst.report(ref_coors)
        tst.report(cells)
        tst.report(status)

        # In the distorted cell 2, the Newton method finds a solution
        # outside of the cell. This will be fixed when box constraints
        # are applied.
        _ok = nm.all((status == 0) | ((cells == 2) & (status == 3)))
        if not _ok:
            tst.report('wrong status %s for ray %d!' % (status, ir))

        ok = ok and _ok

        for ic, cell in enumerate(cells):
            ctx.iel = cell
            bf = ctx.evaluate(ref_coors[ic:ic+1], check_errors=False)

            cell_coors = mcoors[conn[cell]]
            coor = nm.dot(bf, cell_coors).ravel()

            _ok = nm.allclose(coor, coors[ic], atol=1e-14, rtol=0.0)
            if not _ok:
                tst.report('ray %d point %d:' % (ir, ic))
                tst.report(' - wrong reference coordinates %s!'
                           % ref_coors[ic])
                tst.report(' - given point: %s' % coors[ic])
                tst.report(' - found point: %s' % coor)
            ok = ok and _ok

    assert ok

def test_ref_coors_extrapolate():
    """
    The reference coordinates of points outside of the mesh have to be those in
    the returned cell.
    """
    from sfepy.discrete import FieldVariable
    from sfepy.discrete.fem import Mesh, FEDomain

    ok = True
    for name in ['meshes/2d/square_unit_tri.mesh',
                 'meshes/2d/square_quad.mesh',
                 'meshes/3d/cube_medium_tetra.mesh',
                 'meshes/3d/block.mesh']:
        mesh = Mesh.from_file(name, prefix_dir=sfepy.data_dir)
        domain = FEDomain('domain', mesh)
        omega = domain.create_region('Omega', 'all')
        field = Field.from_args('linear', nm.float64, 'scalar', omega,
                                approx_order=1)

        # A linear function is extrapolated exactly.
        coefs = nm.arange(1, mesh.dim + 1)
        u = FieldVariable('u', 'parameter', field,
                          primary_var_name='(set-to-None)')
        u.set_data(nm.dot(field.get_coor(), coefs))

        # Points on a line slightly above the maximum x side.
        bbox = mesh.get_bounding_box()
        coors = nm.linspace(bbox[0], bbox[1], 23)
        coors[:, 0] = bbox[1, 0] + 1e-3 * (bbox[1, 0] - bbox[0, 0])
        expected = nm.dot(coors, coefs)

        for strategy in ['general', 'convex']:
            vals, cells, status = u.evaluate_at(coors, strategy=strategy,
                                                ret_status=True)
            error = nm.abs(vals.ravel() - expected).max()
            tst.report('%s, %s: max. error: %.2e' % (name, strategy, error))

            _ok = nm.all(status == 1) and (error < 1e-12)
            if not _ok:
                tst.report(' - wrong values or status %s!' % status)
            ok = ok and _ok

    assert ok

def test_ref_coors_candidates_order():
    """
    The results must not depend on the order of the candidate cells, even if
    the Newton iteration does not converge in some of them.
    """
    from sfepy.discrete.fem import Mesh, FEDomain

    mcoors = nm.array([[-0.1, 0.0], [0.9, 0.1], [0.6, 1.2], [0.0, 0.6],
                       [1.2, 2.3], [-0.1, 1.9]])
    conn = nm.array([[0, 1, 2, 3], [3, 2, 4, 5]], dtype=nm.int32)
    mesh = Mesh.from_data('quads', mcoors, None, [conn],
                          [nm.zeros(2, dtype=nm.int32)], ['2_4'])
    domain = FEDomain('domain', mesh)
    omega = domain.create_region('Omega', 'all')
    field = Field.from_args('linear', nm.float64, 'scalar', omega,
                            approx_order=1)
    ctx = field.create_basis_context()._geo_ctx

    # The point is close to cell 0. It is not in the range of the reference
    # mapping of cell 1, so the Newton iteration has to fail there.
    coors = nm.array([[0.78, 0.61]])

    ok = True
    for candidates, ecell, estatus in [([1], 1, 4),
                                       ([1, 0], 0, 1),
                                       ([0, 1], 0, 1)]:
        def get_cells(coors, cmesh, **kwargs):
            return (nm.array(candidates, dtype=nm.int32),
                    nm.array([0, len(candidates)], dtype=nm.int32))

        ref_coors, cells, status = gi.get_ref_coors(field, coors,
                                                    get_cells_fun=get_cells)
        tst.report('candidates: %s, cell: %d, status: %d, ref. coors: %s'
                   % (candidates, cells[0], status[0], ref_coors[0]))

        _ok = (cells[0] == ecell) and (status[0] == estatus)
        if estatus == 1:
            ctx.iel = cells[0]
            bf = ctx.evaluate(ref_coors, check_errors=False)
            coor = nm.dot(bf, mcoors[conn[cells[0]]])
            _ok = _ok and nm.allclose(coor, coors, atol=1e-8, rtol=0.0)

        if not _ok:
            tst.report(' - expected cell %d, status %d!' % (ecell, estatus))
        ok = ok and _ok

    assert ok

def test_ref_coors_length_unit():
    """
    The accuracy must not depend on the length unit or position of the mesh.
    """
    from sfepy.discrete import FieldVariable
    from sfepy.discrete.fem import Mesh, FEDomain
    from sfepy.discrete.iga.domain import IGDomain
    from sfepy.discrete.iga.io import read_iga_data
    from sfepy.mesh.mesh_generators import gen_block_mesh

    def create_fe_field(dim, scale, shift):
        mesh = gen_block_mesh([1.0] * dim, [4] * dim, [0.5] * dim,
                              verbose=False)
        coors = mesh.coors.copy()
        coors[:, 0] += 0.3 * coors[:, 0] * coors[:, 1]  # Non-affine cells.
        mesh = Mesh.from_data('block', scale * coors + shift, None,
                              [mesh.get_conn(mesh.descs[0])],
                              [mesh.cmesh.cell_groups], mesh.descs)
        domain = FEDomain('domain', mesh)
        omega = domain.create_region('Omega', 'all')
        field = Field.from_args('linear', nm.float64, 'scalar', omega,
                                approx_order=1)
        return field, field.get_coor()

    def create_iga_field(dim, scale, shift):
        filename = op.join(sfepy.data_dir, 'meshes/iga/block%dd.iga' % dim)
        data = list(read_iga_data(filename))
        # Control points of the NURBS patch and of the Bezier mesh.
        for ii in (2, 6):
            data[ii] = scale * data[ii] + shift
        domain = IGDomain.from_data(*data)
        omega = domain.create_region('Omega', 'all')
        field = Field.from_args('iga', nm.float64, 'scalar', omega,
                                approx_order='iga', poly_space_basis='iga')
        return field, field.nurbs.cps

    ok = True
    for create_field in [create_fe_field, create_iga_field]:
        for dim in [2, 3]:
            for scale, shift in [(1e10, 0.0), (1.0, 0.0), (1e-7, 0.0),
                                 (1e-7, 10.0)]:
                field, fcoors = create_field(dim, scale, shift)

                # A linear function is interpolated exactly.
                cmin, cmax = fcoors.min(axis=0), fcoors.max(axis=0)

                def fun(coors):
                    return ((coors - cmin) / scale).sum(axis=1)

                u = FieldVariable('u', 'parameter', field,
                                  primary_var_name='(set-to-None)')
                u.set_data(fun(fcoors))

                rng = nm.random.default_rng(0)
                # Points inside and, for extrapolation, outside of the mesh.
                for lims, max_status, eps in [((0.01, 0.75), 0, 1e-6),
                                              ((1.0, 2.0), 1, 1e-4)]:
                    coors = (cmin + (cmax - cmin)
                             * rng.uniform(*lims, size=(50, dim)))
                    vals, cells, status = u.evaluate_at(coors, close_limit=100,
                                                        ret_status=True)
                    error = nm.abs(vals.ravel() - fun(coors)).max()
                    failed = (status > max_status).sum()
                    tst.report('%s, dim: %d, scale: %.0e, shift: %.0f,'
                               ' points: %s, max. error: %.2e, failed: %d'
                               % (field.family_name, dim, scale, shift, lims,
                                  error, failed))

                    ok = ok and (failed == 0) and (error < eps)

    assert ok

def test_ref_coors_iga():
    from sfepy.discrete.iga.domain import IGDomain

    domain = IGDomain.from_file(op.join(sfepy.data_dir,
                                        'meshes/iga/block2d.iga'))

    omega = domain.create_region('Omega', 'all')

    field = Field.from_args('iga', nm.float64, 'scalar', omega,
                            approx_order='iga', poly_space_basis='iga')

    mcoors = field.nurbs.cps
    conn = field.get_econn('cell', field.region)

    bbox = domain.eval_mesh.get_bounding_box()
    ray = nm.linspace(bbox[0, 0], bbox[1, 0], 11)
    coors = nm.c_[ray, ray]

    ref_coors, cells, status = gi.get_ref_coors(field, coors,
                                                strategy='general',
                                                close_limit=0.0,
                                                verbose=False)
    tst.report(ref_coors)
    tst.report(cells)
    tst.report(status)

    ok = nm.all(status == 0)

    ctx = field.create_basis_context()

    for ic, cell in enumerate(cells):
        ctx.iel = cell
        bf = ctx.evaluate(ref_coors[ic:ic+1])

        cell_coors = mcoors[conn[cell]]
        coor = nm.dot(bf, cell_coors).ravel()

        _ok = nm.allclose(coor, coors[ic], atol=1e-14, rtol=0.0)
        if not _ok:
            tst.report('point %d:' % ic)
            tst.report(' - wrong reference coordinates %s!'
                       % ref_coors[ic])
            tst.report(' - given point: %s' % coors[ic])
            tst.report(' - found point: %s' % coor)
        ok = ok and _ok

    assert ok
