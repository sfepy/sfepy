# coding=utf8
import os
import os.path as op

from sfepy import data_dir
from sfepy.base.base import assert_
import sfepy.base.testing as tst

filename_meshes = ['/meshes/3d/cylinder.mesh',
                   '/meshes/3d/cylinder.vtk',
                   '/meshes/various_formats/small2d.mesh',
                   '/meshes/various_formats/small2d.vtk',
                   '/meshes/various_formats/octahedron.node',
                   '/meshes/various_formats/comsol_tri.txt',
                   '/meshes/various_formats/abaqus_hex.inp',
                   '/meshes/various_formats/abaqus_tet.inp',
                   '/meshes/various_formats/abaqus_quad.inp',
                   '/meshes/various_formats/abaqus_tri.inp',
                   '/meshes/various_formats/abaqus_quad_tri.inp',
                   '/meshes/various_formats/hex4.mesh3d',
                   '/meshes/various_formats/tetra8.mesh3d',
                   '/meshes/various_formats/cube.bdf',
                   '/meshes/various_formats/msh_tri.msh',
                   '/meshes/various_formats/msh_tetra.msh',
                   '/meshes/various_formats/xyz_quad.xyz',
                   '/meshes/various_formats/xyz_tet.xyz']
filename_meshes = [data_dir + name for name in filename_meshes]

def mesh_hook(mesh, mode):
    """
    Define a mesh programmatically.
    """
    if mode == 'read':
        nodes = [[0, 0], [1, 0], [1, 1], [0, 1]]
        nod_ids = [0, 0, 1, 1]
        conns = [[[0, 1, 2], [0, 2, 3]]]
        mat_ids = [[0, 1]]
        descs = ['2_3']

        mesh._set_io_data(nodes, nod_ids, conns, mat_ids, descs)

    elif mode == 'write':
        pass

from sfepy.discrete.fem.meshio import UserMeshIO

filename_meshes.extend([mesh_hook, UserMeshIO(mesh_hook)])

same = [(0, 1), (2, 3)]

def _compare_meshes(mesh0, mesh1, flag='cv'):
    import numpy as nm

    oks = []

    ok0 = (mesh0.dim == mesh1.dim)
    if not ok0:
        tst.report('dimension failed!')
    oks.append(ok0)

    ok0 = mesh0.n_nod == mesh1.n_nod
    if not ok0:
        tst.report('number of nodes failed!')
    oks.append(ok0)

    ok0 = mesh0.n_el == mesh1.n_el
    if not ok0:
        tst.report('number of elements failed!')
    oks.append(ok0)

    ok0 = mesh0.descs == mesh1.descs
    if not ok0:
        tst.report('element types failed!')
    oks.append(ok0)

    ok0 = nm.allclose(mesh0.coors, mesh1.coors)
    if not ok0:
        tst.report('nodes failed!')
    oks.append(ok0)

    if 'v' in flag:
        ok0 = nm.all(mesh0.cmesh.vertex_groups == mesh1.cmesh.vertex_groups)
        if not ok0:
            tst.report('node groups failed!')
        oks.append(ok0)

    if 'c' in flag:
        ok0 = nm.all(mesh0.cmesh.cell_groups == mesh1.cmesh.cell_groups)
        if not ok0:
            tst.report('material ids failed!')
        oks.append(ok0)

    ok0 = (nm.all(mesh0.cmesh.get_cell_conn().indices ==
                  mesh1.cmesh.get_cell_conn().indices) and
           nm.all(mesh0.cmesh.get_cell_conn().offsets ==
                  mesh1.cmesh.get_cell_conn().offsets))
    if not ok0:
        tst.report('connectivities failed!')
    oks.append(ok0)

    return oks

def test_read_meshes():
    """Try to read all listed meshes."""
    from sfepy.discrete.fem import Mesh

    conf_dir = op.dirname(__file__)
    oks = []
    for ii, filename in enumerate(filename_meshes):
        tst.report('%d. mesh: %s' % (ii + 1, filename))
        try:
            mesh = Mesh.from_file(filename, prefix_dir=conf_dir)

        except Exception as exc:
            tst.report(exc)
            tst.report('read failed!')
            oks.append(False)
            continue

        try:
            assert_(mesh.dim == (mesh.coors.shape[1]))
            assert_(mesh.n_nod == (mesh.coors.shape[0]))
            assert_(mesh.n_nod == (mesh.cmesh.vertex_groups.shape[0]))
            assert_(mesh.n_el == mesh.cmesh.num[mesh.cmesh.tdim])

        except ValueError as exc:
            tst.report(exc)
            tst.report('read assertion failed!')
            oks.append(False)
            continue

        oks.append(True)
        tst.report('read ok')

    assert_(all(oks))

def test_compare_same_meshes():
    """
    Compare same meshes in various formats.
    """
    from sfepy.discrete.fem import Mesh

    conf_dir = op.dirname(__file__)
    oks = []
    for i0, i1 in same:
        name0 = filename_meshes[i0]
        name1 = filename_meshes[i1]
        tst.report('comparing meshes from "%s" and "%s"' % (name0, name1))

        mesh0 = Mesh.from_file(name0, prefix_dir=conf_dir)
        mesh1 = Mesh.from_file(name1, prefix_dir=conf_dir)
        ok = _compare_meshes(mesh0, mesh1)
        tst.report('->', ok)
        oks.extend(ok)

    assert_(all(oks))

def test_read_dimension():
    from sfepy.discrete.fem import MeshIO

    meshes = {data_dir + '/meshes/various_formats/small2d.mesh' : 2,
              data_dir + '/meshes/various_formats/small2d.vtk' : 2,
              data_dir + '/meshes/various_formats/small3d.mesh' : 3}

    ok = True
    conf_dir = op.dirname(__file__)
    for filename, adim in meshes.items():
        tst.report('mesh: %s, dimension %d' % (filename, adim))
        io = MeshIO.any_from_filename(filename, prefix_dir=conf_dir)
        dim = io.read_dimension()
        if dim != adim:
            tst.report('read dimension %d -> failed' % dim)
            ok = False
        else:
            tst.report('read dimension %d -> ok' % dim)

    assert_(ok)

def test_write_read_meshes(output_dir):
    """
    Try to write and then read all supported formats.
    """
    import numpy as nm
    from sfepy.discrete.fem import Mesh
    from sfepy.discrete.fem.meshio import supported_formats

    conf_dir = op.dirname(__file__)
    mesh0 = Mesh.from_file(data_dir
                           + '/meshes/various_formats/small3d.mesh',
                           prefix_dir=conf_dir)

    mesh0.cmesh.vertex_groups[:] =\
        nm.random.randint(1, 10, size=mesh0.cmesh.n_coor)

    mesh0.cmesh.cell_groups[:] =\
        nm.random.randint(1, 10, size=mesh0.cmesh.n_el)

    oks = []
    for name, (cls, suffix, flag) in supported_formats.items():
        if 'w' not in flag: continue

        suffix = suffix[0]  # only the first of possible suffixes
        filename = op.join(output_dir, 'test_mesh_wr' + suffix)
        tst.report('%s format: %s' % (suffix, filename))

        try:
            mesh0.write(filename, io='auto')

        except:
            if cls == 'meshio':
                import traceback
                tst.report('-> cannot write "%s" format into "%s",'
                           ' skipping' % (name, filename))
                tb = traceback.format_exc()
                tst.report('reason:\n', tb)
                continue

            else:
                raise

        else:
            try:
                mesh1 = Mesh.from_file(filename)

            except:
                if cls == 'meshio':
                    import traceback
                    tst.report('-> cannot read "%s" format from "%s",'
                               ' skipping' % (name, filename))
                    tb = traceback.format_exc()
                    tst.report('reason:\n', tb)
                    continue

                else:
                    raise

        ok = _compare_meshes(mesh0, mesh1, flag)
        tst.report('->', ok)
        oks.extend(ok)

    assert_(all(oks))

def test_xyz_write_other_filename(output_dir):
    """
    The .ien file has to follow the filename passed to XYZMeshIO.write().
    """
    from sfepy.discrete.fem import Mesh
    from sfepy.discrete.fem.meshio import MeshIO

    mesh0 = Mesh.from_file(data_dir + '/meshes/various_formats/xyz_quad.xyz')
    mesh1 = Mesh.from_file(data_dir + '/meshes/various_formats/xyz_tet.xyz')

    filename0 = op.join(output_dir, 'test_xyz_wr0.xyz')
    filename1 = op.join(output_dir, 'test_xyz_wr1.XYZ')
    mesh0.write(filename0, io='auto')

    io = MeshIO.any_from_filename(filename0)
    io.write(filename1, mesh1)

    assert_(all(_compare_meshes(mesh0, Mesh.from_file(filename0))))
    assert_(all(_compare_meshes(mesh1, Mesh.from_file(filename1))))

def test_gmsh_dg_read_steps_in_order(output_dir, monkeypatch):
    """
    GmshIO.read_data() with step 'first', 'last' or 'all' has to follow the
    step numbers, whatever order the file system lists the files in.
    """
    import glob
    import numpy as nm
    from sfepy.base.base import Struct
    from sfepy.discrete.fem.meshio import GmshIO
    from sfepy.mesh.mesh_generators import gen_block_mesh

    mesh = gen_block_mesh([1, 1], [3, 3], [0, 0], name='m', verbose=False)
    scheme = Struct(name='s', desc='2_4', F=nm.eye(4), P=nm.zeros((4, 2)))
    for step in range(3):
        filename = op.join(output_dir, 'test_gmsh_dg.%02d.msh' % step)
        out = {'u' : Struct(mode='cell_nodes', scheme=scheme,
                            data=nm.full((mesh.n_el, 4), float(step)))}
        GmshIO(filename).write(filename, mesh, out=out,
                               ts=Struct(step=step, time=0.5 * step))

    _glob = glob.glob
    monkeypatch.setattr(glob, 'glob',
                        lambda pattern: sorted(_glob(pattern), reverse=True))

    io = GmshIO(op.join(output_dir, 'test_gmsh_dg.00.msh'))
    assert io.read_data(step='first')['u'].time_n == [0]
    assert io.read_data(step='last')['u'].time_n == [2]
    u = io.read_data(step='all')['u']
    assert u.time_n == [0, 1, 2]
    assert u.time == [0.0, 0.5, 1.0]
    assert [val[0, 0] for val in u.data] == [0.0, 1.0, 2.0]

def test_write_cell_sets_mixed_mesh(output_dir):
    """
    meshio cell sets index each cell block from zero, so the element sets
    written for a mesh with several cell types name existing elements.
    """
    import numpy as nm
    from sfepy.discrete.fem import Mesh

    mesh0 = Mesh.from_file(data_dir
                           + '/meshes/various_formats/abaqus_quad_tri.inp')
    assert_(mesh0.descs == ['2_4', '2_3'])
    mesh0.cmesh.cell_groups[:] = nm.arange(mesh0.n_el) % 2 + 1

    filename = op.join(output_dir, 'test_mixed_wr.inp')
    mesh0.write(filename, io='auto')

    elsets = {}
    with open(filename) as fd:
        name = None
        for line in fd:
            if line.startswith('*'):
                name = None
                if line.upper().startswith('*ELSET'):
                    name = line.split('=')[1].strip()
            elif name is not None:
                ids = [int(ii) for ii in line.split(',') if ii.strip()]
                elsets.setdefault(name, []).extend(ids)

    for grp in (1, 2):
        ids = nm.sort(elsets[str(grp)]) - 1
        assert_(nm.all(ids == nm.where(mesh0.cmesh.cell_groups == grp)[0]))

def test_read_cell_groups_omit_facets(output_dir):
    """
    Cell groups stay with their cells when the facet blocks are not read,
    wherever those blocks are in the file.
    """
    import meshio
    import numpy as nm
    from sfepy.discrete.fem import Mesh

    # A square of 3 x 3 points: two triangles and three quadrangles.
    points = nm.array([[x, y, 0.0] for y in range(3) for x in range(3)])
    blocks = {
        'line' : ('1_2', [[0, 1], [1, 2], [2, 5], [5, 8]], [5, 6, 7, 8]),
        'triangle' : ('2_3', [[0, 1, 4], [0, 4, 3]], [1, 2]),
        'quad' : ('2_4', [[1, 2, 5, 4], [3, 4, 7, 6], [4, 5, 8, 7]],
                  [3, 4, 9]),
    }
    vertex_groups = nm.arange(9) % 3

    layouts = [
        ('line', 'triangle', 'quad'),  # Facets before cells.
        ('triangle', 'quad', 'line'),  # Cells before facets.
        ('triangle', 'line', 'quad'),  # Facets between cells.
    ]
    for il, layout in enumerate(layouts):
        for with_groups in (True, False):
            data = {}
            if with_groups:
                data = {
                    'point_data' : {'node_groups' : vertex_groups},
                    'cell_data' : {'mat_id' : [nm.array(blocks[key][2])
                                               for key in layout]},
                }
            filename = op.join(output_dir, 'facets_%d_%d.vtk'
                               % (il, with_groups))
            meshio.write(filename, meshio.Mesh(
                points, [(key, nm.array(blocks[key][1])) for key in layout],
                **data))

            for omit_facets in (False, True):
                mesh = Mesh.from_file(filename, omit_facets=omit_facets)

                kept = ['triangle', 'quad']
                if not omit_facets:
                    kept.append('line')

                for key in kept:
                    desc, conn, groups = blocks[key]
                    tdim = int(desc[0])
                    cmesh = mesh.cmesh_tdim[tdim]
                    _conn, cells = mesh.get_conn(desc, ret_cells=True,
                                                 tdim=tdim)
                    if not with_groups:
                        groups = [1] * len(conn)

                    nm.testing.assert_array_equal(_conn, conn)
                    nm.testing.assert_array_equal(cmesh.cell_groups[cells],
                                                  groups)

                # One group per cell, none missing and none left over.
                assert_(len(mesh.cmesh.cell_groups) == mesh.cmesh.n_el)
                assert_((mesh.cmesh_tdim[1] is None) == omit_facets)

                expected = vertex_groups if with_groups else 0 * vertex_groups
                nm.testing.assert_array_equal(mesh.cmesh.vertex_groups,
                                              expected)

def test_hdf5_meshio():
    try:
        from igakit import igalib; igalib
    except ImportError:
        tst.report('hdf5_meshio not-tested (missing igalib module)!')
        return

    import tempfile
    import numpy as nm
    import scipy.sparse as sps
    from sfepy.discrete.fem.meshio import HDF5MeshIO
    from sfepy.base.base import Struct
    from sfepy.base.ioutils import Cached, Uncached, SoftLink, \
                                   DataSoftLink
    from sfepy.discrete.iga.domain import IGDomain
    from sfepy.discrete.iga.domain_generators import gen_patch_block_domain
    from sfepy.solvers.ts import TimeStepper
    from sfepy.discrete.fem import Mesh

    conf_dir = op.dirname(__file__)
    mesh0 = Mesh.from_file(data_dir +
                           '/meshes/various_formats/small3d.mesh',
                           prefix_dir=conf_dir)

    shape = [4, 4, 4]
    dims = [5, 5, 5]
    centre = [0, 0, 0]
    degrees = [2, 2, 2]

    nurbs, bmesh, regions = gen_patch_block_domain(dims, shape, centre,
                                                   degrees,
                                                   cp_mode='greville',
                                                   name='iga')
    ig_domain = IGDomain('iga', nurbs, bmesh, regions=regions)

    int_ar = nm.arange(4)

    data = {
        'list': range(4),
        'mesh1': mesh0,
        'mesh2': mesh0,
        'mesh3': Uncached(mesh0),
        'mesh4': SoftLink('/step0/__cdata/data/data/mesh2'),
        'mesh5': DataSoftLink('Mesh','/step0/__cdata/data/data/mesh1/data'),
        'mesh6': DataSoftLink('Mesh','/step0/__cdata/data/data/mesh2/data',
            mesh0),
        'mesh7': DataSoftLink('Mesh','/step0/__cdata/data/data/mesh1/data',
            True),
        'iga' : ig_domain,
        'cached1': Cached(1),
        'cached2': Cached(int_ar),
        'cached3': Cached(int_ar),
        'types': ( True, False, None ),
        'tuple': ('first string', 'druhý UTF8 řetězec'),
        'struct': Struct(
            double=nm.arange(4, dtype=float),
            int=nm.array([2,3,4,7]),
            sparse=sps.csr_array(nm.array([1,0,0,5]).reshape((2,2)))
         )
    }

    with tempfile.NamedTemporaryFile(suffix='.h5', delete=False) as fil:
        io = HDF5MeshIO(fil.name)
        ts = TimeStepper(0,1.,0.1, 10)

        io.write(fil.name, mesh0, {
            'cdata' : Struct(
                mode='custom',
                data=data,
                unpack_markers=False
            )
        }, ts=ts)
        ts.advance()

        mesh = io.read()
        data['problem_mesh'] = DataSoftLink('Mesh', '/mesh', mesh)

        io.write(fil.name, mesh0, {
            'cdata' : Struct(
                mode='custom',
                data=data,
                unpack_markers=True
            )
        }, ts=ts)

        cache = {'/mesh': mesh }
        fout = io.read_data(0, cache=cache)
        fout2 = io.read_data(1, cache=cache )
        out = fout['cdata']
        out2 = fout2['cdata']

        assert_(out['mesh7'] is out2['mesh7'],
                'These two meshes should be in fact the same object')

        assert_(out['mesh6'] is out2['mesh6'],
                'These two meshes should be in fact the same object')

        assert_(out['mesh5'] is not out2['mesh5'],
                'These two meshes shouldn''t be in fact the same object')

        assert_(out['mesh1'] is out['mesh2'],
                'These two meshes should be in fact the same object')

        assert_(out['mesh1'] is out['mesh2'],
                'These two meshes should be in fact the same object')

        assert_(out['mesh4'] is out['mesh2'],
                'These two meshes should be in fact the same object')

        assert_(out['mesh5'] is not out['mesh2'],
                'These two meshes shouldn''t be in fact the same object')

        assert_(out['mesh6'] is out['mesh2'],
                'These two meshes should be in fact the same object')

        assert_(out['mesh7'] is not out['mesh2'],
                'These two meshes shouldn''t be in fact the same object')

        assert_(out['mesh3'] is not out['mesh2'],
                'These two meshes should be different objects')

        assert_(out['cached2'] is out['cached3'],
                'These two array should be the same object')

        assert_(out2['problem_mesh'] is mesh,
                'These two meshes should be the same objects')

        assert_(_compare_meshes(out['mesh1'], mesh0),
                'Failed to restore mesh')

        assert_(_compare_meshes(out['mesh3'], mesh0),
                'Failed to restore mesh')

        assert_((out['struct'].sparse.todense()
                 == data['struct'].sparse.todense()).all(),
                'Sparse matrix restore failed')

        ts.advance()
        io.write(fil.name, mesh0, {
                'cdata' : Struct(
                    mode='custom',
                    data=[
                        DataSoftLink('Mesh',
                                     '/step0/__cdata/data/data/mesh1/data',
                                     mesh0),
                        mesh0
                    ]
                )
        }, ts=ts)
        out3 = io.read_data(2)['cdata']
        assert_(out3[0] is out3[1])

    os.remove(fil.name)

    #this property is not restored
    del data['iga'].nurbs.nurbs

    #not supporting comparison
    del data['iga']._bnf
    del out2['iga']._bnf

    #restoration of this property fails
    del data['iga'].vertex_set_bcs
    del out2['iga'].vertex_set_bcs

    #these soflinks have no information how to unpack, so it must be
    #done manually
    data['mesh4'] = mesh0
    data['mesh5'] = mesh0
    data['mesh7'] = mesh0

    for key, val in out2.items():
        tst.report('comparing:', key)
        tst.assert_equal(val, data[key])
