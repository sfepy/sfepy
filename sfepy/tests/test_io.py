import os.path as op
import numpy as nm
import scipy.sparse as sp

from sfepy.base.base import assert_
import sfepy.base.testing as tst

def test_sparse_matrix_hdf5(output_dir):
    from sfepy.base.ioutils import (write_sparse_matrix_hdf5,
                                    read_sparse_matrix_hdf5, pt)
    if pt is None:
        tst.report('skipped (no pytables)')
        return

    filename = op.join(output_dir, 'mtx.h5')

    aux = nm.random.rand(5, 5)
    aux[1,:] = aux[:,2] = aux[3,:] = 0.0

    mtx = sp.csr_array(aux, dtype = nm.float64)
    tst.report('saving matrix into %s...' % filename)
    write_sparse_matrix_hdf5(filename, mtx)
    tst.report('reading...')
    mtx2 = read_sparse_matrix_hdf5(filename)
    tst.report('difference:\n%s' % (mtx2 - mtx).__repr__())

    assert_(mtx.shape == mtx2.shape)
    assert_(mtx.dtype == mtx2.dtype)
    assert_(mtx.format == mtx2.format)
    assert_(nm.allclose(mtx.data, mtx2.data))
    assert_(nm.allclose(mtx.indices, mtx2.indices))
    assert_(nm.allclose(mtx.indptr, mtx2.indptr))

def test_sparse_matrix_hdf5_output_format(output_dir):
    from sfepy.base.ioutils import (write_sparse_matrix_hdf5,
                                    read_sparse_matrix_hdf5, pt)
    if pt is None:
        tst.report('skipped (no pytables)')
        return

    filename = op.join(output_dir, 'mtx_format.h5')

    aux = nm.array([[1.0, 2.0, 0.0], [0.0, 0.0, 3.0]])
    for stored in ['csr', 'csc']:
        write_sparse_matrix_hdf5(filename, sp.csr_array(aux).asformat(stored))
        for output_format in ['csr', 'csc']:
            mtx = read_sparse_matrix_hdf5(filename, output_format)
            assert_(mtx.format == output_format)
            assert_(nm.array_equal(mtx.toarray(), aux))

    # write_sparse_matrix_to_hdf5() does not store COO, so write it directly.
    coo = sp.coo_array(aux)
    with pt.open_file(filename, mode='w') as fd:
        info = fd.create_group(fd.root, 'info')
        fd.create_array(info, 'dtype', coo.dtype.str.encode())
        fd.create_array(info, 'shape', coo.shape)
        fd.create_array(info, 'format', b'coo')
        data = fd.create_group(fd.root, 'data')
        fd.create_array(data, 'data', coo.data)
        fd.create_array(data, 'rows', coo.row)
        fd.create_array(data, 'cols', coo.col)
    for output_format in [None, 'csr', 'csc']:
        mtx = read_sparse_matrix_hdf5(filename, output_format)
        assert_(mtx.format == (output_format or 'coo'))
        assert_(nm.array_equal(mtx.toarray(), aux))

def test_recursive_dict_hdf5(output_dir):
    from sfepy.base.ioutils import write_dict_hdf5, read_dict_hdf5, pt
    if pt is None:
        tst.report('skipped (no pytables)')
        return

    filename = op.join(output_dir, 'dict.h5')

    test = {'A' : 0, 'B' : {'C' : [0, 1],
                            'D' : {'E' : {'F' : {'G' : 2.0}}}}}

    tst.report('%s' % test)
    tst.report('saving into %s...' % filename)
    write_dict_hdf5(filename, test)
    tst.report('reading...')
    test2 = read_dict_hdf5(filename)
    tst.report('%s' % test2)

    assert_(test == test2)

def test_extract_time_history(output_dir):
    from sfepy import data_dir
    from sfepy.base.base import Struct
    from sfepy.base.ioutils import pt
    from sfepy.discrete.fem import Mesh
    from sfepy.discrete.fem.meshio import HDF5MeshIO
    from sfepy.solvers.ts import TimeStepper
    import sfepy.postprocess.time_history as th

    if pt is None:
        tst.report('skipped (no pytables)')
        return

    mesh = Mesh.from_file(data_dir + '/meshes/various_formats/small3d.mesh')
    conn = mesh.get_conn('3_4')

    filename = op.join(output_dir, 'time_history.h5')
    io = HDF5MeshIO(filename)
    ts = TimeStepper(0.0, 1.0, n_step=3)
    for step, time in ts:
        u = (step + 1.0) * nm.arange(mesh.n_nod, dtype=nm.float64)[:, None]
        p = (step + 1.0) * nm.arange(mesh.n_el, dtype=nm.float64)
        out = {
            'u' : Struct(name='output_data', mode='vertex', data=u,
                         var_name='u', dofs=None),
            'p' : Struct(name='output_data', mode='cell',
                         data=p.reshape((-1, 1, 1, 1)),
                         var_name='p', dofs=None),
        }
        io.write(filename, mesh, out, ts=ts)

    steps = nm.arange(1.0, 4.0)[:, None]

    ths, _ = th.extract_time_history(filename, 'u n 1 3, p e 2',
                                     verbose=False)
    assert_(nm.allclose(ths['u'][1], 1 * steps))
    assert_(nm.allclose(ths['u'][3], 3 * steps))
    assert_(nm.allclose(ths['p'][2], 2 * steps))

    # A nodal variable requested in cells.
    ths, _ = th.extract_time_history(filename, 'u e 0 5', verbose=False)
    for iel in [0, 5]:
        assert_(sorted(ths['u'][iel].keys()) == sorted(conn[iel]))
        for ii in conn[iel]:
            assert_(nm.allclose(ths['u'][iel][ii], ii * steps))

    aths = th.average_vertex_var_in_cells(ths)
    for iel in [0, 5]:
        assert_(nm.allclose(aths['u'][iel], conn[iel].mean() * steps))
