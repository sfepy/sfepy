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
