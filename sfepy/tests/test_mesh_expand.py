def test_mesh_expand():
    import numpy as nm
    from sfepy.mesh.mesh_tools import expand2d
    from sfepy.discrete.fem.mesh import Mesh
    from sfepy import data_dir

    mesh2d = Mesh.from_file(data_dir + '/meshes/2d/square_quad.mesh')
    mesh3d_ref = Mesh.from_file(data_dir +\
                                '/meshes/3d/cube_medium_hexa.mesh')
    mesh3d_gen = expand2d(mesh2d, 0.1, 10)
    mesh3d_gen.coors[:,2] += -0.5

    d0 = nm.sort(nm.linalg.norm(mesh3d_ref.coors, axis=1))
    d1 = nm.sort(nm.linalg.norm(mesh3d_gen.coors, axis=1))
    ok =  nm.linalg.norm(d0 - d1) < 1e-6
    assert ok


def test_extrude_mixed_mesh_cell_groups():
    import numpy as nm
    from sfepy.mesh.mesh_tools import extrude
    from sfepy.discrete.fem.mesh import Mesh

    coors = nm.array([[0, 0], [1, 0], [1, 1], [0, 1], [2, 0], [2, 1]],
                     dtype=float)
    conns = [nm.array([[0, 1, 2, 3]]), nm.array([[1, 4, 5], [1, 5, 2]])]
    mesh2d = Mesh.from_data('mixed', coors, None, conns,
                            [nm.array([1]), nm.array([2, 3])], ['2_4', '2_3'])

    for wedge_to_tetra, desc, n_el in [(False, '3_6', 4), (True, '3_4', 12)]:
        mesh3d = extrude(mesh2d, (0.5, 2), wedge_to_tetra=wedge_to_tetra)
        assert mesh3d.n_el == 2 + n_el

        _, cells = mesh3d.get_conn('3_8', ret_cells=True)
        assert (mesh3d.cmesh.cell_groups[cells] == 1).all()

        # The triangle 2 lies below the diagonal y = x - 1, 3 above it.
        conn, cells = mesh3d.get_conn(desc, ret_cells=True)
        centres = mesh3d.coors[conn].mean(axis=1)
        expected = nm.where(centres[:, 1] < centres[:, 0] - 1, 2, 3)
        assert len(conn) == n_el
        assert (mesh3d.cmesh.cell_groups[cells] == expected).all()


def test_revolve_axis_length():
    import numpy as nm
    from scipy.spatial.transform import Rotation
    from sfepy.mesh.mesh_tools import revolve
    from sfepy.discrete.fem.mesh import Mesh

    coors = nm.array([[2, 0], [3, 0], [3, 1], [2, 1]], dtype=float)
    mesh2d = Mesh.from_data('square', coors, None, [nm.array([[0, 1, 2, 3]])],
                            [nm.array([1])], ['2_4'])
    coors3d = nm.c_[coors, nm.zeros(4)]

    for axis in [(0, 1, 0), (0, 2, 0), (1, 1, 0), (3, 3, 0)]:
        unit = nm.array(axis) / nm.linalg.norm(axis)
        mesh3d = revolve(mesh2d, 4, (0, 0, 0), v=axis, phi_max=90)
        expected = Rotation.from_rotvec(0.5 * nm.pi * unit).apply(coors3d)
        assert nm.allclose(mesh3d.coors[-4:], expected)

        # A full revolution closes on the first layer without overlaps.
        mesh3d = revolve(mesh2d, 4, (0, 0, 0), v=axis)
        assert mesh3d.n_nod == 16


def test_extrude_scalar_scale():
    import numpy as nm
    from sfepy.mesh.mesh_tools import extrude
    from sfepy.discrete.fem.mesh import Mesh

    coors = nm.array([[-1, -1], [1, -1], [1, 1], [-1, 1]], dtype=float)
    mesh2d = Mesh.from_data('square', coors, None, [nm.array([[0, 1, 2, 3]])],
                            [nm.array([1])], ['2_4'])

    # A scalar scale applies to each layer on top of the previous one.
    mesh3d = extrude(mesh2d, (0.5, 3), scale=0.5)
    layers = mesh3d.coors.reshape((4, 4, 3))
    for k, layer in enumerate(layers):
        assert nm.allclose(nm.abs(layer[:, :2]), 0.5**k)
        assert nm.allclose(layer[:, 2], 0.5 * k)

    mesh3d = extrude(mesh2d, (0.5, 3), scale=1.0)
    assert nm.allclose(mesh3d.coors, extrude(mesh2d, (0.5, 3)).coors)
