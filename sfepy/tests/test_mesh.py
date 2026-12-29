import numpy as nm

from sfepy.discrete.fem.mesh import fix_double_nodes


def test_fix_three_coincident_nodes():
    coors = nm.array([(0., 0.), (1., 0.), (0., 1.),
                      (0., 0.), (-1., 0.), (0., 0.), (0., -1.)])
    triangles = nm.array([(0, 1, 2), (3, 2, 4), (5, 4, 6)])
    ngroups = nm.zeros(len(coors), dtype=nm.int32)

    merged, _, (conn,) = fix_double_nodes(coors, ngroups, [triangles])

    assert len(merged) == 5
    assert (conn[:, 0] == 0).all()
    nm.testing.assert_array_equal(merged[conn], coors[triangles])
