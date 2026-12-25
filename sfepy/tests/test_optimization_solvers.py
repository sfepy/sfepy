import numpy as nm
import pytest

from sfepy.base.base import dict_to_struct
from sfepy.solvers import Solver

@pytest.mark.parametrize('method', ['fmin', 'fmin_bfgs', 'fmin_cg',
                                    'fmin_l_bfgs_b', 'fmin_powell'])
def test_scipy_fmin_like(method):
    conf = dict_to_struct({'name' : 'opt', 'kind' : 'nls.scipy_fmin_like',
                           'method' : method, 'i_max' : 200,
                           'verbose' : False})
    solver = Solver.any_from_conf(
        conf,
        obj_fun=lambda x: nm.sum((x - 1.0)**2),
        obj_fun_grad=lambda x: 2.0 * (x - 1.0),
        obj_args=(),
    )
    out = solver(nm.zeros(2))

    # fmin_l_bfgs_b returns also the function value and the information.
    xit = out[0] if isinstance(out, tuple) else out
    nm.testing.assert_allclose(xit, 1.0, atol=1e-3)
