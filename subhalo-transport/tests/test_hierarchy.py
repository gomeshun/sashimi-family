import numpy as np

from subhalo_transport.hierarchy import AncestorTable


def test_log_affine_field_on_variable_mass_grid_and_exterior():
    masses = np.array([[1., 10., 100.], [2., 20., 200.], [4., 40., 400.]])
    z = np.array([0., 1., 2.])
    values = masses**.3*10**(.2*z[:, None])
    table = AncestorTable(masses, z, {"response": values, "zero": np.zeros_like(values)})
    query_m, query_z = np.array([7., 30., 1e6]), np.array([.4, 1.3, .5])
    result, outside = table.evaluate(query_m, query_z, return_outside=True)
    np.testing.assert_allclose(result["response"][:2], query_m[:2]**.3*10**(.2*query_z[:2]), rtol=2e-14)
    np.testing.assert_array_equal(outside, [False, False, True])
    assert result["response"][-1] == 0.
    np.testing.assert_array_equal(result["zero"], 0.)
