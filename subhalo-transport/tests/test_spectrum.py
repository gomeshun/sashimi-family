import numpy as np

from subhalo_transport.spectrum import LinearPowerSpectrum


def test_sharp_k_power_law_against_analytic_integral_and_derivative():
    k = np.geomspace(1e-7, 1e6, 1000)
    amplitude, slope = 2.4, -1.5
    spectrum = LinearPowerSpectrum(k, amplitude*k**slope, None)
    mass = np.array([1., 100., 1e8, 1e12])
    density, alpha = 3.9e10, 1.8
    upper = alpha/np.cbrt(3*mass/(4*np.pi*density))
    expected = amplitude/(2*np.pi**2)*(upper**(slope+3)-k[0]**(slope+3))/(slope+3)
    expected_d = -amplitude*upper**(slope+3)/(6*np.pi**2*mass)
    variance, derivative = spectrum.sharp_k_variance(mass, density, alpha=alpha, quadrature_points=4000)
    np.testing.assert_allclose(variance, expected, rtol=2e-9)
    np.testing.assert_allclose(derivative, expected_d, rtol=2e-14)


def test_cutoff_limits_microhalo_variance():
    k = np.geomspace(1e-7, 1e8, 10000)
    spectrum = LinearPowerSpectrum(k, np.ones_like(k), free_streaming_k_mpc_inv=1e3)
    variance, derivative = spectrum.sharp_k_variance([1e-8, 1e-9], 4e10, quadrature_points=4000)
    exact = np.sqrt(np.pi)*1e9/(8*np.pi**2)
    np.testing.assert_allclose(variance, exact, rtol=3e-5)
    assert np.all(derivative == 0)
