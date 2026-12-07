import numpy as np
import pytest

from subhalo_transport.population import PopulationLayout, ResponseKernel
from subhalo_transport.validation import exact_piecewise_response_errors


def test_nearby_terminal_jumps_integrate_the_actual_lifetime_difference():
    layout = PopulationLayout(1)
    live = layout.frame([1.], [0], [1.], [1])
    merged = layout.frame([1.], [1], [1.], [1])

    def kernel(event):
        return ResponseKernel([0., event, event, 1.], [live, live, merged, merged], layout, [1.])

    reference_event = .5
    candidate_event = reference_event + 1e-8
    errors = exact_piecewise_response_errors(kernel(candidate_event), kernel(reference_event), [[1.]])
    width = candidate_event-reference_event
    assert errors["integral_abs"][0, 0] == pytest.approx(width, rel=1e-13, abs=0)
    assert errors["integral_abs"][1, 0] == pytest.approx(width, rel=1e-13, abs=0)
    assert errors["signed_integral"][0, 0] == pytest.approx(width, rel=1e-13, abs=0)
    assert errors["signed_integral"][1, 0] == pytest.approx(-width, rel=1e-13, abs=0)
    assert errors["max_abs"][0, 0] == 1.
    assert errors["horizon"] == 1.


def test_linear_error_crossing_zero_uses_two_triangles():
    layout = PopulationLayout(1)

    def kernel(retained):
        frames = [layout.frame([1.], [0], [mass], [1]) for mass in retained]
        return ResponseKernel([0., 1.], frames, layout, [1.])

    bound = layout.mass_slice.start
    stripped = bound + 1
    errors = exact_piecewise_response_errors(
        kernel([.8, .2]), kernel([.5, .5]), [[1.]],
        channel_groups={"all_mass": np.array([bound, stripped])})
    # The bound-mass difference goes linearly from +0.3 to -0.3.
    assert errors["integral_abs"][bound, 0] == pytest.approx(.15)
    assert errors["signed_integral"][bound, 0] == pytest.approx(0., abs=1e-15)
    assert errors["max_abs"][bound, 0] == pytest.approx(.3)
    # Bound and stripped mass errors cancel before the absolute value.
    assert errors["groups"]["all_mass"]["integral_abs"][0] == pytest.approx(0., abs=1e-15)
