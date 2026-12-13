"""The steady-state solver must reproduce the Mach numbers of the paper's Table 3."""

import numpy as np
import pytest

from wiggle import PhysicalParams, ShockNotFoundError, SteadyState, solve_steady_state

# (lx, cs, phi0, q) -> Mach number listed in Table 3 of the paper
PAPER_MACH = [
    pytest.param((0.75, 0.6, 0.25, 0.0), 2.667, id="set3-Lx0.75"),
    pytest.param((1.0, 0.6, 0.25, 1.0), 2.682, id="set2-q1"),
    pytest.param((1.0, 0.7, 0.25, 0.0), 2.13, id="simulation-A"),
    pytest.param((1.0, 0.3, 0.25, 0.0), 5.001, id="simulation-C"),
]


# For weak potentials the first set of Table 3 matches the Mach number of the
# total upstream speed, sqrt(vx^2 + vy^2) / cs, rather than vx / cs.
PAPER_MACH_TOTAL = [
    pytest.param((1.0, 0.3, 0.025, 0.0), 2.01, id="simulation-B"),
    pytest.param((1.0, 0.3, 0.05, 0.0), 2.55, id="set1-06"),
]


@pytest.mark.slow
@pytest.mark.parametrize("args, mach", PAPER_MACH)
def test_mach_number_matches_paper(args, mach):
    state = solve_steady_state(PhysicalParams(*args))
    assert state.mach == pytest.approx(mach, rel=0.01)


@pytest.mark.slow
@pytest.mark.parametrize("args, mach", PAPER_MACH_TOTAL)
def test_total_mach_number_matches_paper(args, mach):
    state = solve_steady_state(PhysicalParams(*args))
    assert state.mach_total == pytest.approx(mach, rel=0.015)


@pytest.fixture(scope="module")
def state() -> SteadyState:
    return solve_steady_state(PhysicalParams(lx=0.75, cs=0.6, phi0=0.25))


@pytest.mark.slow
def test_jump_conditions(state):
    cs = state.params.cs
    i = np.searchsorted(state.x, state.x_shock)
    upstream, downstream = state.vx[i - 1], state.vx[i + 1]
    assert upstream * downstream == pytest.approx(cs**2, rel=1e-2)
    assert state.vy[i - 1] == pytest.approx(state.vy[i + 1], abs=1e-2)
    assert upstream > cs > downstream


@pytest.mark.slow
def test_crossing_time_matches_paper(state):
    assert state.crossing_time == pytest.approx(1.499, abs=2e-3)


@pytest.mark.slow
def test_save_load_roundtrip(state, tmp_path):
    path = tmp_path / "steady.npz"
    state.save(path)
    loaded = SteadyState.load(path)
    assert loaded.params == state.params
    assert loaded.mach == state.mach
    assert loaded.mach_total == state.mach_total
    np.testing.assert_array_equal(loaded.vx, state.vx)


@pytest.mark.slow
def test_periodic_velocity(state):
    lx = state.params.lx
    x = np.array([0.1, 0.3])
    np.testing.assert_allclose(state.velocity(x)[0], state.velocity(x + lx)[0])


@pytest.mark.slow
def test_no_shock_raises():
    # Table 3, first set, entry 04: no shocked steady state exists.
    with pytest.raises(ShockNotFoundError):
        solve_steady_state(PhysicalParams(lx=1.0, cs=0.6, phi0=0.025))
