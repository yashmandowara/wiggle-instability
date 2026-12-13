"""Steady-state spiral shock (paper Sect. 2.2 and Appendix B).

For a flow that depends on x only, the momentum equations reduce to
(paper eqs. 6-7, with mass flux rho * v_x = 1):

    dv_x/dx = (2 Omega v_y + F_x - dPhi/dx) / (v_x - c_s^2 / v_x)
    dv_y/dx = (1 - q/2) (-2 Omega + F_y / v_x)

A shocked solution passes smoothly through a sonic point x_s (v_x = c_s),
where the numerator must vanish, and jumps back to subsonic speed at a
shock x_sh satisfying the isothermal jump conditions

    v_y,+ = v_y,-        and        v_x,+ v_x,- = c_s^2 .

The shooting method integrates forwards and backwards from a trial sonic
point, finds where the first jump condition holds, and adjusts x_s until
the second one does too.
"""

from __future__ import annotations

import contextlib
import logging
import os
import sys
import warnings
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy.integrate import ode
from scipy.interpolate import interp1d
from scipy.optimize import root

from .params import PhysicalParams

log = logging.getLogger(__name__)


class ShockNotFoundError(RuntimeError):
    """Raised when no steady state with a shock exists for the given parameters."""


@dataclass(frozen=True)
class SteadyState:
    """Periodic steady-state shock solution on one period [0, lx).

    Attributes:
        params: Physical parameters of the solution.
        x_sonic: Position of the sonic point, in [0, lx).
        x_shock: Position of the shock, in [0, lx).
        vx_upstream, vy_upstream: Velocity immediately before the shock.
        x, vx, vy: Velocity profile sampled on a fine uniform grid in [0, lx).
    """

    params: PhysicalParams
    x_sonic: float
    x_shock: float
    vx_upstream: float
    vy_upstream: float
    x: np.ndarray
    vx: np.ndarray
    vy: np.ndarray

    @property
    def mach(self) -> float:
        """Shock Mach number v_x / c_s upstream of the shock (definition of the paper's Table 3)."""
        return self.vx_upstream / self.params.cs

    @property
    def mach_total(self) -> float:
        """Mach number of the total upstream speed, sqrt(v_x^2 + v_y^2) / c_s."""
        return float(np.hypot(self.vx_upstream, self.vy_upstream)) / self.params.cs

    @property
    def density(self) -> np.ndarray:
        """Density profile; the mass flux is normalised to rho * v_x = 1."""
        return 1.0 / self.vx

    @property
    def crossing_time(self) -> float:
        """Time T_x = integral of dx / v_x for a gas parcel to cross one period."""
        return float(np.mean(1.0 / self.vx) * self.params.lx)

    def velocity(self, x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Velocity (v_x, v_y) at arbitrary positions, using periodicity."""
        lx = self.params.lx
        return (
            np.interp(x, self.x, self.vx, period=lx),
            np.interp(x, self.x, self.vy, period=lx),
        )

    def save(self, path: str | Path) -> None:
        np.savez(
            path,
            x=self.x,
            vx=self.vx,
            vy=self.vy,
            x_sonic=self.x_sonic,
            x_shock=self.x_shock,
            vx_upstream=self.vx_upstream,
            vy_upstream=self.vy_upstream,
            **{f"param_{k}": v for k, v in self.params.as_dict().items()},
        )

    @classmethod
    def load(cls, path: str | Path) -> SteadyState:
        with np.load(path) as data:
            params = PhysicalParams(
                **{k[len("param_") :]: float(data[k]) for k in data.files if k.startswith("param_")}
            )
            return cls(
                params=params,
                x_sonic=float(data["x_sonic"]),
                x_shock=float(data["x_shock"]),
                vx_upstream=float(data["vx_upstream"]),
                vy_upstream=float(data["vy_upstream"]),
                x=data["x"],
                vx=data["vx"],
                vy=data["vy"],
            )


@dataclass(frozen=True)
class _Branch:
    """One integrated branch of the ODE, with x increasing."""

    x: np.ndarray
    vx: np.ndarray
    vy: np.ndarray

    def interpolators(self):
        def make(values):
            return interp1d(self.x, values, bounds_error=False, fill_value=np.nan)

        return make(self.vx), make(self.vy)


@dataclass(frozen=True)
class _ShockMatch:
    x_shock: float  # unwrapped, in [x_sonic, x_sonic + lx]
    jump_residual: float  # v_x,+ v_x,- - c_s^2
    forward: _Branch
    backward: _Branch  # shifted by +lx so it overlaps the forward branch


class SteadyStateSolver:
    """Shooting-method solver for the periodic steady-state shock.

    The numerical settings reproduce those used for the paper.

    Args:
        params: Physical parameters.
        n_steps: Number of integration output points over one period.
        sonic_offset: Relative offset from c_s used to start the integration
            just above (forwards) or below (backwards) the sonic point.
        n_scan: Number of trial sonic points scanned to bracket the solution.
        scan_range: Fraction of the period [start, end) that is scanned.
        n_guess: Number of points used to bracket the first jump condition.
        xtol: Tolerance of the root finders.
    """

    def __init__(
        self,
        params: PhysicalParams,
        n_steps: int = 10_001,
        sonic_offset: float = 1e-6,
        n_scan: int = 1232,
        scan_range: tuple[float, float] = (0.0, 1.0),
        n_guess: int = 1001,
        xtol: float = 1e-10,
    ) -> None:
        self.p = params
        self.n_steps = n_steps
        self.dx = params.lx / (n_steps - 1)
        self.eps = params.cs * sonic_offset
        self.n_scan = n_scan
        self.scan_range = scan_range
        self.n_guess = n_guess
        self.xtol = xtol
        self._k = 2.0 * np.pi / params.lx

    # -- model -------------------------------------------------------------

    def potential_gradient(self, x: float) -> float:
        """dPhi_s/dx for Phi_s = phi0 cos(2 pi x / lx)."""
        return -self.p.phi0 * self._k * np.sin(self._k * x)

    def _rhs(self, x: float, y: np.ndarray) -> list[float]:
        vx, vy = y
        p = self.p
        dvx = (2.0 * p.omega * vy + p.fx - self.potential_gradient(x)) / (vx - p.cs**2 / vx)
        dvy = (1.0 - 0.5 * p.q) * (-2.0 * p.omega + p.fy / vx)
        return [dvx, dvy]

    def _sonic_vy(self, x_sonic: float) -> float:
        """v_y at the sonic point, where the numerator of dv_x/dx must vanish."""
        return (self.potential_gradient(x_sonic) - self.p.fx) / (2.0 * self.p.omega)

    # -- integration -------------------------------------------------------

    def _integrate(self, x_sonic: float, direction: int) -> _Branch:
        """Integrate from the sonic point forwards (+1) or backwards (-1)."""
        y0 = [self.p.cs + direction * self.eps, self._sonic_vy(x_sonic)]
        solver = ode(self._rhs).set_integrator("lsoda", atol=1e-10)
        solver.set_initial_value(y0, x_sonic)

        xs, ys = [x_sonic], [np.asarray(y0)]
        while solver.successful() and len(xs) < self.n_steps:
            solver.integrate(solver.t + direction * self.dx)
            xs.append(solver.t)
            ys.append(solver.y.copy())  # SciPy reuses the array: copy it

        x, y = np.asarray(xs), np.asarray(ys)
        if direction < 0:
            x, y = x[::-1], y[::-1]
        return _Branch(x=x, vx=y[:, 0], vy=y[:, 1])

    def _match_shock(self, x_sonic: float) -> _ShockMatch | None:
        """Find where v_y of both branches agree (first jump condition)."""
        if not np.isfinite(x_sonic):
            return None
        with _quiet_integrator():
            forward = self._integrate(x_sonic, +1)
            back = self._integrate(x_sonic, -1)
        backward = _Branch(x=back.x + self.p.lx, vx=back.vx, vy=back.vy)

        vxf, vyf = forward.interpolators()
        vxb, vyb = backward.interpolators()

        x = np.arange(x_sonic, x_sonic + self.p.lx, self.dx)
        overlap = np.isfinite(vxf(x) + vxb(x))
        if not overlap.any():
            return None

        def vy_mismatch(xx):
            return vyf(xx) - vyb(xx)

        guesses = np.linspace(x[overlap].min(), x[overlap].max(), self.n_guess)
        start = guesses[np.nanargmin(np.abs(vy_mismatch(guesses)))]
        sol = root(vy_mismatch, start, method="hybr", options={"xtol": self.xtol})
        if not sol.success:
            return None

        x_shock = float(sol.x[0])
        residual = float(vxf(x_shock) * vxb(x_shock) - self.p.cs**2)
        return _ShockMatch(x_shock, residual, forward, backward)

    def _jump_residual(self, x_sonic) -> float:
        """Second jump condition at the shock for a trial sonic point (nan if none)."""
        x_sonic = float(np.atleast_1d(x_sonic)[0])
        match = self._match_shock(x_sonic)
        return np.nan if match is None else match.jump_residual

    # -- public API ----------------------------------------------------------

    def solve(self) -> SteadyState:
        """Return the steady state, or raise ShockNotFoundError."""
        lx = self.p.lx
        start, end = self.scan_range
        trial = np.linspace(start * lx, end * lx, self.n_scan)
        residuals = np.array([self._jump_residual(x) for x in trial])
        if not np.isfinite(residuals).any():
            raise ShockNotFoundError(f"no shocked steady state for {self.p}")

        guess = trial[np.nanargmin(np.abs(residuals))]
        sol = root(self._jump_residual, guess, method="hybr", options={"xtol": self.xtol})
        if not (sol.success and np.isfinite(sol.x[0])):
            raise ShockNotFoundError(f"sonic-point search did not converge for {self.p}")

        x_sonic = float(np.mod(sol.x[0], lx))
        match = self._match_shock(x_sonic)
        if match is None:
            raise ShockNotFoundError(f"no shock for the converged sonic point, {self.p}")

        x, vx, vy = self._periodic_profile(x_sonic, match)
        if not (np.isfinite(vx).all() and np.isfinite(vy).all()):
            raise ShockNotFoundError(f"incomplete steady-state profile for {self.p}")

        vxf, vyf = match.forward.interpolators()
        vx_upstream, vy_upstream = float(vxf(match.x_shock)), float(vyf(match.x_shock))
        log.debug(
            "steady state %s: x_s=%.4f x_sh=%.4f M=%.3f",
            self.p.label,
            x_sonic,
            np.mod(match.x_shock, lx),
            vx_upstream / self.p.cs,
        )
        return SteadyState(
            params=self.p,
            x_sonic=x_sonic,
            x_shock=float(np.mod(match.x_shock, lx)),
            vx_upstream=vx_upstream,
            vy_upstream=vy_upstream,
            x=x,
            vx=vx,
            vy=vy,
        )

    def _periodic_profile(self, x_sonic: float, match: _ShockMatch):
        """Assemble the solution on [0, lx): forward branch up to the shock, backward after."""
        lx = self.p.lx
        x = np.arange(self.n_steps - 1) * self.dx
        # Representative of each point in [x_sonic, x_sonic + lx).
        u = x_sonic + np.mod(x - x_sonic, lx)
        upstream = u <= match.x_shock

        vxf, vyf = match.forward.interpolators()
        vxb, vyb = match.backward.interpolators()
        vx = np.where(upstream, vxf(u), vxb(u))
        vy = np.where(upstream, vyf(u), vyb(u))
        return x, vx, vy


def solve_steady_state(params: PhysicalParams, **solver_options) -> SteadyState:
    """Convenience wrapper around :class:`SteadyStateSolver`."""
    return SteadyStateSolver(params, **solver_options).solve()


@contextlib.contextmanager
def _quiet_integrator():
    """Silence LSODA's Fortran messages (written straight to fd 1) and SciPy warnings."""
    sys.stdout.flush()
    saved = os.dup(1)
    try:
        with open(os.devnull, "wb") as devnull:
            os.dup2(devnull.fileno(), 1)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", UserWarning)
            yield
    finally:
        sys.stdout.flush()
        os.dup2(saved, 1)
        os.close(saved)
