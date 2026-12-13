"""Post-processing: shock-front shape, its Fourier modes and their growth rates."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .pluto_io import PlutoOutput, Snapshot


def shock_front(snapshot: Snapshot, periodic: bool = True) -> np.ndarray:
    """Shock position x_sh(y) for every row of the grid.

    The shock is taken as the location of the steepest density increase
    along x (centred difference), as in the paper's analysis.

    Args:
        snapshot: One PLUTO output.
        periodic: Whether the x boundaries are periodic. For inflow-outflow
            runs the difference is one-sided at the edges.

    Returns:
        Array of length ny with the shock x position at each y.
    """
    rho = snapshot.rho
    if periodic:
        gradient = np.roll(rho, -1, axis=1) - np.roll(rho, 1, axis=1)
    else:
        gradient = np.gradient(rho, axis=1)
    return snapshot.x[np.argmax(gradient, axis=1)]


def mode_amplitudes(front: np.ndarray, n_modes: int) -> np.ndarray:
    """Amplitudes |A_k| of the Fourier modes k = 1..n_modes of the shock front.

    With this normalisation a front x_sh(y) = a sin(2 pi k y / L_y) has |A_k| = a.
    """
    spectrum = np.fft.rfft(front - front.mean())
    return 2.0 * np.abs(spectrum[1 : n_modes + 1]) / front.size


@dataclass(frozen=True)
class ModeEvolution:
    """Fourier amplitudes of the shock front over time.

    Attributes:
        times: Output times, shape (nt,).
        amplitudes: |A_k|(t), shape (nt, n_modes); column k-1 is mode k.
    """

    times: np.ndarray
    amplitudes: np.ndarray

    @property
    def n_modes(self) -> int:
        return self.amplitudes.shape[1]

    def save_csv(self, path) -> None:
        header = "time," + ",".join(f"A_{k}" for k in range(1, self.n_modes + 1))
        np.savetxt(path, np.column_stack([self.times, self.amplitudes]), delimiter=",", header=header, comments="")

    def log_amplitudes(self) -> np.ndarray:
        """ln|A_k|, with nan where the amplitude is zero (front below grid resolution)."""
        amplitudes = np.where(self.amplitudes > 0, self.amplitudes, np.nan)
        return np.log(amplitudes)

    def growth_rate(self, mode: int, t_start: float, t_end: float) -> float:
        """Exponential growth rate of mode k from a straight-line fit to ln|A_k| in [t_start, t_end].

        Outputs where the mode is not resolved (zero amplitude) are ignored.
        """
        log_amplitude = self.log_amplitudes()[:, mode - 1]
        use = (self.times >= t_start) & (self.times <= t_end) & np.isfinite(log_amplitude)
        if use.sum() < 2:
            raise ValueError(f"mode {mode} is resolved in fewer than two outputs in [{t_start}, {t_end}]")
        slope, _ = np.polyfit(self.times[use], log_amplitude[use], 1)
        return float(slope)


def mode_evolution(output: PlutoOutput, n_modes: int = 10, periodic: bool = True) -> ModeEvolution:
    """Compute the shock-front mode amplitudes for every snapshot of a run."""
    amplitudes = np.array([mode_amplitudes(shock_front(snap, periodic), n_modes) for snap in output])
    return ModeEvolution(times=output.times, amplitudes=amplitudes)
