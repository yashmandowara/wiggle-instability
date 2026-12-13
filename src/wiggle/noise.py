"""Random initial density perturbation (paper Appendix C)."""

from __future__ import annotations

import numpy as np


def band_limited_noise(
    ny: int,
    nx: int,
    sigma: float = 0.01,
    n_max: int = 30,
    rng: np.random.Generator | None = None,
) -> np.ndarray:
    """Real, zero-mean random field h(x, y) made of large-scale Fourier modes.

    The field is a sum of plane waves with integer wavenumbers (k, l) in a disk
    k^2 + l^2 < n_max^2. Each mode has a Gaussian amplitude with standard deviation
    sigma / n_max and a uniform random phase. These are the settings used for the
    paper's simulations.

    Args:
        ny, nx: Number of grid points along y (first axis) and x (second axis).
        sigma: Overall noise level.
        n_max: Largest wavenumber included.
        rng: Random generator; pass ``np.random.default_rng(seed)`` for
            reproducible noise.

    Returns:
        Array of shape (ny, nx).
    """
    if rng is None:
        rng = np.random.default_rng()
    if 2 * n_max >= min(nx, ny):
        raise ValueError(f"n_max={n_max} too large for a {ny} x {nx} grid")

    # Half of the wavenumber disk; the other half follows from h being real.
    ky, kx = np.meshgrid(np.arange(-n_max, n_max + 1), np.arange(-n_max, n_max + 1), indexing="ij")
    in_disk = ky**2 + kx**2 < n_max**2
    half_plane = (kx > 0) | ((kx == 0) & (ky > 0))
    ky, kx = ky[in_disk & half_plane], kx[in_disk & half_plane]

    amplitude = np.abs(rng.normal(0.0, sigma / n_max, ky.size))
    phase = rng.uniform(-np.pi, np.pi, ky.size)

    # Hermitian spectrum: c(k) and c(-k) = conj(c(k)) each carry half the amplitude.
    spectrum = np.zeros((ny, nx), dtype=complex)
    coeff = 0.5 * amplitude * np.exp(1j * phase)
    spectrum[ky % ny, kx % nx] = coeff
    spectrum[-ky % ny, -kx % nx] = np.conj(coeff)

    return np.fft.ifft2(spectrum).real * (ny * nx)
