import numpy as np
import pytest

from wiggle.noise import band_limited_noise


def test_shape_real_zero_mean():
    h = band_limited_noise(64, 32, sigma=0.01, n_max=8, rng=np.random.default_rng(0))
    assert h.shape == (64, 32)
    assert h.dtype == float
    assert abs(h.mean()) < 1e-12


def test_only_low_wavenumbers():
    n_max = 5
    h = band_limited_noise(64, 64, n_max=n_max, rng=np.random.default_rng(1))
    power = np.abs(np.fft.fft2(h))
    ky, kx = np.meshgrid(np.fft.fftfreq(64, 1 / 64), np.fft.fftfreq(64, 1 / 64), indexing="ij")
    outside = ky**2 + kx**2 >= n_max**2
    assert power[outside].max() < 1e-12 * power.max()


def test_seed_is_reproducible():
    a = band_limited_noise(40, 40, n_max=5, rng=np.random.default_rng(7))
    b = band_limited_noise(40, 40, n_max=5, rng=np.random.default_rng(7))
    np.testing.assert_array_equal(a, b)


def test_amplitude_matches_paper_settings():
    # Paper Appendix C: peak noise of roughly 4 per cent.
    h = band_limited_noise(1600, 800, sigma=0.01, n_max=30, rng=np.random.default_rng(3))
    assert 0.02 < np.abs(h).max() < 0.06


def test_rejects_too_many_modes():
    with pytest.raises(ValueError):
        band_limited_noise(32, 32, n_max=16)
