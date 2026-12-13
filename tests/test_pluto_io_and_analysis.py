"""File formats and shock-front analysis, using synthetic PLUTO output."""

import numpy as np
import pytest

from wiggle.analysis import mode_amplitudes, mode_evolution, shock_front
from wiggle.config import load_config
from wiggle.pluto_io import PlutoOutput, cell_edges, write_input_field, write_input_grid


def _write_fake_output(directory, x_edges, y_edges, frames):
    """Mimic PLUTO's dbl output with multiple_files."""
    directory.mkdir()
    write_input_grid(directory / "grid.out", x_edges, y_edges)
    log = []
    for n, (t, rho) in enumerate(frames):
        for var, field in (("rho", rho), ("vx1", np.ones_like(rho)), ("vx2", np.zeros_like(rho))):
            write_input_field(directory / f"{var}.{n:04d}.dbl", field)
        log.append(f"{n} {t:e} 1.0e-03 {n * 10} multiple_files little rho vx1 vx2")
    (directory / "dbl.out").write_text("\n".join(log) + "\n")


def _shocked_density(x, y, amplitude, mode, ly):
    """rho = 1 upstream, 4 downstream of a front at x = 0.5 + a sin(2 pi m y / ly)."""
    front = 0.5 + amplitude * np.sin(2 * np.pi * mode * y / ly)
    return np.where(x[np.newaxis, :] >= front[:, np.newaxis], 4.0, 1.0)


def test_grid_roundtrip(tmp_path):
    x_edges, y_edges = cell_edges(10, 1.0), cell_edges(20, 2.0)
    write_input_grid(tmp_path / "grid.out", x_edges, y_edges)
    gx, gy = PlutoOutput._read_grid(tmp_path / "grid.out")
    np.testing.assert_allclose(gx, x_edges)
    np.testing.assert_allclose(gy, y_edges)


def test_mode_amplitude_of_sine():
    y = np.linspace(0, 2, 256, endpoint=False)
    front = 0.3 + 0.05 * np.sin(2 * np.pi * 3 * y / 2)
    amps = mode_amplitudes(front, 5)
    assert amps[2] == pytest.approx(0.05, rel=1e-6)
    assert np.delete(amps, 2).max() < 1e-12


def test_shock_front_and_growth_rate(tmp_path):
    nx, ny, lx, ly = 400, 128, 1.0, 2.0
    x_edges, y_edges = cell_edges(nx, lx), cell_edges(ny, ly)
    x, y = 0.5 * (x_edges[:-1] + x_edges[1:]), 0.5 * (y_edges[:-1] + y_edges[1:])
    rate, times = 0.5, np.linspace(0, 4, 9)
    frames = [(t, _shocked_density(x, y, 0.01 * np.exp(rate * t), 2, ly)) for t in times]
    _write_fake_output(tmp_path / "output", x_edges, y_edges, frames)

    output = PlutoOutput(tmp_path / "output")
    assert len(output) == len(times)
    np.testing.assert_allclose(output.times, times)
    assert output[0].rho.shape == (ny, nx)

    front = shock_front(output[-1])
    assert front.mean() == pytest.approx(0.5, abs=2 / nx)

    evolution = mode_evolution(output, n_modes=4)
    assert evolution.growth_rate(2, 0.0, 4.0) == pytest.approx(rate, rel=0.05)


def test_load_config_expands_sweep(tmp_path):
    cfg = tmp_path / "sweep.toml"
    cfg.write_text("[physics]\nlx = 1.0\ncs = [0.3, 0.4]\nphi0 = [0.1, 0.2, 0.25]\n[grid]\nny = 100\n")
    root, sims = load_config(cfg)
    assert len(sims) == 6
    assert {s.params.cs for s in sims} == {0.3, 0.4}
    assert sims[0].grid.ny == 100
    assert sims[0].nx == 800
    assert len({s.name for s in sims}) == 6


def test_load_config_rejects_unknown_keys(tmp_path):
    cfg = tmp_path / "bad.toml"
    cfg.write_text("[physics]\nlx = 1.0\ncs = 0.3\nphi0 = 0.1\nsound_speed = 2\n")
    with pytest.raises(ValueError, match="sound_speed"):
        load_config(cfg)


def test_repository_configs_load():
    from pathlib import Path

    configs = sorted((Path(__file__).parents[1] / "configs").glob("*.toml"))
    assert configs
    for path in configs:
        _, sims = load_config(path)
        assert sims
