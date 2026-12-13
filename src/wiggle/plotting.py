"""Figures and movies. Uses the non-interactive Agg backend (works on clusters)."""

from __future__ import annotations

import shutil
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib import animation  # noqa: E402

from .analysis import ModeEvolution  # noqa: E402
from .pluto_io import PlutoOutput, Snapshot  # noqa: E402
from .steady_state import SteadyState  # noqa: E402

DENSITY_CMAP = "viridis"


def plot_steady_state(state: SteadyState, path: Path) -> None:
    """Velocity and density profiles of the steady state, with sonic point and shock."""
    p = state.params
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.6), sharex=True)
    panels = [
        (state.vx, r"$v_x$"),
        (state.vy, r"$v_y$"),
        (state.density, r"$\rho$"),
    ]
    for ax, (values, label) in zip(axes, panels, strict=True):
        ax.plot(state.x, values, color="k", lw=1.5)
        ax.axvline(state.x_shock, color="tab:red", ls="--", lw=1, label="shock")
        ax.axvline(state.x_sonic, color="tab:blue", ls=":", lw=1, label="sonic point")
        ax.set_xlabel("$x$")
        ax.set_ylabel(label)
        ax.set_xlim(0, p.lx)
        ax.grid(alpha=0.3)
    axes[0].axhline(p.cs, color="0.5", lw=1, label="$c_s$")
    axes[0].legend(frameon=False, fontsize=8)
    fig.suptitle(
        rf"$L_x={p.lx:g}$, $c_s={p.cs:g}$, $\Phi_0={p.phi0:g}$, $q={p.q:g}$"
        rf"   →   Mach {state.mach:.3f}, $T_x={state.crossing_time:.3f}$"
    )
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_density(snapshot: Snapshot, path: Path, vmin: float | None = None, vmax: float | None = None) -> None:
    """Density map of one snapshot."""
    fig, ax = _density_axes(snapshot)
    mesh = ax.pcolormesh(snapshot.x, snapshot.y, snapshot.rho, vmin=vmin, vmax=vmax, cmap=DENSITY_CMAP, shading="auto")
    fig.colorbar(mesh, ax=ax, label=r"$\rho$")
    ax.set_title(f"t = {snapshot.time:.2f}")
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def make_movie(output: PlutoOutput, path: Path, fps: int = 10, every: int = 1) -> Path:
    """Animate the density. Writes MP4 when ffmpeg is installed, otherwise a GIF.

    Returns:
        The path actually written (the suffix may change to .gif).
    """
    first = output[0]
    vmin, vmax = 0.0, 1.2 * float(first.rho.max())
    fig, ax = _density_axes(first)
    mesh = ax.pcolormesh(first.x, first.y, first.rho, vmin=vmin, vmax=vmax, cmap=DENSITY_CMAP, shading="auto")
    fig.colorbar(mesh, ax=ax, label=r"$\rho$")
    title = ax.set_title("")

    indices = range(0, len(output), every)

    def update(i):
        snap = output[i]
        mesh.set_array(snap.rho.ravel())
        title.set_text(f"t = {snap.time:.2f}")
        return mesh, title

    anim = animation.FuncAnimation(fig, update, frames=indices, blit=False)
    if shutil.which("ffmpeg"):
        path = path.with_suffix(".mp4")
        anim.save(path, writer=animation.FFMpegWriter(fps=fps), dpi=120)
    else:
        path = path.with_suffix(".gif")
        anim.save(path, writer=animation.PillowWriter(fps=fps), dpi=80)
    plt.close(fig)
    return path


def plot_mode_evolution(
    evolution: ModeEvolution,
    path: Path,
    modes: tuple[int, ...] = (1, 2, 3, 4),
    fit_window: tuple[float, float] | None = None,
) -> None:
    """ln|A_k| against time for selected modes, optionally with exponential fits."""
    fig, ax = plt.subplots(figsize=(6, 4))
    log_amplitudes = evolution.log_amplitudes()
    for k in modes:
        (line,) = ax.plot(evolution.times, log_amplitudes[:, k - 1], label=f"k = {k}")
        if fit_window is None:
            continue
        rate = evolution.growth_rate(k, *fit_window)
        use = (evolution.times >= fit_window[0]) & (evolution.times <= fit_window[1])
        use &= np.isfinite(log_amplitudes[:, k - 1])
        offset = np.mean(log_amplitudes[use, k - 1] - rate * evolution.times[use])
        t = np.array(fit_window)
        ax.plot(t, offset + rate * t, ls="--", color=line.get_color(), label=rf"  $\omega_{k}$ = {rate:.3f}")
    if fit_window is not None:
        ax.axvspan(*fit_window, color="0.9", zorder=0)
    ax.set_xlabel("time")
    ax.set_ylabel(r"$\ln |A_k|$")
    ax.set_title("Shock-front Fourier modes")
    ax.legend(frameon=False, fontsize=8)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_density_grid(
    snapshots: dict[tuple[float, float], Snapshot],
    row_name: str,
    col_name: str,
    path: Path,
) -> None:
    """Grid of density maps for a two-parameter sweep (like the paper's Fig. 4).

    Args:
        snapshots: Mapping (row value, column value) -> snapshot; missing runs stay blank.
        row_name, col_name: Parameter names, used for the axis labels.
    """
    rows = sorted({r for r, _ in snapshots}, reverse=True)
    cols = sorted({c for _, c in snapshots})
    vmax = max(float(s.rho.max()) for s in snapshots.values())
    fig, axes = plt.subplots(
        len(rows), len(cols), figsize=(2.2 * len(cols) + 1.5, 2.6 * len(rows)), sharex=True, sharey=True, squeeze=False
    )
    mesh = None
    for (i, r), (j, c) in ((ij, cj) for ij in enumerate(rows) for cj in enumerate(cols)):
        ax = axes[i, j]
        snap = snapshots.get((r, c))
        if snap is not None:
            mesh = ax.pcolormesh(snap.x, snap.y, snap.rho, vmin=0, vmax=vmax, cmap=DENSITY_CMAP, shading="auto")
        else:
            ax.set_facecolor("0.85")
        if i == 0:
            ax.set_title(f"{col_name} = {c:g}", fontsize=10)
        if j == 0:
            ax.set_ylabel(f"{row_name} = {r:g}\n$y$", fontsize=10)
        if i == len(rows) - 1:
            ax.set_xlabel("$x$")
    if mesh is not None:
        fig.colorbar(mesh, ax=axes.ravel().tolist(), label=r"$\rho$")
    time = next(iter(snapshots.values())).time
    fig.suptitle(f"t ≈ {time:.1f}")
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def _density_axes(snapshot: Snapshot):
    lx, ly = snapshot.x[-1] + snapshot.x[0], snapshot.y[-1] + snapshot.y[0]
    fig, ax = plt.subplots(figsize=(1.5 + 4.0 * lx / ly, 4.5))
    ax.set_aspect("equal")
    ax.set_xlabel("$x$")
    ax.set_ylabel("$y$")
    return fig, ax
