"""Set up, build and run PLUTO simulations."""

from __future__ import annotations

import json
import logging
import os
import shutil
import subprocess
from dataclasses import asdict
from importlib import resources
from pathlib import Path

import numpy as np

from . import pluto_io
from .config import SimulationConfig
from .noise import band_limited_noise
from .steady_state import SteadyState, solve_steady_state

log = logging.getLogger(__name__)

SETUP_FILES = ("definitions.h", "init.c", "makefile")
STEADY_STATE_FILE = "steady_state.npz"
CONFIG_RECORD = "simulation.json"
COMPLETED_MARKER = "completed"


# -- Building -------------------------------------------------------------------


def build_pluto(
    build_dir: Path,
    pluto_dir: Path | None = None,
    arch: str = "Linux.mpicc.defs",
    jobs: int = 4,
) -> Path:
    """Compile PLUTO with the wiggle setup and return the path of the executable.

    The setup only uses runtime parameters, so one executable serves every run.

    Args:
        build_dir: Directory where PLUTO is compiled (created if needed).
        pluto_dir: PLUTO source tree; defaults to the PLUTO_DIR environment variable.
        arch: Config file from $PLUTO_DIR/Config, e.g. Linux.gcc.defs for a serial build.
        jobs: Parallel make jobs.
    """
    pluto_dir = Path(pluto_dir or os.environ.get("PLUTO_DIR", ""))
    if not (pluto_dir / "Src" / "pluto.h").is_file():
        raise FileNotFoundError(f"PLUTO source not found in {str(pluto_dir)!r}; set PLUTO_DIR or pass --pluto-dir")

    build_dir.mkdir(parents=True, exist_ok=True)
    setup = resources.files("wiggle") / "pluto_setup"
    for name in SETUP_FILES:
        (build_dir / name).write_bytes((setup / name).read_bytes())

    env = {**os.environ, "PLUTO_DIR": str(pluto_dir.resolve())}
    result = subprocess.run(["make", f"-j{jobs}", f"ARCH={arch}"], cwd=build_dir, env=env)
    if result.returncode != 0:
        hint = " (no MPI? try --arch Linux.gcc.defs)" if "mpicc" in arch else ""
        raise RuntimeError(f"compiling PLUTO failed; see the make output above{hint}")
    executable = build_dir / "pluto"
    log.info("built %s", executable)
    return executable


# -- Preparing a run --------------------------------------------------------------


def prepare_run(sim: SimulationConfig, run_dir: Path, force: bool = False) -> SteadyState:
    """Write all input files PLUTO needs for one simulation into ``run_dir``.

    This solves for the steady-state shock, adds the density noise, and writes
    the input grid and fields, ``pluto.ini`` and an empty ``output/`` directory.
    An existing steady state with the same parameters is reused unless ``force``.
    """
    from .plotting import plot_steady_state  # matplotlib is only needed here

    run_dir.mkdir(parents=True, exist_ok=True)
    (run_dir / "output").mkdir(exist_ok=True)

    steady = _load_or_solve_steady_state(sim, run_dir / STEADY_STATE_FILE, force)
    plot_steady_state(steady, run_dir / "steady_state.png")

    # Input grid identical to the PLUTO grid: no interpolation error at t = 0.
    x_edges = pluto_io.cell_edges(sim.nx, sim.params.lx)
    y_edges = pluto_io.cell_edges(sim.grid.ny, sim.grid.ly)
    x = 0.5 * (x_edges[:-1] + x_edges[1:])
    vx, vy = steady.velocity(x)

    rng = np.random.default_rng(sim.noise.seed)
    noise = band_limited_noise(sim.grid.ny, sim.nx, sim.noise.sigma, sim.noise.n_max, rng)
    rho = (1.0 / vx)[np.newaxis, :] * (1.0 + noise)

    shape = (sim.grid.ny, sim.nx)
    pluto_io.write_input_grid(run_dir / pluto_io.INPUT_GRID, x_edges, y_edges)
    pluto_io.write_input_field(run_dir / pluto_io.INPUT_FIELDS["rho"], rho)
    pluto_io.write_input_field(run_dir / pluto_io.INPUT_FIELDS["vx1"], np.broadcast_to(vx, shape))
    pluto_io.write_input_field(run_dir / pluto_io.INPUT_FIELDS["vx2"], np.broadcast_to(vy, shape))

    # Inflow state: the unperturbed flow just upstream of x = 0 (periodic image of x = lx).
    vx_in, vy_in = steady.velocity(np.array([-0.5 * sim.params.lx / sim.nx]))
    inflow = sim.boundary == "inflow-outflow"
    pluto_io.write_pluto_ini(
        run_dir / "pluto.ini",
        nx=sim.nx,
        ny=sim.grid.ny,
        lx=sim.params.lx,
        ly=sim.grid.ly,
        cfl=sim.time.cfl,
        t_stop=sim.time.t_stop,
        dt_output=sim.time.dt_output,
        riemann_solver=sim.pluto.riemann_solver,
        log_interval=sim.pluto.log_interval,
        x1_beg="userdef" if inflow else "periodic",
        x1_end="outflow" if inflow else "periodic",
        cs=sim.params.cs,
        phi0=sim.params.phi0,
        fx=sim.params.fx,
        fy=sim.params.fy,
        omega=sim.params.omega,
        q=sim.params.q,
        vx_inflow=float(vx_in[0]),
        vy_inflow=float(vy_in[0]),
    )
    (run_dir / CONFIG_RECORD).write_text(json.dumps(asdict(sim), indent=2) + "\n")
    log.info("prepared %s (M = %.3f, T_x = %.3f)", run_dir, steady.mach, steady.crossing_time)
    return steady


def _load_or_solve_steady_state(sim: SimulationConfig, path: Path, force: bool) -> SteadyState:
    if path.exists() and not force:
        cached = SteadyState.load(path)
        if cached.params == sim.params:
            return cached
    steady = solve_steady_state(sim.params)
    steady.save(path)
    return steady


# -- Running ----------------------------------------------------------------------


def run_pluto(run_dir: Path, executable: Path, n_procs: int = 1, mpirun: str = "mpirun") -> None:
    """Run PLUTO in ``run_dir``; its terminal output goes to ``pluto.log``."""
    if not (run_dir / "pluto.ini").exists():
        raise FileNotFoundError(f"{run_dir} is not prepared (no pluto.ini); run `wiggle prepare` first")
    executable = Path(executable).resolve()
    if not executable.is_file():
        raise FileNotFoundError(f"PLUTO executable {executable} not found; run `wiggle build` first")

    command = [str(executable)]
    if n_procs > 1:
        if shutil.which(mpirun) is None:
            raise FileNotFoundError(f"{mpirun!r} not found; install MPI or use --np 1")
        command = [mpirun, "-n", str(n_procs), *command]  # -n works for mpirun, mpiexec and srun

    log.info("running %s in %s", " ".join(command), run_dir)
    marker = run_dir / COMPLETED_MARKER
    marker.unlink(missing_ok=True)
    with (run_dir / "pluto.log").open("w") as logfile:
        result = subprocess.run(command, cwd=run_dir, stdout=logfile, stderr=subprocess.STDOUT)
    if result.returncode != 0:
        raise RuntimeError(f"PLUTO failed in {run_dir} (exit code {result.returncode}); see {run_dir / 'pluto.log'}")
    marker.touch()


def is_completed(run_dir: Path) -> bool:
    """True if PLUTO has run to the end in ``run_dir``."""
    return (run_dir / COMPLETED_MARKER).exists()
