"""Command-line interface: ``wiggle <command> ...``. Run ``wiggle -h`` for help."""

from __future__ import annotations

import argparse
import json
import logging
import sys
from pathlib import Path

from .config import SimulationConfig, load_config
from .steady_state import ShockNotFoundError

log = logging.getLogger("wiggle")


def main(argv: list[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.WARNING, format="%(message)s")
    log.setLevel(logging.WARNING if args.quiet else logging.INFO)
    try:
        return args.handler(args) or 0
    except (FileNotFoundError, ValueError, RuntimeError) as err:
        log.error("error: %s", err)
        return 1


# -- commands --------------------------------------------------------------------


def cmd_steady_state(args) -> int:
    from .plotting import plot_steady_state
    from .steady_state import solve_steady_state

    _, sims = load_config(args.config)
    args.out.mkdir(parents=True, exist_ok=True)
    print(f"{'run':<28} {'x_sonic':>8} {'x_shock':>8} {'Mach':>7} {'Mach_tot':>8} {'T_x':>7}")
    for sim in _unique_physics(sims):
        try:
            state = solve_steady_state(sim.params)
        except ShockNotFoundError:
            print(f"{sim.params.label:<28}   no shocked steady state")
            continue
        plot_steady_state(state, args.out / f"{sim.params.label}.png")
        print(
            f"{sim.params.label:<28} {state.x_sonic:8.4f} {state.x_shock:8.4f} "
            f"{state.mach:7.3f} {state.mach_total:8.3f} {state.crossing_time:7.3f}"
        )
    print(f"profiles saved in {args.out}/")
    return 0


def cmd_build(args) -> int:
    from .runner import build_pluto

    exe = build_pluto(args.build_dir, args.pluto_dir, args.arch, args.jobs)
    print(f"PLUTO executable: {exe}")
    return 0


def cmd_prepare(args) -> int:
    from .runner import prepare_run

    root, sims = load_config(args.config)
    failed = 0
    for sim in sims:
        try:
            prepare_run(sim, root / sim.name, force=args.force)
        except ShockNotFoundError as err:
            log.warning("skipping %s: %s", sim.name, err)
            failed += 1
    return 1 if failed == len(sims) else 0


def cmd_run(args) -> int:
    from .runner import is_completed, prepare_run, run_pluto

    root, sims = load_config(args.config)
    for sim in sims:
        run_dir = root / sim.name
        if args.skip_existing and is_completed(run_dir):
            log.info("skipping %s: already completed", sim.name)
            continue
        try:
            if not (run_dir / "pluto.ini").exists():
                prepare_run(sim, run_dir)
        except ShockNotFoundError as err:
            log.warning("skipping %s: %s", sim.name, err)
            continue
        run_pluto(run_dir, args.executable, args.np, args.mpirun)
        log.info("finished %s", run_dir)
    return 0


def cmd_analyze(args) -> int:
    from .analysis import mode_evolution
    from .plotting import plot_mode_evolution
    from .pluto_io import PlutoOutput

    for run_dir in args.run_dirs:
        output = PlutoOutput(run_dir / "output")
        evolution = mode_evolution(output, args.n_modes, periodic=_is_periodic(run_dir))
        out_dir = run_dir / "analysis"
        out_dir.mkdir(exist_ok=True)
        evolution.save_csv(out_dir / "modes.csv")
        plot_mode_evolution(evolution, out_dir / "modes.png", tuple(args.modes), args.fit)
        print(f"{run_dir}: {len(output)} snapshots -> {out_dir}/modes.csv, modes.png")
        if args.fit:
            for k in args.modes:
                print(
                    f"  growth rate of mode {k} in t = [{args.fit[0]:g}, {args.fit[1]:g}]: "
                    f"{evolution.growth_rate(k, *args.fit):.4f}"
                )
    return 0


def cmd_movie(args) -> int:
    from .plotting import make_movie
    from .pluto_io import PlutoOutput

    for run_dir in args.run_dirs:
        path = make_movie(PlutoOutput(run_dir / "output"), run_dir / "density", args.fps, args.every)
        print(f"wrote {path}")
    return 0


def cmd_snapshot(args) -> int:
    from .plotting import plot_density
    from .pluto_io import PlutoOutput

    output = PlutoOutput(args.run_dir / "output")
    index = args.index if args.index >= 0 else len(output) + args.index
    path = args.run_dir / f"density_{index:04d}.png"
    plot_density(output[index], path)
    print(f"wrote {path}")
    return 0


def cmd_montage(args) -> int:
    from .plotting import plot_density_grid
    from .pluto_io import PlutoOutput

    root, sims = load_config(args.config)
    swept = [name for name in ("lx", "cs", "phi0", "q") if len({getattr(s.params, name) for s in sims}) > 1]
    if len(swept) > 2:
        raise ValueError(f"montage needs at most two swept parameters, config sweeps {swept}")
    if len(swept) == 2:
        row, col = swept
    elif len(swept) == 1:
        row, col = ("phi0" if swept[0] == "cs" else "cs"), swept[0]
    else:
        row, col = "cs", "phi0"

    snapshots = {}
    for sim in sims:
        out_dir = root / sim.name / "output"
        if not (out_dir / "dbl.out").exists():
            log.warning("no output for %s", sim.name)
            continue
        output = PlutoOutput(out_dir)
        index = min(args.index, len(output) - 1)
        snapshots[(getattr(sim.params, row), getattr(sim.params, col))] = output[index]
    if not snapshots:
        raise FileNotFoundError(f"no simulation output found under {root}")
    path = args.out or root / f"montage_{args.index:04d}.png"
    plot_density_grid(snapshots, row, col, path)
    print(f"wrote {path}")
    return 0


# -- helpers ---------------------------------------------------------------------


def _unique_physics(sims: list[SimulationConfig]) -> list[SimulationConfig]:
    seen, unique = set(), []
    for sim in sims:
        if sim.params not in seen:
            seen.add(sim.params)
            unique.append(sim)
    return unique


def _is_periodic(run_dir: Path) -> bool:
    record = run_dir / "simulation.json"
    if not record.exists():
        return True
    return json.loads(record.read_text()).get("boundary", "periodic") == "periodic"


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="wiggle",
        description="Set up, run and analyse PLUTO simulations of the wiggle instability "
        "(Mandowara et al. 2022, MNRAS 513, 5052).",
    )
    parser.add_argument("-q", "--quiet", action="store_true", help="only print warnings and errors")
    sub = parser.add_subparsers(required=True, metavar="command")

    p = sub.add_parser("steady-state", help="solve and plot the steady-state shocks of a config (no PLUTO needed)")
    p.add_argument("config", type=Path)
    p.add_argument("--out", type=Path, default=Path("steady_states"), help="directory for the plots")
    p.set_defaults(handler=cmd_steady_state)

    p = sub.add_parser("build", help="compile PLUTO with this setup")
    p.add_argument("--pluto-dir", type=Path, default=None, help="PLUTO source tree (default: $PLUTO_DIR)")
    p.add_argument(
        "--arch", default="Linux.mpicc.defs", help="file in $PLUTO_DIR/Config (Linux.gcc.defs = serial, no MPI)"
    )
    p.add_argument("--build-dir", type=Path, default=Path("build"))
    p.add_argument("-j", "--jobs", type=int, default=4)
    p.set_defaults(handler=cmd_build)

    p = sub.add_parser("prepare", help="write initial conditions and pluto.ini for every run in a config")
    p.add_argument("config", type=Path)
    p.add_argument("--force", action="store_true", help="recompute the steady state even if cached")
    p.set_defaults(handler=cmd_prepare)

    p = sub.add_parser("run", help="prepare (if needed) and run every simulation in a config")
    p.add_argument("config", type=Path)
    p.add_argument("--executable", type=Path, default=Path("build/pluto"))
    p.add_argument("--np", type=int, default=1, help="number of MPI processes")
    p.add_argument("--mpirun", default="mpirun", help="MPI launcher, e.g. mpirun or srun")
    p.add_argument("--skip-existing", action="store_true", help="skip runs that have already finished")
    p.set_defaults(handler=cmd_run)

    p = sub.add_parser("analyze", help="shock-front Fourier modes and growth rates")
    p.add_argument("run_dirs", type=Path, nargs="+")
    p.add_argument("--n-modes", type=int, default=10, help="number of modes saved to modes.csv")
    p.add_argument("--modes", type=int, nargs="+", default=[1, 2, 3, 4], help="modes to plot")
    p.add_argument(
        "--fit",
        type=float,
        nargs=2,
        metavar=("T_START", "T_END"),
        help="fit exponential growth rates in this time window",
    )
    p.set_defaults(handler=cmd_analyze)

    p = sub.add_parser("movie", help="density movie of a run (MP4 with ffmpeg, else GIF)")
    p.add_argument("run_dirs", type=Path, nargs="+")
    p.add_argument("--fps", type=int, default=10)
    p.add_argument("--every", type=int, default=1, help="use every N-th snapshot")
    p.set_defaults(handler=cmd_movie)

    p = sub.add_parser("snapshot", help="density map of one output")
    p.add_argument("run_dir", type=Path)
    p.add_argument("--index", type=int, default=-1, help="output number (negative counts from the end)")
    p.set_defaults(handler=cmd_snapshot)

    p = sub.add_parser("montage", help="grid of density maps across a parameter sweep")
    p.add_argument("config", type=Path)
    p.add_argument("--index", type=int, default=100, help="output number to show")
    p.add_argument("--out", type=Path, default=None)
    p.set_defaults(handler=cmd_montage)

    return parser


if __name__ == "__main__":
    sys.exit(main())
