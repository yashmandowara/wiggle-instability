"""Simulation configuration, loaded from TOML files in ``configs/``.

Every key in ``[physics]`` may be a single value or a list; lists are
expanded into a sweep over all combinations (as in the paper's tables).
"""

from __future__ import annotations

import itertools
import tomllib
from dataclasses import dataclass, field, fields
from pathlib import Path
from typing import Any

from .params import PhysicalParams

BOUNDARIES = ("periodic", "inflow-outflow")


@dataclass(frozen=True)
class GridConfig:
    cells_per_length: int = 800  # cells per unit length along x: nx = cells_per_length * lx
    ny: int = 1600
    ly: float = 2.0


@dataclass(frozen=True)
class TimeConfig:
    t_stop: float = 30.0
    dt_output: float = 0.2
    cfl: float = 0.4


@dataclass(frozen=True)
class NoiseConfig:
    sigma: float = 0.01
    n_max: int = 30
    seed: int | None = None  # same seed -> identical noise in every run of a sweep


@dataclass(frozen=True)
class PlutoConfig:
    riemann_solver: str = "roe"
    log_interval: int = 100  # print a log line every N steps


@dataclass(frozen=True)
class SimulationConfig:
    """Everything needed to set up and run one simulation."""

    params: PhysicalParams
    boundary: str = "periodic"
    grid: GridConfig = field(default_factory=GridConfig)
    time: TimeConfig = field(default_factory=TimeConfig)
    noise: NoiseConfig = field(default_factory=NoiseConfig)
    pluto: PlutoConfig = field(default_factory=PlutoConfig)

    def __post_init__(self) -> None:
        if self.boundary not in BOUNDARIES:
            raise ValueError(f"boundary must be one of {BOUNDARIES}, got {self.boundary!r}")

    @property
    def name(self) -> str:
        suffix = "_io" if self.boundary == "inflow-outflow" else ""
        return self.params.label + suffix

    @property
    def nx(self) -> int:
        return round(self.grid.cells_per_length * self.params.lx)


def load_config(path: str | Path) -> tuple[Path, list[SimulationConfig]]:
    """Load a TOML configuration file.

    Returns:
        The output root directory and the list of simulations (one per
        combination of the ``[physics]`` values).
    """
    path = Path(path)
    with path.open("rb") as f:
        raw = tomllib.load(f)

    _check_keys(raw, {"output_root", "boundary", "physics", "grid", "time", "noise", "pluto"}, path.name)
    output_root = Path(raw.get("output_root", "runs"))
    sections = {
        "grid": _build(GridConfig, raw.get("grid", {}), "grid"),
        "time": _build(TimeConfig, raw.get("time", {}), "time"),
        "noise": _build(NoiseConfig, raw.get("noise", {}), "noise"),
        "pluto": _build(PlutoConfig, raw.get("pluto", {}), "pluto"),
    }
    boundary = raw.get("boundary", "periodic")

    physics = raw.get("physics", {})
    _check_keys(physics, {f.name for f in fields(PhysicalParams)}, "[physics]")
    keys = list(physics)
    values = [v if isinstance(v, list) else [v] for v in physics.values()]
    simulations = [
        SimulationConfig(params=PhysicalParams(**dict(zip(keys, combo, strict=True))), boundary=boundary, **sections)
        for combo in itertools.product(*values)
    ]
    return output_root, simulations


def _build(cls, values: dict[str, Any], section: str):
    _check_keys(values, {f.name for f in fields(cls)}, f"[{section}]")
    return cls(**values)


def _check_keys(values: dict[str, Any], allowed: set[str], where: str) -> None:
    unknown = set(values) - allowed
    if unknown:
        raise ValueError(f"unknown key(s) {sorted(unknown)} in {where}; allowed: {sorted(allowed)}")
