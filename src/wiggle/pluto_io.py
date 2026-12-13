"""Read and write PLUTO files: input grid and data, pluto.ini, and dbl output."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from string import Template

import numpy as np

# Input fields read by InitDomain() in pluto/init.c, in this order.
INPUT_FIELDS = {"rho": "rho0.dbl", "vx1": "vx10.dbl", "vx2": "vx20.dbl"}
INPUT_GRID = "grid0.out"

_PLUTO_INI = Template("""\
[Grid]

X1-grid    1    0.0    $nx    u    $lx
X2-grid    1    0.0    $ny    u    $ly
X3-grid    1    0.0    1      u    1.0

[Chombo Refinement]

Levels           4
Ref_ratio        2 2 2 2 2
Regrid_interval  2 2 2 2
Refine_thresh    0.3
Tag_buffer_size  3
Block_factor     8
Max_grid_size    64
Fill_ratio       0.75

[Time]

CFL              $cfl
CFL_max_var      1.1
tstop            $t_stop
first_dt         1.e-3

[Solver]

Solver         $riemann_solver

[Boundary]

X1-beg        $x1_beg
X1-end        $x1_end
X2-beg        periodic
X2-end        periodic
X3-beg        periodic
X3-end        periodic

[Static Grid Output]

uservar    0
output_dir ./output
dbl        $dt_output  -1   multiple_files
flt       -1.0  -1   single_file
vtk       -1.0  -1   single_file
dbl.h5    -1.0  -1
flt.h5    -1.0  -1
tab       -1.0  -1
ppm       -1.0  -1
png       -1.0  -1
log        $log_interval
analysis  -1.0  -1

[Chombo HDF5 output]

Checkpoint_interval  -1.0  0
Plot_interval         1.0  0

[Particles]

Nparticles          -1     1
particles_dbl        1.0  -1
particles_flt       -1.0  -1
particles_vtk       -1.0  -1
particles_tab       -1.0  -1

[Parameters]

CS              $cs
PHI0            $phi0
LX              $lx
FX              $fx
FY              $fy
OMEGA           $omega
Q_SHEAR         $q
VX_INFLOW       $vx_inflow
VY_INFLOW       $vy_inflow
""")


def write_pluto_ini(path: Path, **values) -> None:
    """Write pluto.ini; see the template above for the required keys."""
    formatted = {k: (repr(float(v)) if isinstance(v, (float, np.floating)) else v) for k, v in values.items()}
    path.write_text(_PLUTO_INI.substitute(formatted))


def cell_edges(n: int, length: float) -> np.ndarray:
    """Edges of a uniform grid with n cells on [0, length]."""
    return np.linspace(0.0, length, n + 1)


def write_input_grid(path: Path, x_edges: np.ndarray, y_edges: np.ndarray) -> None:
    """Write a 2D Cartesian grid file in the format read by InputDataOpen()."""
    lines = [
        "# ******************************************************",
        "# PLUTO 4.4 Grid File (written by wiggle)",
        "# DIMENSIONS:   2",
        "# GEOMETRY:   CARTESIAN",
        f"# X1: [ {x_edges[0]:.10e}  {x_edges[-1]:.10e}], {x_edges.size - 1} point(s)",
        f"# X2: [ {y_edges[0]:.10e}  {y_edges[-1]:.10e}], {y_edges.size - 1} point(s)",
        "# ******************************************************",
    ]
    for edges in (x_edges, y_edges, np.array([0.0, 1.0])):
        lines.append(str(edges.size - 1))
        cells = zip(edges[:-1], edges[1:], strict=True)
        lines += [f" {i + 1}   {lo:.10e}  {hi:.10e}" for i, (lo, hi) in enumerate(cells)]
    path.write_text("\n".join(lines) + "\n")


def write_input_field(path: Path, field: np.ndarray) -> None:
    """Write a 2D field of shape (ny, nx) as little-endian doubles, x fastest."""
    np.ascontiguousarray(field, dtype="<f8").tofile(path)


# -- Reading PLUTO output ------------------------------------------------------


@dataclass(frozen=True)
class Snapshot:
    """One PLUTO output. Fields have shape (ny, nx): index as field[j, i]."""

    index: int
    time: float
    x: np.ndarray  # cell centres along x
    y: np.ndarray  # cell centres along y
    fields: dict[str, np.ndarray]

    @property
    def rho(self) -> np.ndarray:
        return self.fields["rho"]

    @property
    def vx(self) -> np.ndarray:
        return self.fields["vx1"]

    @property
    def vy(self) -> np.ndarray:
        return self.fields["vx2"]


@dataclass(frozen=True)
class _OutputEntry:
    index: int
    time: float
    layout: str  # "single_file" or "multiple_files"
    endian: str
    variables: tuple[str, ...]


class PlutoOutput:
    """Reader for PLUTO ``dbl`` output in a directory (both file layouts).

    Example:
        >>> out = PlutoOutput("runs/L1_cs0.6_phi0.25/output")
        >>> snap = out[10]
        >>> snap.rho.shape
    """

    def __init__(self, directory: str | Path) -> None:
        self.directory = Path(directory)
        self._entries = self._read_log(self.directory / "dbl.out")
        self.x_edges, self.y_edges = self._read_grid(self.directory / "grid.out")
        self.x = 0.5 * (self.x_edges[:-1] + self.x_edges[1:])
        self.y = 0.5 * (self.y_edges[:-1] + self.y_edges[1:])

    def __len__(self) -> int:
        return len(self._entries)

    @property
    def times(self) -> np.ndarray:
        return np.array([e.time for e in self._entries])

    def __getitem__(self, index: int) -> Snapshot:
        entry = self._entries[index]
        nx, ny = self.x.size, self.y.size
        dtype = "<f8" if entry.endian == "little" else ">f8"
        fields = {}
        for k, var in enumerate(entry.variables):
            if entry.layout == "multiple_files":
                data = np.fromfile(self.directory / f"{var}.{entry.index:04d}.dbl", dtype=dtype)
            else:
                data = np.fromfile(
                    self.directory / f"data.{entry.index:04d}.dbl",
                    dtype=dtype,
                    count=nx * ny,
                    offset=k * nx * ny * 8,
                )
            fields[var] = data.reshape(ny, nx)
        return Snapshot(entry.index, entry.time, self.x, self.y, fields)

    def __iter__(self):
        return (self[i] for i in range(len(self)))

    @staticmethod
    def _read_log(path: Path) -> list[_OutputEntry]:
        entries = []
        for line in path.read_text().splitlines():
            parts = line.split()
            if len(parts) < 7:
                continue
            entries.append(
                _OutputEntry(
                    index=int(parts[0]),
                    time=float(parts[1]),
                    layout=parts[4],
                    endian=parts[5],
                    variables=tuple(parts[6:]),
                )
            )
        return entries

    @staticmethod
    def _read_grid(path: Path) -> tuple[np.ndarray, np.ndarray]:
        lines = [ln for ln in path.read_text().splitlines() if ln.strip() and not ln.startswith("#")]
        edges, pos = [], 0
        for _ in range(2):
            n = int(lines[pos])
            rows = np.array([ln.split()[1:3] for ln in lines[pos + 1 : pos + 1 + n]], dtype=float)
            edges.append(np.append(rows[:, 0], rows[-1, 1]))
            pos += n + 1
        return edges[0], edges[1]
