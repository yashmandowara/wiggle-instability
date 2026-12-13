# Running the simulations, step by step

This guide takes you from a fresh machine to finished, analysed simulations.
Commands are for Linux/macOS with a bash shell. Lines starting with `$` are typed in a terminal.
Leave out the `$`.

---

## Step 1: Check the requirements

You need:

| What | Why | Check with |
|---|---|---|
| Python ≥ 3.11 | runs the setup and analysis | `python3 --version` |
| A C compiler (gcc) and `make` | compiles PLUTO | `gcc --version`, `make --version` |
| MPI (Open MPI or MPICH) | runs PLUTO on several cores; optional for small tests | `mpicc --version` |
| ffmpeg | optional: MP4 movies (without it you get GIFs) | `ffmpeg -version` |

On Ubuntu/Debian, everything can be installed with:

```bash
$ sudo apt install python3 python3-venv build-essential openmpi-bin libopenmpi-dev ffmpeg
```

On a cluster, load the matching modules instead, for example `module load gcc openmpi python`.

---

## Step 2: Download PLUTO

1. Download the latest PLUTO release from <https://plutocode.ph.unito.it/download.html>.
   This repository was tested with **PLUTO 4.4-patch4**. Any PLUTO 4.4 release works.
2. Unpack it, for example into your home directory:

   ```bash
   $ tar xzf pluto-4.4-patch4.tgz -C $HOME      # the file name depends on the version
   ```

3. Tell your shell where PLUTO lives. Add this line to `~/.bashrc` so it is set in every new terminal:

   ```bash
   $ export PLUTO_DIR=$HOME/PLUTO
   ```

   Check it with `ls $PLUTO_DIR/Src/pluto.h`. This should print the path to `pluto.h`, not an error.

You do **not** need to run PLUTO's own `setup.py`. This repository provides the problem files
(`definitions.h`, `init.c`, `makefile`) ready to compile.

---

## Step 3: Install this repository

```bash
$ git clone <repository-url> wiggle-instability
$ cd wiggle-instability
$ python3 -m venv .venv               # a private Python environment for this project
$ source .venv/bin/activate           # repeat this line in every new terminal
$ pip install -e ".[dev]"
```

Check that the installation works:

```bash
$ wiggle --help
$ pytest -m "not slow"                # fast tests, a few seconds
$ pytest                              # all tests, incl. paper Mach numbers (~2 min)
```

---

## Step 4: Compile PLUTO

```bash
$ wiggle build
```

This copies the problem files into `build/` and compiles them there with MPI (`mpicc`).
The result is `build/pluto`. You only need to do this once. The physical parameters are read
when PLUTO starts, so the same executable runs every simulation.

* **No MPI?** Build a serial executable instead: `wiggle build --arch Linux.gcc.defs`.
* **On macOS,** use `--arch Darwin.mpicc.defs` or `Darwin.gcc.defs`.
* **On a cluster,** pick the matching file in `$PLUTO_DIR/Config/`.

---

## Step 5: Do a quick test run (≈ 1 minute)

```bash
$ wiggle run configs/quick_test.toml
```

This runs Simulation A at one tenth of the paper's resolution up to t = 5. It produces the folder
`runs_test/L1_cs0.7_phi0.25/` with:

| File | Content |
|---|---|
| `steady_state.png` | the steady-state shock used as initial condition |
| `pluto.ini`, `grid0.out`, `rho0.dbl`, `vx10.dbl`, `vx20.dbl` | PLUTO input files |
| `simulation.json` | the full configuration of this run |
| `output/` | PLUTO output: one `rho/vx1/vx2.NNNN.dbl` file per output time |
| `pluto.log` | PLUTO's terminal output |

If this works, your setup is complete.

---

## Step 6: Run the paper's simulations

Each file in `configs/` describes one simulation or one set of simulations from the paper:

| Config | Paper | Runs |
|---|---|---|
| `simulation_A.toml` | Table 2, Simulation A (c_s = 0.7, Φ₀ = 0.25) | 1 |
| `simulation_B.toml` | Table 2, Simulation B (c_s = 0.3, Φ₀ = 0.025) | 1 |
| `simulation_C.toml` | Table 2, Simulation C (c_s = 0.3, Φ₀ = 0.25) | 1 |
| `table3_set1.toml` | Table 3, first set: c_s × Φ₀ scan | 30 |
| `table3_set2.toml` | Table 3, second set: shear q × box size L_x | 9 |
| `table3_set3.toml` | Table 3, third set: box size L_x scan | 9 |

All use the paper's settings: Δx = Δy = 1.25 × 10⁻³, L_y = 2, t_f = 30, CFL 0.4, Roe solver, and output every 0.2 time units.

Run one, using 8 MPI processes:

```bash
$ wiggle run configs/simulation_A.toml --np 8
```

How long a run takes: Simulation A has 800 × 1600 cells and needs about 10 core-hours
(1–2 hours on 8 cores), depending on the machine. Bigger L_x takes proportionally longer.

Useful options:

* `--skip-existing` skips runs that already have output, so an interrupted sweep can be restarted.
* `--mpirun srun` uses Slurm's launcher instead of `mpirun`.

Some parameter combinations have **no steady shock**, for example c_s = 0.6 with Φ₀ = 0.025. These
are the empty entries in the paper's Table 3. They are reported and skipped.

### Running on a cluster with Slurm

Save this as `job.sh` and submit it with `sbatch job.sh`:

```bash
#!/bin/bash
#SBATCH --job-name=wiggle-A
#SBATCH --ntasks=32
#SBATCH --time=12:00:00

module load gcc openmpi python          # adapt to your cluster
source .venv/bin/activate
export PLUTO_DIR=$HOME/PLUTO

wiggle run configs/simulation_A.toml --np $SLURM_NTASKS --mpirun srun
```

To spread a large sweep over several jobs, make one config file per job. For example, copy
`table3_set1.toml` and keep only one value of `cs` in each copy.

### Inflow–outflow (DK) boundary conditions

Copy a config and change one line:

```toml
boundary = "inflow-outflow"
```

The run folder gets the suffix `_io`. Gas enters at x = 0 with the unperturbed steady-state velocity
and leaves freely at x = L_x. You do **not** need a periodic run first.

---

## Step 7: Analyse the results

All commands take the folder of a run, for example `runs/L1_cs0.7_phi0.25`.

**Growth of the shock-front wiggles** (paper Sect. 3.2):

```bash
$ wiggle analyze runs/L1_cs0.7_phi0.25 --fit 10 20
```

This writes `analysis/modes.csv` with the Fourier amplitudes |A_k|(t) of the shock front,
and `analysis/modes.png` with ln|A_k| against time. With `--fit T_START T_END`, it also prints the
exponential growth rate of each mode in that time window. Choose the window from the plot: it should be
where ln|A_k| rises in a straight line. Amplitudes below about one grid cell (ln|A_k| below ln Δx ≈ −6.7 at the paper's
resolution) are noise, so start the window after the curve has risen above that level.

**Pictures and movies:**

```bash
$ wiggle snapshot runs/L1_cs0.7_phi0.25 --index 100      # density at output 100 (t ≈ 20)
$ wiggle movie runs/L1_cs0.7_phi0.25                     # density.mp4 (or .gif)
$ wiggle montage configs/table3_set1.toml --index 100    # grid of all runs, like the paper's Fig. 5
```

**Steady states only** (no PLUTO needed): this prints the Mach numbers and crossing times of a whole
config, like Table 3, and saves the profiles:

```bash
$ wiggle steady-state configs/table3_set1.toml
```

**From Python,** for your own plots:

```python
from wiggle.pluto_io import PlutoOutput
from wiggle.analysis import shock_front

out = PlutoOutput("runs/L1_cs0.7_phi0.25/output")
snap = out[100]                 # snap.time, snap.x, snap.y, snap.rho, snap.vx, snap.vy
front = shock_front(snap)       # shock position x_sh(y)
```

---

## Step 8: Run your own parameters

Copy a config and edit it. Every key in `[physics]` can be one value or a list, and lists are combined
into a sweep:

```toml
output_root = "runs"
boundary = "periodic"

[physics]
lx = 1.0          # arm spacing L_x
cs = [0.4, 0.5]   # sound speed
phi0 = 0.2        # spiral potential strength
q = 0.0           # shear: 0, 1 (flat rotation curve), 1.5 (Keplerian)
omega = 1.0       # optional, default 1
fy = 1.0          # optional, default 1

[grid]
cells_per_length = 800   # resolution: nx = 800 * lx
ny = 1600
ly = 2.0

[time]
t_stop = 30.0
dt_output = 0.2
cfl = 0.4

[noise]
sigma = 0.01
n_max = 30
seed = 2022              # leave out for different noise every time
```

Before spending compute time, check that a steady state exists: `wiggle steady-state my_config.toml`.

---

## Troubleshooting

| Problem | Fix |
|---|---|
| `PLUTO source not found` / `PLUTO_DIR is not set` | `export PLUTO_DIR=/path/to/PLUTO` (Step 2) |
| `mpicc: command not found` during `wiggle build` | install MPI or build serially with `--arch Linux.gcc.defs` |
| `'mpirun' not found` | install MPI, use `--mpirun srun`, or run serially with `--np 1` |
| `no shocked steady state` | these parameters have no shock solution; see Table 3 of the paper |
| PLUTO stops early | read `pluto.log` in the run folder. For MPI runs, also read `output/pluto.0.log` |
| You changed `init.c` or `definitions.h` | run `wiggle build` again |
