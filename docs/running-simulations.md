# Running the simulations, step by step

This guide takes you from a fresh machine to finished, analysed simulations.
Commands are for Linux or macOS. Type each line after the `$` into a terminal, without the `$`.

---

## Step 1: Install the requirements

| What | Needed for | Check with |
|---|---|---|
| Python 3.11 or newer | everything except PLUTO itself | `python3 --version` |
| gcc and make | compiling PLUTO | `gcc --version` |
| MPI (Open MPI or MPICH) | running on several cores (optional for the quick test) | `mpicc --version` |
| ffmpeg | MP4 movies (optional; without it you get GIFs) | `ffmpeg -version` |

On Ubuntu or Debian, install them all at once:

```bash
$ sudo apt install python3 python3-venv build-essential openmpi-bin libopenmpi-dev ffmpeg
```

On a cluster, load modules instead, for example `module load gcc openmpi python`.

---

## Step 2: Download PLUTO

1. Download PLUTO 4.4 from <https://plutocode.ph.unito.it/download.html>.
   This code was tested with PLUTO 4.4-patch4 and should work with any 4.4 release.
2. Unpack it into your home folder. The file name depends on the version you downloaded:

   ```bash
   $ tar xzf pluto-4.4-patch4.tgz -C $HOME
   ```

3. Tell your shell where PLUTO is. Use the name of the folder that was created, usually `PLUTO`:

   ```bash
   $ echo 'export PLUTO_DIR=$HOME/PLUTO' >> ~/.bashrc
   $ source ~/.bashrc
   $ ls $PLUTO_DIR/Src/pluto.h          # should print the file name, not an error
   ```

You don't need to run PLUTO's own `setup.py`.

---

## Step 3: Install this code

```bash
$ git clone https://github.com/yashmandowara/wiggle-instability.git
$ cd wiggle-instability
$ python3 -m venv .venv
$ source .venv/bin/activate
$ pip install -e ".[dev]"
```

`.venv` is a private Python environment for this project. Run `source .venv/bin/activate` again in every new terminal.

Check the installation:

```bash
$ wiggle --help
$ pytest -m "not slow"        # quick tests, a few seconds
```

Run all commands from now on from the `wiggle-instability` folder.

---

## Step 4: Compile PLUTO

```bash
$ wiggle build
```

This compiles PLUTO with MPI into `build/pluto`. You only need to do it once, because every simulation
uses the same executable and reads its parameters when it starts.

* **No MPI:** run `wiggle build --arch Linux.gcc.defs` instead.
* **macOS:** use `--arch Darwin.mpicc.defs`, or `--arch Darwin.gcc.defs` without MPI.

The PLUTO problem files are in `src/wiggle/pluto_setup/` (`definitions.h`, `init.c`, `makefile`).
If you edit them, run `wiggle build` again.

---

## Step 5: Do a quick test run (about 1 minute)

```bash
$ wiggle run configs/quick_test.toml
```

This runs Simulation A at one tenth of the paper's resolution, up to t = 5. Afterwards the folder
`runs_test/L1_cs0.7_phi0.25/` contains:

* `steady_state.png`: the steady-state shock used as the initial condition
* `output/`: the PLUTO snapshots (`rho.0000.dbl`, `vx1.0000.dbl`, …)
* `pluto.log`: PLUTO's messages
* PLUTO's input files (`pluto.ini`, `grid0.out`, `rho0.dbl`, `vx10.dbl`, `vx20.dbl`),
  the steady state (`steady_state.npz`) and the run's settings (`simulation.json`)

If this worked, everything is set up.

---

## Step 6: Run the paper's simulations

Each file in `configs/` is one simulation, or one set of simulations, from the paper:

| Config file | Paper | Number of runs |
|---|---|---|
| `simulation_A.toml` | Simulation A: c_s = 0.7, Φ₀ = 0.25 | 1 |
| `simulation_B.toml` | Simulation B: c_s = 0.3, Φ₀ = 0.025 | 1 |
| `simulation_C.toml` | Simulation C: c_s = 0.3, Φ₀ = 0.25 | 1 |
| `table3_set1.toml` | Table 3, first set: 5 sound speeds × 6 potential strengths | 30 |
| `table3_set2.toml` | Table 3, second set: 3 shear values × 3 box sizes | 9 |
| `table3_set3.toml` | Table 3, third set: 9 box sizes | 9 |

They all use the paper's resolution and settings, and run to t = 30 with an output every 0.2.

To run Simulation A on 8 cores:

```bash
$ wiggle run configs/simulation_A.toml --np 8
```

The results go to `runs/L1_cs0.7_phi0.25/`. Each folder name lists the run's parameters.
Simulation A takes roughly 10 core-hours, so 1–2 hours on 8 cores. Larger boxes take proportionally longer.

Good to know:

* Some parameter sets have no steady shock, for example c_s = 0.6 with Φ₀ = 0.025. These are the empty entries in Table 3.
  They are reported and skipped.
* If a sweep is interrupted, run the same command again with `--skip-existing`. Runs that finished are skipped,
  and a run that was cut off starts again from the beginning.

### On a cluster (Slurm)

First run `wiggle build` once on the login node. Then save this as `job.sh` and submit it with `sbatch job.sh`:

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

A config with many runs executes them one after another. To run them in parallel as separate jobs, split the config:
for example, copy `table3_set1.toml` five times and keep a single `cs` value in each copy.

### Inflow–outflow boundaries

The paper also runs simulations where gas flows in at x = 0 and out at x = L_x, instead of periodic boundaries.
For these, copy a config file and change its `boundary` line to:

```toml
boundary = "inflow-outflow"
```

The results go to a folder ending in `_io`, so they don't overwrite the periodic runs.

---

## Step 7: Look at the results

Replace `runs/L1_cs0.7_phi0.25` with the folder of your run.

**Growth of the wiggles:**

```bash
$ wiggle analyze runs/L1_cs0.7_phi0.25
```

This measures the shape of the shock front in every snapshot and splits it into Fourier modes. It writes
`analysis/modes.csv` (the amplitude of modes 1–10 at each time) and `analysis/modes.png`
(ln|A_k| against time for modes 1–4) inside the run folder.

To measure growth rates, look at `modes.png`, find the time range where the curves rise in a straight line, and
pass it with `--fit`:

```bash
$ wiggle analyze runs/L1_cs0.7_phi0.25 --fit 10 20
```

This prints the growth rate of each plotted mode and draws the fitted lines on `modes.png`.
Use `--modes 1 2` to choose which modes are plotted and fitted.

**Pictures:**

```bash
$ wiggle snapshot runs/L1_cs0.7_phi0.25 --index 100    # density at output 100 (t = 20): density_0100.png
$ wiggle movie runs/L1_cs0.7_phi0.25                   # density movie: density.mp4 (or density.gif)
$ wiggle montage configs/table3_set1.toml --index 100  # all runs of a set side by side, like Fig. 5 of the paper
```

`snapshot` and `movie` save into the run folder, and `montage` saves into `runs/`.

**Steady states only** (quick, no PLUTO needed):

```bash
$ wiggle steady-state configs/table3_set1.toml
```

This prints the shock position, Mach number and crossing time of every run in a config, as in Table 3,
and saves a plot of each profile in `steady_states/`.

**Your own plots in Python:**

```python
from wiggle.pluto_io import PlutoOutput
from wiggle.analysis import shock_front

out = PlutoOutput("runs/L1_cs0.7_phi0.25/output")
snap = out[100]               # snap.time, snap.x, snap.y, snap.rho, snap.vx, snap.vy
front = shock_front(snap)     # x position of the shock at every y
```

---

## Step 8: Use your own parameters

Write a new config file, for example `configs/my_runs.toml`. This one runs two simulations, with c_s = 0.4 and c_s = 0.5:

```toml
[physics]
lx = 1.0           # distance between spiral arms, L_x
cs = [0.4, 0.5]    # sound speed: a list means one run per value
phi0 = 0.2         # strength of the spiral potential
q = 0.0            # shear: 0 (none), 1 (flat rotation curve), 1.5 (Keplerian)
```

When a config has lists for several parameters, it runs every combination.
Everything left out takes the paper's value. To change those values too, add any of these sections:

```toml
output_root = "runs"           # where the run folders go
boundary = "periodic"          # or "inflow-outflow"

[grid]
cells_per_length = 800         # resolution: nx = cells_per_length * lx
ny = 1600
ly = 2.0

[time]
t_stop = 30.0
dt_output = 0.2                # time between snapshots
cfl = 0.4

[noise]
sigma = 0.01                   # strength of the initial density noise
n_max = 30                     # largest wavenumber in the noise
seed = 2022                    # leave out to get different noise each time

[pluto]
riemann_solver = "roe"
```

`output_root` and `boundary` must come before the first `[section]` line.
Before running, check that your parameters have a steady shock: `wiggle steady-state configs/my_runs.toml`.

---

## Troubleshooting

| Problem | Fix |
|---|---|
| `PLUTO source not found` | Set `PLUTO_DIR` (Step 2), or pass `--pluto-dir` to `wiggle build`. |
| `mpicc: No such file or directory` while building | Install MPI, or build without it: `wiggle build --arch Linux.gcc.defs`. |
| `'mpirun' not found` | Install MPI, run on one core (leave out `--np`), or use `--mpirun srun` on a Slurm cluster. |
| `PLUTO executable ... not found` | Run `wiggle build` first, from the `wiggle-instability` folder. |
| `no shocked steady state` | These parameters have no shock solution, so the run is skipped. |
| `mode ... is resolved in fewer than two outputs` | The wiggles are still too small to measure in that time range. Pick a later range from `modes.png`. |
| `unknown key(s) ... in [physics]` | A typo in the config file. The message lists the allowed names. |
| `PLUTO failed in ...` | Read `pluto.log` in the run folder. For MPI runs, also read `output/pluto.0.log`. |
