# Wiggle instability of galactic spiral shocks: PLUTO simulations

Code for setting up, running and analysing the 2D hydrodynamic simulations in

> Y. Mandowara, M. C. Sormani, E. Sobacchi & R. S. Klessen (2022),
> *The physical origin and the properties of arm spurs/feathers in local simulations of the wiggle instability*,
> MNRAS 513, 5052. [doi:10.1093/mnras/stac1214](https://doi.org/10.1093/mnras/stac1214)

The simulations use the [PLUTO code](https://plutocode.ph.unito.it) (version 4.4) to follow gas flowing through
a spiral arm. They start from a steady-state spiral shock and track how the shock front develops wiggles.

**New here? Follow [docs/running-simulations.md](docs/running-simulations.md),** a step-by-step guide.

## Quick start

```bash
export PLUTO_DIR=$HOME/PLUTO                  # PLUTO 4.4 source, from plutocode.ph.unito.it
git clone https://github.com/yashmandowara/wiggle-instability.git
cd wiggle-instability
python3 -m venv .venv && source .venv/bin/activate
pip install -e ".[dev]"

wiggle build                                  # compile PLUTO once (MPI); --arch Linux.gcc.defs without MPI
wiggle run configs/quick_test.toml            # 1-minute test run
wiggle run configs/simulation_A.toml --np 8   # a full simulation from the paper
wiggle analyze runs/L1_cs0.7_phi0.25 --fit 10 20
```

## How it works

1. **Steady state.** For each parameter set, `wiggle` solves the steady-state equations (paper eqs. 6–7) by shooting from the sonic
   point until both shock jump conditions are satisfied (Appendix B).
2. **Initial conditions.** It writes the steady state onto the PLUTO grid, adds the band-limited density noise of
   Appendix C, and writes `pluto.ini`.
3. **PLUTO run.** PLUTO evolves the flow (isothermal HD, Roe solver, RK2, CFL 0.4, periodic or inflow–outflow x boundaries).
   Every physical parameter is a runtime parameter, so a single compiled executable runs all simulations.
4. **Analysis.** The shock front x_sh(y) is taken where the density rises most steeply. Its Fourier amplitudes |A_k|(t) give the growth
   rates of the instability (Sect. 3.2).

## Repository layout

```
configs/                 simulation sets from the paper (TOML): simulation_A/B/C, table3_set1/2/3, quick_test
docs/                    step-by-step guide and validation notes
src/wiggle/
    pluto_setup/         PLUTO problem files: definitions.h, init.c, makefile
    params.py            physical parameters
    config.py            TOML configs and parameter sweeps
    steady_state.py      steady-state shock solver (shooting method)
    noise.py             initial density noise
    pluto_io.py          PLUTO input files, pluto.ini, and a reader for PLUTO output
    runner.py            build PLUTO, prepare and run simulations
    analysis.py          shock front, Fourier modes, growth rates
    plotting.py          figures and movies
    cli.py               the `wiggle` command
tests/                   pytest suite (includes checks against the paper's Table 3)
```

## Commands

| Command | Does |
|---|---|
| `wiggle steady-state CONFIG` | solves and plots the steady states, and prints Mach numbers (no PLUTO needed) |
| `wiggle build` | compiles PLUTO with this setup into `build/pluto` |
| `wiggle prepare CONFIG` | writes the input files for every run in a config |
| `wiggle run CONFIG [--np N]` | prepares (if needed) and runs every simulation in a config |
| `wiggle analyze RUN_DIR [--fit T0 T1]` | computes shock-front Fourier modes and growth rates |
| `wiggle snapshot RUN_DIR --index N` | plots the density map of one output |
| `wiggle movie RUN_DIR` | makes a density movie (MP4 with ffmpeg, GIF otherwise) |
| `wiggle montage CONFIG --index N` | plots a grid of density maps across a parameter sweep |

## Validation

Details are in [docs/validation.md](docs/validation.md).

* **Steady states.** All 30 steady states of the paper's first parameter set (Table 3) are reproduced to within 1 %,
  except one entry that looks like a typo in the paper. The five parameter sets that have no shock solution have none here either.
* **Growth rate.** A quarter-resolution run of Simulation A is dominated by the m = 1 mode, as in the paper. Its growth rate
  is ω ≈ 0.31, against 0.304 in Table 3.
* **PLUTO.** PLUTO 4.4 reads the initial conditions exactly (to 10⁻¹⁴), and serial and MPI runs give identical results.
* **Software tested.** PLUTO 4.4-patch4 (June 2026), compiled with gcc (serial) and MPICH (parallel), and Python 3.13.

## Changes from the original scripts

The original Python 2 scripts and PLUTO 4.3 setup were rewritten as this package. The physics and numerical settings are unchanged.
These details differ:

* **PLUTO 4.4.** `InputDataOpen()` takes an offset and a staggering flag in 4.4. Each input variable is now a separate file.
* **One executable for all runs.** The old scripts generated `init.c` for every run. Now the inflow state and the shear parameter q come from `pluto.ini`.
* **Exact input grid.** The input grid is identical to the PLUTO grid, so PLUTO reads the initial conditions without interpolation. The old input grid had one cell fewer and a half-cell offset.
* **Noise applied once.** The old shear-run driver applied the density noise twice. It is now applied once, as described in Appendix C.
* **Reproducible noise.** Noise comes from a seeded random generator. With a fixed `seed`, every run of a sweep gets the same noise realisation, as the old shear study did.
* **Mode amplitudes in length units.** |A_k| is measured in length units, so a front x_sh(y) = a·sin(2πky/L_y) has |A_k| = a. The old scripts used raw FFT values in cells. Growth rates do not depend on this normalisation.
* **No passive tracer.** The passive tracer (`NTRACER`) has been removed, because it was never used.

## Citation

If you use this code, please cite the paper above and PLUTO (Mignone et al. 2007, ApJS 170, 228).
