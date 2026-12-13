# Validation

How this code was checked against the paper (Mandowara et al. 2022) and against PLUTO 4.4.
All numbers below were produced with this repository.

## Steady states: Table 3, first set

`wiggle steady-state configs/table3_set1.toml` solves all 30 steady states. The table compares the Mach numbers
with Table 3 of the paper.

The paper's caption defines M = v_x / c_s upstream of the shock. The published values of this set agree better
with the Mach number of the *total* upstream speed, √(v_x² + v_y²) / c_s, to within 1 % for every entry but one.
`wiggle` reports both. The two definitions differ most for weak potentials, where v_y upstream of the shock is
largest. All five parameter sets without a shock solution (marked – in the paper) also have none here.

The one outlier is c_s = 0.4, Φ₀ = 0.05. Here the paper lists 2.64, which does not fit its neighbours in the table
(1.68, 2.635, 3.097 along the same row). It is probably a typo for about 2.06.

| c_s | Φ₀ | Table 3: M | here: v_x/c_s | here: total speed/c_s | difference (total) |
|---|---|---|---|---|---|
| 0.3 | 0.025 | 2.01 | 1.878 | 1.989 | -1.0 % |
| 0.4 | 0.025 | 1.68 | 1.623 | 1.674 | -0.4 % |
| 0.5 | 0.025 | 1.36 | 1.340 | 1.358 | -0.1 % |
| 0.6 | 0.025 | – | no shock | no shock | match |
| 0.7 | 0.025 | – | no shock | no shock | match |
| 0.3 | 0.05 | 2.55 | 2.393 | 2.532 | -0.7 % |
| 0.4 | 0.05 | 2.64 | 1.988 | 2.058 | -22.0 % |
| 0.5 | 0.05 | 1.668 | 1.632 | 1.667 | -0.1 % |
| 0.6 | 0.05 | 1.318 | 1.309 | 1.321 | +0.2 % |
| 0.7 | 0.05 | – | no shock | no shock | match |
| 0.3 | 0.1 | 3.322 | 3.184 | 3.305 | -0.5 % |
| 0.4 | 0.1 | 2.635 | 2.563 | 2.629 | -0.2 % |
| 0.5 | 0.1 | 2.133 | 2.091 | 2.132 | -0.0 % |
| 0.6 | 0.1 | 1.731 | 1.709 | 1.734 | +0.2 % |
| 0.7 | 0.1 | 1.33 | 1.328 | 1.337 | +0.5 % |
| 0.3 | 0.15 | 3.945 | 3.846 | 3.926 | -0.5 % |
| 0.4 | 0.15 | 3.097 | 3.045 | 3.090 | -0.2 % |
| 0.5 | 0.15 | 2.504 | 2.472 | 2.503 | -0.0 % |
| 0.6 | 0.15 | 2.05 | 2.030 | 2.054 | +0.2 % |
| 0.7 | 0.15 | 1.65 | 1.643 | 1.659 | +0.5 % |
| 0.3 | 0.2 | 4.495 | 4.434 | 4.476 | -0.4 % |
| 0.4 | 0.2 | 3.504 | 3.473 | 3.496 | -0.2 % |
| 0.5 | 0.2 | 2.828 | 2.808 | 2.826 | -0.1 % |
| 0.6 | 0.2 | 2.324 | 2.311 | 2.327 | +0.1 % |
| 0.7 | 0.2 | 1.91 | 1.898 | 1.913 | +0.2 % |
| 0.3 | 0.25 | 5.001 | 4.969 | 4.983 | -0.4 % |
| 0.4 | 0.25 | 3.88 | 3.863 | 3.871 | -0.2 % |
| 0.5 | 0.25 | 3.124 | 3.115 | 3.122 | -0.1 % |
| 0.6 | 0.25 | 2.571 | 2.565 | 2.574 | +0.1 % |
| 0.7 | 0.25 | 2.13 | 2.122 | 2.132 | +0.1 % |

The other sets match as well. L_x = 0.75 (set 3) gives 2.667 (paper 2.667), and q = 1, L_x = 1 (set 2) gives 2.681
(paper 2.682). The crossing times T_x agree with Table 3 to within 0.005. These cases are covered by `pytest`.

## Growth rate: Simulation A

Simulation A was run at a quarter of the paper's resolution (200 × 400 cells, t = 0–30, serial).
The run shows the behaviour described in the paper: the shock-front wiggle is dominated by the single mode m = 1.
A fit of ln|A₁| between t = 10 and 20 (`wiggle analyze … --fit 10 20`) gives ω = 0.31. Table 3 lists ω = 0.304.

## PLUTO 4.4

* The setup compiles without warnings in `init.c` against PLUTO 4.4-patch4 (June 2026). It builds both serially
  (`Linux.gcc.defs`, gcc) and with MPI (`Linux.mpicc.defs`, MPICH).
* The density at t = 0 in PLUTO's first output equals the input written by `wiggle prepare` to 2 × 10⁻¹⁴.
* The quick test run on 1 and on 2 MPI processes gives bit-identical output.
