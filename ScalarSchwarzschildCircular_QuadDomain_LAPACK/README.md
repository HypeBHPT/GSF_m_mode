# ScalarSchwarzschildCircular_QuadDomain_LAPACK

Multi-domain spectral solver for the m-modes of a massless scalar field sourced by a scalar charge on a
circular orbit in Schwarzschild. The equation is solved in the frequency domain, on hyperboloidal slices,
as a 2D elliptic problem in (sigma, y), with the puncture / effective-source method. Output: the m-mode
of the field on the whole domain, the self-force modes Ft_m, Fr_m, and the energy fluxes at null infinity
and at the horizon.

This is the recommended Schwarzschild code. It is `../ScalarSchwarzschildCircular_QuadDomain` plus an
optional LAPACK band LU for the preconditioner (1.5-2x faster). For any spin, see
`../ScalarKerrCircular_QuadDomain`, which reproduces this code at a = 0.

## References

- R. Panosso Macedo, P. Bourg, A. Pound, S. D. Upton, *Multidomain spectral method for self-force
  calculations*, Phys. Rev. D 110, 084008 (2024): **the main reference for this code**.
- P. Bourg, A. Pound, S. D. Upton, R. Panosso Macedo, *Simple, efficient method of calculating the
  Detweiler-Whiting singular field to very high order*, Phys. Rev. D 110, 084007 (2024): puncture and
  effective source (the Mathematica code that generates the input data).
- R. Panosso Macedo, B. Leather, N. Warburton, B. Wardell, A. Zenginoglu, *Hyperboloidal method for
  frequency-domain self-force calculations*, Phys. Rev. D 105, 104033 (2022): the lm-mode (1D) version.
- M. Ansorg, A. Kleinwaechter, R. Meinel, arXiv:astro-ph/0301173, and M. Ansorg, Class. Quantum Grav. 24,
  S1 (2007): the spectral Newton / BiCGStab / finite-difference preconditioner strategy.

## Set-up in one paragraph

Coordinates: sigma = 2M/r (sigma = 0 is future null infinity, sigma = 1 the horizon) and y = cos^2(theta)
(y = 0 equator, y = 1 pole). Unknowns: Re and Im of the rescaled field (`nFields = 2`). Four domains:
D0 (`Dom_scri`, contains null infinity), D1 (`Dom_bulk`), D2 (`Dom_ptcl`, worldtube around the particle,
where the effective source lives), D3 (`Dom_hrzn`, contains the horizon). The field jumps by the puncture
across the D1-D2 interface. The linear system is solved by Newton with either a dense LU or BiCGStab
preconditioned by a sixth-order finite-difference operator. For m != 0 the field vanishes at the pole
y = 1 (imposed there); for m = 0 a special condition at null infinity removes the static mode.

## Requirements

- C compiler with OpenMP (gcc or clang with libomp; Intel icc on clusters). No other library is required.
- LAPACK (optional, recommended): Apple Accelerate on the Mac, MKL / OpenBLAS / reference LAPACK elsewhere.
- Mathematica, only to generate the input data (puncture and effective source), see below.

## Build

From this folder:

    make                 # Mac: gcc/clang + MacPorts libomp, LAPACK from Accelerate -> ./SolveODE
    make USE_LAPACK=0    # no external library (Numerical Recipes band LU)
    make -f Makefile_Cluster    # Intel icc + MKL -> ./SolvePDE
    make clean

Header dependencies are not tracked: run `make clean` after editing `header/`. Linux with gcc: start
from `Makefile_Cluster`, set `CC = gcc`, `LIBS = -fopenmp` and `LAPACK_LIBS = -lopenblas`
(or `-llapack -lblas`).

## Input data (puncture and effective source)

With `TEST_Func_FLAG = 0` the code reads the Chebyshev coefficients of the puncture (on the D1-D2
interface) and of the effective source (in D2) from

    InputData/Coord2/r0_over_M_<r0>/eta_<eta>/m_<m>/nbarMax_<nbar>/N_<N_PuncSeff>/Prec<prec>/

and stops with an error if the folder or its header does not match the run. **These files are not in the
repository**: they are always computed locally, as below, and must not be committed.

Generation: `../ScalarSchwarzschildCircular_QuadDomain/ExternalCodes/PunctureParticleFrame/230517_PuncEffectiveSource.m`
(Mathematica package; it loads `philmnSing_up_to_n14.mx` from the same folder). Set at the top:
`r0`, `m`, `nbarmax` (puncture order, 2), `NN` (resolution, 100), `Prec` (4 MachinePrecision). It writes
to `../../InputData/...` relative to its own folder, i.e. into
`ScalarSchwarzschildCircular_QuadDomain/InputData`; copy that tree into this folder's `InputData/`. It uses
`NotebookDirectory[]`, so run it from the Mathematica front end; for `wolframscript -file` replace
`NotebookDirectory[]` by `DirectoryName[$InputFileName]`. About 5 min per m, almost all in the effective
source. The values in `src/parameters.c` must match: `N1_PuncSeff = N2_PuncSeff = NN = 100`,
`prec = 63.81836` (= 4 MachinePrecision), `nbar` in `main`, and the default worldtube size.

Without input data, `TEST_Func_FLAG = 1` runs a manufactured test function (exact solution known).

## Run

    ./SolveODE > log.txt

All settings are in the C sources: edit, `make`, run. Results go to `data/<SimName>/` (created
automatically, with a copy of `src/parameters.c`).

## Parameters

### Physical (`src/Solve_PDE.c`, `main`)

| variable | meaning |
|---|---|
| `r0` | orbital radius r0/M |
| `m_min`, `m_max`, `delta_m` | m-modes to solve (m >= 0); the loop over m is OpenMP-parallel, one mode per thread |
| `nbar` | puncture order (must match the input data) |
| `N` | resolution, see below |

### Numerical (`src/parameters.c`, `set_parameters`)

| variable | meaning | recommended |
|---|---|---|
| `TEST_Func_FLAG` | 0: physical problem (input data needed); 1: manufactured test function | 0 |
| `SOLVER_METHOD` | 2: BiCGStab + FD preconditioner; 1: dense LU (N <~ 36, ~100 s); 0: SVD; -1: debug | **2** |
| `N1`, `N2` (per domain `(*par).N1[iDom]`, `(*par).N2[iDom]`) | points along chi_1 (mostly sigma) and chi_2 (mostly y) | `N1 = N/2`, `N2 = N` |
| `grid_1[iDom]`, `grid_2[iDom]` | collocation grid per domain and direction (`Lobatto`, `Radau_RHS`, ...) | leave as is |
| `N1_PuncSeff`, `N2_PuncSeff`, `prec` | identify the input data | 100, 100, 63.81836 |
| `CoordMap_FLAG` | coordinate map of the domains | 2 |

Solver controls in `header/Solve_PDE.h` (run `make clean` after changing): `ROW_SCALING` (1: row-equilibrated
system; recommended, needed at large m), `Newton_tol`, `bicgstab_itmax`, `FD_ORDER` (must stay 6).

When several m-modes run in parallel, set `VECLIB_MAXIMUM_THREADS=1` (Mac) or `OPENBLAS_NUM_THREADS=1` /
`MKL_NUM_THREADS=1`, and `OMP_NUM_THREADS` to the number of modes.

## Output

Printed: Newton and BiCGStab history, timers, per-domain residual report, energy fluxes and the energy
balance (`Edot_inf + Edot_H = F_t/u^t`; its relative difference is the simplest accuracy check).

Files in `data/<SimName>/`:

| file | content |
|---|---|
| `Ft_m.dat`, `Fr_m.dat` | self-force mode (m and -m together), evaluated in the bulk and at the equator |
| `Flux_m.dat` | Edot_inf, Edot_H, their sum, F_t/u^t |
| `Solution_dom_<d>_fields_<f>.dat` | field f (0: Re, 1: Im) of domain d on a uniform grid: sigma, y, value |
| `Solution_chi_dom_<d>_fields_<f>.dat` | same against chi_1, chi_2 |
| `ChebCoef_x1/x2_dom_<d>_field_<f>.dat` | Chebyshev coefficients (convergence check) |
| `parameters.c` | copy of the settings of the run |

Note: the hyperboloidal field here is 2^(1+|m|) times the one of the Kerr codes at a = 0 (different
normalisation); physical quantities (self-force, fluxes) agree.

## Reference values

r0 = 10M, `nbar = 2`, BiCGStab, `N1 = N/2`, `N2 = N` (see `benchmarks/LU_vs_BiCGStab.*`):

- Ft_1 = 2.7154355e-5, Ft_2 = 8.0582984e-6, Ft_10 = 1.5540541e-11 (N = 64).
- m = 0: field at sigma = 0, y = 0: 1.673320054.
- Edot_inf (N = 56), m = 1..7: 2.255086781e-5, 6.740090754e-6, 1.526680405e-6, 3.134240823e-7,
  6.124517604e-8, 1.162085886e-8, 2.162585804e-9.
- Time (M2 Max): BiCGStab 1-2 s at N = 36, 4-15 s at N = 64 (m = 0-10); dense LU 100 s at N = 36.
