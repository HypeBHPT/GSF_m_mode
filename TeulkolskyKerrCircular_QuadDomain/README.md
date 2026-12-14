# TeulkolskyKerrCircular_QuadDomain

Multi-domain spectral solver for the m-modes of the Teukolsky equation (spin weight s = -2, Weyl scalar
psi_4) sourced by a point particle on a circular equatorial orbit in Kerr. The equation is solved in the
frequency domain, on hyperboloidal slices, as a 2D elliptic problem in (sigma, y), with the puncture /
effective-source method. Output: the m-mode of the field on the whole domain, including future null
infinity (sigma = 0) and the horizon (sigma = 1), and the energy flux at infinity.

## References

- B. Cownden, R. Panosso Macedo, C. Pantelidou, S. D. Upton, B. Wardell, *Multi-domain spectral method for
  Kerr spacetimes: a hyperboloidal Teukolsky m-mode solver for self-force computations*, arXiv:2611.03870.
  **The main reference for this code** (equations, domains, pole conditions, effective source).
- R. Panosso Macedo, P. Bourg, A. Pound, S. D. Upton, *Multidomain spectral method for self-force
  calculations*, Phys. Rev. D 110, 084008 (2024): the same method for a scalar field in Schwarzschild.
- R. Panosso Macedo, *Hyperboloidal framework for the Kerr spacetime*, Class. Quantum Grav. 37, 065019 (2020).
- J. Assaad, R. Panosso Macedo, *Quasinormal modes in Kerr spacetime as a 2D eigenvalue problem*,
  Class. Quantum Grav. 42, 245008 (2025): the m-mode Teukolsky operator in hyperboloidal coordinates.
- M. Ansorg, A. Kleinwaechter, R. Meinel, arXiv:astro-ph/0301173, and M. Ansorg, Class. Quantum Grav. 24,
  S1 (2007): the spectral Newton / BiCGStab / finite-difference preconditioner strategy.

## Set-up in one paragraph

Coordinates: sigma = r_h/r (sigma = 0 is future null infinity, sigma = 1 the horizon) and y = cos^2(theta)
(y = 0 equator, y = 1 pole). The unknowns are the even and odd parts of the rescaled field, psi_E and
psi_O, each complex: `nFields = 4`, in the order Re psi_E, Im psi_E, Re psi_O, Im psi_O. Four domains:

| Domain | name in code | region |
|---|---|---|
| D0 | `Dom_scri` | 0 <= sigma <= sigma_- (contains null infinity) |
| D1 | `Dom_bulk` | sigma_- <= sigma <= sigma_+, away from the particle |
| D2 | `Dom_ptcl` | worldtube around the particle (sigma0, y = 0); the effective source lives here |
| D3 | `Dom_hrzn` | sigma_+ <= sigma <= 1 (contains the horizon) |

The retarded field is solved for in D0, D1, D3 and the residual field in D2; across the D1-D2 interface the
field jumps by the puncture. The puncture and the effective source (Barry Wardell, Sam Upton) are computed
at run time for any a; see `ExternalCodes/TeukolskyKerr_EffectiveSource/README.txt`. Each domain uses a
Chebyshev grid in (chi_1, chi_2) in [-1, 1]^2. The linear system is solved by Newton (one step for this
linear problem, plus refinements) with either a dense LU or BiCGStab preconditioned by a sixth-order
finite-difference version of the operator, factorised by a band LU (LAPACK or Numerical Recipes).

## Requirements

- C compiler with OpenMP (gcc or clang with libomp; Intel icc on clusters), and a C++17 compiler for the
  double-double effective source (`ExternalCodes/TeukolskyKerr_EffectiveSource/dd`).
- GSL.
- LAPACK (optional, recommended): Apple Accelerate on the Mac, MKL / OpenBLAS / reference LAPACK elsewhere.
  `make USE_LAPACK=0` builds a version without any external linear-algebra library.
- The Mac `Makefile` expects MacPorts in `/opt/local` (libomp, gsl, and it also links mpfr and gmp).

## Build

From this folder:

    make -j8                    # Mac: gcc/clang + MacPorts, LAPACK from Accelerate -> ./SolveODE
    make -j8 USE_LAPACK=0       # same, Numerical Recipes band LU instead of LAPACK
    make -f Makefile_Cluster -j8   # Intel icc + MKL, GSL via gsl-config -> ./SolvePDE (not yet tested on a cluster)
    make clean                  # remove objects and executable

- `-j8` matters: the effective source is split into ~40 generated C++ files (about 10 s in parallel).
- Header dependencies are not tracked: after editing anything in `header/`, run `make clean` first.
- Linux with gcc: start from `Makefile_Cluster`, set `CC = gcc`, `LIBS = -fopenmp`, and
  `LAPACK_LIBS = -lopenblas` (or `-llapack -lblas`). The C++ runtime is `-lstdc++` (already so in
  `Makefile_Cluster`; the Mac `Makefile` uses `-lc++`).

## Run

    ./SolveODE > log.txt

There is no input file: all settings are in the C sources (below), so edit, `make`, run. Each run solves one
(a, r0, m, N). The log goes to stdout. Results go to `data/<SimName>/` (created automatically; a copy of
`src/parameters.c` is saved there, so every run records its own settings).

## Parameters

### Physical (`src/Solve_PDE.c`, `main`)

| variable | meaning |
|---|---|
| `a_over_M` | spin a/M, **signed**: a > 0 prograde orbit, a < 0 retrograde (the orbit always has Omega_phi > 0). abs(a) < 1 |
| `r0_over_M` | orbital radius r0/M (Boyer-Lindquist), or the Schwarzschild-equivalent radius, see `ORBIT_FLAG` |
| `m` | azimuthal mode number, any sign |
| `N` | resolution, see below |

`ORBIT_FLAG` (`src/parameters.c`): 0 (default): `r0_over_M` is the Boyer-Lindquist radius. 1: `r0_over_M`
is read as the Schwarzschild radius r_S with the same orbital frequency, M Omega = (r_S/M)^(-3/2), and the
code uses r0 = (r_S^(3/2) - a)^(2/3); use this to compare different spins at fixed orbital frequency. A
warning is printed if r0 lies inside the ISCO.

### Numerical (`src/parameters.c`, `set_parameters`)

| variable | meaning | recommended |
|---|---|---|
| `TEST_Func_FLAG` | 0: physical problem (puncture + effective source); 1: manufactured test function (known exact solution, prints the error) | 0 for physics, 1 to check an installation |
| `SOLVER_METHOD` | 2: BiCGStab + FD preconditioner; 1: dense LU (only N <~ 24); 0: SVD; -1: debug | **2** |
| `N1`, `N1_ptcl`, `N2` | points along chi_1 in D0, D3 (`N1`), along chi_1 in D1, D2 (`N1_ptcl`; must be equal in D1 and D2), along chi_2 in all domains (`N2`) | `N1 = N/2`, `N1_ptcl = N`, `N2 = N` |
| `grid_1[iDom]`, `grid_2[iDom]` | collocation grid per domain and direction (`Lobatto`, `Radau_RHS`, ...) | leave as is |
| `N1_PuncSeff` | Gauss points for the puncture along the D1-D2 interface | 50; keep >= `N1_ptcl` for large N |
| `WT_scale` | worldtube size, eta -> WT_scale*eta (Ref. arXiv:2611.03870, App. B), in (0, 1] | 1 |
| `rho_min` | > 0: ring test of puncture against effective source in D2, then stop | 0 |
| `CoordMap_FLAG` | coordinate map of the domains | 2 |

Solver controls in `header/Solve_PDE.h` (run `make clean` after changing):

| macro | meaning | default |
|---|---|---|
| `ROW_SCALING` | 1: Newton and BiCGStab work with the row-equilibrated system. Use 1 for large m (m >~ 7) or if BiCGStab fails | 0 |
| `Newton_tol`, `Newton_tol_scaled` | residual tolerance (unscaled / scaled) | 1e-12, 1e-14 |
| `bicgstab_itmax` | maximum BiCGStab steps per Newton step | 200 |
| `FD_ORDER` | order of the FD preconditioner; must stay 6 | 6 |

The repository version has production settings: `TEST_Func_FLAG = 0`, `SOLVER_METHOD = 2`, `rho_min = 0`.

## Output

Printed (stdout): Newton and BiCGStab history (|F| and the scaled |D F|), timers, a per-domain residual
report, and for the physical problem the continuity of the retarded field across the D1-D2 interface
(should reach round-off) and the energy flux at infinity, `Flux at scri: Edot_inf = ...`, in units of
(mu/M)^2 (two quadratures are printed; they should agree).

Files in `data/<SimName>/` (`SimName` contains s, M Omega, r0, a, m, N1, N2):

| file | content |
|---|---|
| `Solution_dom_<d>_fields_<f>.dat` | field f of domain d on a uniform grid: sigma, y, value |
| `Solution_chi_dom_<d>_fields_<f>.dat` | same against the spectral coordinates chi_1, chi_2 |
| `ChebCoef_x1/x2_dom_<d>_field_<f>.dat` | Chebyshev coefficients (convergence check) |
| `Scri_Field.dat` | field at null infinity (sigma = 0) against y |
| `ErrorSolution_dom_<d>_fields_<f>.dat` | error against the exact solution (test function only) |
| `parameters.c` | copy of the settings of the run |

## Quick checks and reference values

r0 = 10M, BiCGStab + LAPACK, `N1 = N/2`, `N1_ptcl = N2 = N`, M2 Max:

- Test function (`TEST_Func_FLAG = 1`), m = -2..3, a = +-0.6, +-0.9: maximum error ~1e-11 at N = 30.
- Puncture, m = 2, a = 0.6: about 1 s at N = 16 and 20-40 s at N = 40-48.
- Puncture, m = 10, Edot_inf at N = 64 (agrees with BHPToolkit to 1e-10 - 2e-8):
  a = 0: 1.0555572871e-11; a = 0.9: 5.4594517612e-12; a = -0.9: 2.5370421529e-11.
  Cost ~25 s and 0.7 GB at N = 40, ~3 min and 2.5 GB at N = 64.
- Convergence: increase N (in steps of 8) and compare the flux and `Scri_Field.dat`; in D2 the convergence is
  algebraic (the effective source is not smooth at the particle).

## Running several cases

`main` solves one case; loops over N, a or m are prepared there as comments (`#pragma omp parallel for`
over a or m). When several cases run in parallel, set the BLAS threads to 1 (`VECLIB_MAXIMUM_THREADS=1`
on the Mac, `OPENBLAS_NUM_THREADS=1` or `MKL_NUM_THREADS=1` elsewhere) and choose `OMP_NUM_THREADS`
accordingly. BLAS threads do not speed up a single mode.

## Code map

| file | content |
|---|---|
| `src/Solve_PDE.c` | `main`: physical parameters, call sequence |
| `src/parameters.c` | all run settings, domains, grids, interface table |
| `src/hyperboloidal_functions.c` | Teukolsky operator coefficients |
| `src/FieldEqs.c` | field equations, boundary, interface and pole conditions |
| `src/Coordinates.c` | domain maps sigma(chi_1, chi_2), y(chi_1, chi_2), differentiation matrices |
| `src/Puncture_EffectiveSource.c` | puncture and effective source, interface check, flux at null infinity |
| `src/newton.c`, `src/newton_direct.c`, `src/solve_equations.c` | Newton, BiCGStab, FD preconditioner, dense LU |
| `checks/derive_operator.wls` | Mathematica check of the operator against arXiv:2611.03870 (`wolframscript -file`) |
| `benchmarks/` | LU against BiCGStab, scaling with N (test function) |
