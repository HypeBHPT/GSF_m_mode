# ScalarKerrCircular_QuadDomain

Multi-domain spectral solver for the m-modes of a massless scalar field sourced by a scalar charge on a
circular equatorial orbit in Kerr. The equation is solved in the frequency domain, on hyperboloidal
slices, as a 2D elliptic problem in (sigma, y), with the puncture / effective-source method. Output: the
m-mode of the field on the whole domain, the self-force modes Ft_m, Fr_m, and the energy fluxes at null
infinity and at the horizon.

The solver infrastructure is identical to `../TeulkolskyKerrCircular_QuadDomain` (Teukolsky, s = -2); only
the physics files differ. At a = 0 this code reproduces `../ScalarSchwarzschildCircular_QuadDomain_LAPACK`.

## References

- R. Panosso Macedo, P. Bourg, A. Pound, S. D. Upton, *Multidomain spectral method for self-force
  calculations*, Phys. Rev. D 110, 084008 (2024): **the method** (scalar field, Schwarzschild).
- B. Cownden, R. Panosso Macedo, C. Pantelidou, S. D. Upton, B. Wardell, arXiv:2611.03870: the Kerr
  extension (domains, signed spin, worldtube), written for Teukolsky.
- R. Panosso Macedo, *Hyperboloidal framework for the Kerr spacetime*, Class. Quantum Grav. 37, 065019 (2020).
- R. Panosso Macedo, B. Leather, N. Warburton, B. Wardell, A. Zenginoglu, *Hyperboloidal method for
  frequency-domain self-force calculations*, Phys. Rev. D 105, 104033 (2022): the lm-mode (1D) version.
- Puncture and effective source: B. Wardell, https://github.com/barrywardell/EffectiveSource (git submodule).

## Set-up in one paragraph

Coordinates: sigma = r_h/r (sigma = 0 is future null infinity, sigma = 1 the horizon) and y = cos^2(theta)
(y = 0 equator, y = 1 pole). Unknowns: Re and Im of the rescaled field (`nFields = 2`). Four domains:
D0 (`Dom_scri`, 0 <= sigma <= sigma_-), D1 (`Dom_bulk`, sigma_- <= sigma <= sigma_+ away from the
particle), D2 (`Dom_ptcl`, worldtube around the particle, where the effective source lives), D3
(`Dom_hrzn`, sigma_+ <= sigma <= 1). The field jumps by the puncture across the D1-D2 interface. The
linear system is solved by Newton with either a dense LU or BiCGStab preconditioned by a sixth-order
finite-difference operator (band LU from LAPACK or Numerical Recipes). For m != 0 the field vanishes at
the pole y = 1 (imposed there); for m = 0 a special condition at null infinity removes the static mode.

## Getting the code

Barry Wardell's puncture and effective source (`kerr-circular.c`, `effsource.h`) are a git submodule in
`ExternalCodes/ScalarFieldKerr_EffectiveSource`, pointing to https://github.com/barrywardell/EffectiveSource.
The main repository stores only the URL and the commit of that repository that the code uses.

Fresh clone, with the submodule:

    git clone --recursive <url of this repository>

Existing clone without the submodule (the folder `ExternalCodes/ScalarFieldKerr_EffectiveSource` is empty):

    git submodule update --init

## Requirements

- C compiler with OpenMP (gcc or clang with libomp; Intel icc on clusters).
- GSL (needed by Barry's code: elliptic integrals).
- LAPACK (optional, recommended): Apple Accelerate on the Mac, MKL / OpenBLAS / reference LAPACK elsewhere.
- The Mac `Makefile` expects MacPorts in `/opt/local` (libomp, gsl, and it also links mpfr and gmp).

## Build

From this folder:

    make                 # Mac: gcc/clang + MacPorts, LAPACK from Accelerate -> ./SolveODE
    make USE_LAPACK=0    # Numerical Recipes band LU instead of LAPACK
    make -f Makefile_Cluster    # Intel icc + MKL, GSL via gsl-config (e.g. after "module load gsl") -> ./SolvePDE
    make clean

- The Makefiles compile `kerr-circular.c` directly from the submodule folder (variable `EFFSRCD`).
- Header dependencies are not tracked: run `make clean` after editing `header/`.
- Linux with gcc: start from `Makefile_Cluster`, set `CC = gcc`, `LIBS = -fopenmp` and
  `LAPACK_LIBS = -lopenblas` (or `-llapack -lblas`). `Makefile_Cluster` and `Makefile_Adam` have not been
  tested on their machines.

## Run

    ./SolveODE > log.txt

There is no input file: all settings are in the C sources, so edit, `make`, run. Each run solves one
(a, r0, m, N). The log goes to stdout; results go to `data/<SimName>/` (created automatically, with a copy
of `src/parameters.c`).

## Parameters

### Physical (`src/Solve_PDE.c`, `main`)

| variable | meaning |
|---|---|
| `a_over_M` | spin a/M, **signed**: a > 0 prograde orbit, a < 0 retrograde (the orbit always has Omega_phi > 0). abs(a) < 1 |
| `r0_over_M` | orbital radius r0/M (Boyer-Lindquist), or the Schwarzschild-equivalent radius, see `ORBIT_FLAG` |
| `m` | azimuthal mode number (m >= 0; negative m is not working yet) |
| `N` | resolution, see below |

`ORBIT_FLAG` (`src/parameters.c`): 0 (default): `r0_over_M` is the Boyer-Lindquist radius. 1: `r0_over_M`
is read as the Schwarzschild radius r_S with the same orbital frequency, M Omega = (r_S/M)^(-3/2), and the
code uses r0 = (r_S^(3/2) - a)^(2/3); use this to compare different spins at fixed orbital frequency. A
warning is printed if r0 lies inside the ISCO. The scalar charge is q = 1 (`(*par).q`).

### Numerical (`src/parameters.c`, `set_parameters`)

| variable | meaning | recommended |
|---|---|---|
| `TEST_Func_FLAG` | 0: physical problem (puncture + effective source); 1: manufactured test function (known exact solution, prints the error) | 0 for physics, 1 to check an installation |
| `SOLVER_METHOD` | 2: BiCGStab + FD preconditioner; 1: dense LU (only N <~ 30); 0: SVD; -1: debug | **2** |
| `N1`, `N2` (per domain `(*par).N1[iDom]`, `(*par).N2[iDom]`) | points along chi_1 (mostly sigma) and chi_2 (mostly y) | `N1 = N/2` in D0, D3, `N1 = N` in D1, D2 (must be equal in D1 and D2), `N2 = N`; at m = 10 `N1 = N/2` in D0, D3 is needed |
| `grid_1[iDom]`, `grid_2[iDom]` | collocation grid per domain and direction (`Lobatto`, `Radau_RHS`, ...) | leave as is |
| `N1_PuncSeff`, `N2_PuncSeff` | Chebyshev resolution of the puncture and effective source | 50 |
| `WT_scale` | worldtube size, eta -> WT_scale*eta (arXiv:2611.03870, App. B), in (0, 1] | 0.9 - 1 |
| `rho_min` | > 0: ring test of puncture against effective source in D2, writes data and stops | **0** for a solve |
| `CoordMap_FLAG` | coordinate map of the domains | 2 |

Solver controls in `header/Solve_PDE.h` (run `make clean` after changing): `ROW_SCALING` (1: row-equilibrated
system; use it for large m or if BiCGStab fails), `Newton_tol`, `bicgstab_itmax`, `FD_ORDER` (must stay 6).

The repository version has production settings: `TEST_Func_FLAG = 0`, `SOLVER_METHOD = 2`, `rho_min = 0`.

## Output

Printed: Newton and BiCGStab history, timers, per-domain residual report, the energy fluxes and the energy
balance, `Energy flux (m and -m): Edot_inf = ..., Edot_H = ..., balance F_t/u^t = ... (rel. diff. ...)`.
The relative difference of the balance is the simplest accuracy check.

Files in `data/<SimName>/`:

| file | content |
|---|---|
| `Ft_m.dat`, `Fr_m.dat` | self-force mode (m and -m together), evaluated in the bulk and at the equator |
| `Flux_m.dat` | Edot_inf, Edot_H, their sum, F_t/u^t (units q^2/M^2, m and -m together) |
| `Solution_dom_<d>_fields_<f>.dat` | field f (0: Re, 1: Im) of domain d on a uniform grid: sigma, y, value |
| `Solution_chi_dom_<d>_fields_<f>.dat` | same against chi_1, chi_2 |
| `ChebCoef_x1/x2_dom_<d>_field_<f>.dat` | Chebyshev coefficients (convergence check) |
| `ErrorSolution_dom_<d>_fields_<f>.dat` | error against the exact solution (test function only) |
| `parameters.c` | copy of the settings of the run |

## Reference values

r0 = 10M, puncture, BiCGStab, N = 40:
- m = 2: Edot_inf = 6.740090750e-6 (a = 0), 6.029184325e-6 (0.6), 5.742005139e-6 (0.9), 8.244130901e-6 (-0.9);
  energy balance to ~1e-11.
- m = 2, a = 0: 2 Re Ft_m = 8.0582984e-6 (as the Schwarzschild code).
- m = 7: Edot_inf = 2.162585795e-9 (a = 0), 1.355851215e-9 (0.9), 4.004851215e-9 (-0.9); balance ~1e-8.
- m = 10 needs `N1 = N/2` in D0, D3 and N >~ 48; the scri field (and so Edot_inf) is the least accurate
  quantity at large m.

## Updating Barry's code

The submodule stays at the recorded commit until you move it. To take the latest upstream version:

    cd ExternalCodes/ScalarFieldKerr_EffectiveSource
    git fetch
    git log --oneline HEAD..origin/master       # see what changed
    git diff HEAD origin/master -- effsource.h kerr-circular.c
    git checkout origin/master                  # or a specific commit
    cd ../..
    make clean && make                          # rebuild and re-validate (see below)
    git add ExternalCodes/ScalarFieldKerr_EffectiveSource
    git commit -m "ScalarKerr: update EffectiveSource submodule to <commit>"

The last two git commands record the new commit in this repository; without them, other clones keep the
old version. To go back, check out the previous commit inside the submodule and commit again, or run
`git submodule update` to return to the recorded commit.

Collaborators pull the new version with:

    git pull
    git submodule update

Local edits inside the submodule (for debugging) show as "modified content" in `git status` of this
repository. They are not part of this repository: commit them in Barry's repository (or a fork) or
discard them with `git -C ExternalCodes/ScalarFieldKerr_EffectiveSource checkout -- .`.

### What to check after an update

The interface to Barry's code is in `get_Puncture_EffectiveSource` (`src/SelfForce_Functions.c`) and in
`set_parameters` (`effsource_init`, `effsource_set_particle`). An upstream change can break it without a
compiler error, so check:

1. **`struct coordinate`** in `effsource.h`. It is `{t, r, theta, phi}` since commit cc1e3cb (Nov 2025);
   the code fills it with designated initialisers (`.t = , .r = , ...`), which are safe against a
   reordering but not against renamed fields.
2. **Output layout of `effsource_calc_m`**: `PhiS[0,1]` = Re, Im; `dPhiS_dx[2,3]` = d/dr, `[4,5]` = d/dtheta;
   `src[0,1]` = Re, Im of the source.
3. **Sign of `src`**: Barry returns the d'Alembertian of the singular field, Box Phi_S. The solver needs
   -Box Phi_S, so `get_Puncture_EffectiveSource` multiplies by -1.
4. **m-mode normalisation**: Barry's m-modes are int Phi e^{-i m phi} dphi; this code uses
   Phi_m = 1/(2 Pi) int Phi e^{-i m phi} dphi, so the puncture, its derivatives and the source are divided
   by 2 Pi.

Validation after an update (r0 = 10M, m = 2, `WT_scale = 1`, `rho_min = 0`, `N1 = N/2`):
- a = 0 against `ScalarSchwarzschildCircular_QuadDomain_LAPACK` (Patrick's puncture, its own `InputData/`),
  same N and grids, comparing the self-force files `Ft_m.dat`, `Fr_m.dat`: `Ft_m` must agree to the
  truncation error (8.0582987e-06 for both codes at N = 60, relative difference ~1e-10). `Fr_m` agrees to
  about 1e-5, as the per-m conservative force depends on the puncture. Reference values of this code at
  N = 30, `N1/N2_PuncSeff = 50`: Ft_m = 8.064791181138321e-06, Fr_m = -2.595892252366006e-06 (bulk).
- Ring test: with `rho_min = 0.9`, the operator applied to the puncture must equal minus the source in
  the particle domain.

## Comparing fields with the Schwarzschild code

Only physical quantities (self-force) can be compared directly. The hyperboloidal fields differ by a
constant: lambda = rh here and lambda = 2 rh in the Schwarzschild code, and `func_Z` here contains
cos(theta/2)^{-|m|} sin(theta/2)^{-|m|} = 2^{|m|} (1 - y)^{-|m|/2} where the Schwarzschild code has
(1 - y)^{-|m|/2}. At a = 0 the field of this code is 2^{-1-|m|} times the Schwarzschild one (1/8 for m = 2).
