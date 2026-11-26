# ScalarKerrCircular_QuadDomain

Multi-domain spectral solver (4 domains) for the m-modes of a massless scalar field sourced by a
charge on a circular equatorial orbit in Kerr, in hyperboloidal coordinates (sigma, y = cos^2 theta).
Solver: direct LU (`SOLVER_METHOD = 1`) or BiCGStab with a finite-difference preconditioner
(`SOLVER_METHOD = 2`, recommended).

## Getting the code

Barry Wardell's puncture and effective source (`kerr-circular.c`, `effsource.h`) are a git submodule in
`ExternalCodes/ScalarFieldKerr_EffectiveSource`, pointing to https://github.com/barrywardell/EffectiveSource.
The main repository stores only the URL and the commit of that repository that the code uses.

Fresh clone, with the submodule:

    git clone --recursive <url of this repository>

Existing clone without the submodule (the folder `ExternalCodes/ScalarFieldKerr_EffectiveSource` is empty):

    git submodule update --init

## Building and running

From this folder:

    make                 # Mac (gcc + MacPorts libomp, GSL in /opt/local); LAPACK from Accelerate
    make USE_LAPACK=0    # Numerical Recipes band LU instead of LAPACK
    make -f Makefile_Cluster / -f Makefile_Adam   # Intel compilers; GSL via gsl-config (e.g. after "module load gsl")
    ./SolveODE

The Makefiles compile `kerr-circular.c` directly from the submodule folder and add it to the include path
(variable `EFFSRCD`); there are no copies or links in `src/` or `header/`. Barry's code needs GSL
(elliptic integrals). Header dependencies are not tracked: run `make clean` after editing `header/`.

Run settings are hard-coded:
- `src/Solve_PDE.c`: `r0_over_M`, `a_over_M` (signed: a > 0 prograde, a < 0 retrograde), `N`, `m`.
- `src/parameters.c`: `TEST_Func_FLAG`, `SOLVER_METHOD`, `rho_min`, `WT_scale`, grids, `N1/N2_PuncSeff`.

With `TEST_Func_FLAG = 0` the puncture and effective source come from Barry's C code, computed at run time
for any a (`get_Puncture_EffectiveSource`) and expanded in Chebyshev polynomials on the grid
`grid_1/2_PuncSeff` with `N1/N2_PuncSeff` points. Patrick's puncture data (Schwarzschild only) were used here
until the cross-check below was established; that version is the git tag `scalarkerr-with-patrick`.

`rho_min > 0` restricts the particle domain to an annular ring (puncture and source test only; the code
writes the data and stops).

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
