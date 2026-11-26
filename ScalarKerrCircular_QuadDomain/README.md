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
- `src/Solve_PDE.c`: `r0_over_M`, `a_over_M` (signed: a > 0 prograde, a < 0 retrograde), `N`, `m`, `nbar`.
- `src/parameters.c`: `TEST_Func_FLAG`, `PUNCTURE_FLAG`, `SOLVER_METHOD`, `rho_min`, `WT_scale`, grids.

`PUNCTURE_FLAG` selects the puncture and effective source when `TEST_Func_FLAG = 0`:
- `0`: Barry's C code, computed at run time, valid for any a.
- `1`: Patrick's data read from `InputData/` (generated with `ExternalCodes/PunctureParticleFrame`),
  Schwarzschild only (a = 0), puncture order `nbar`.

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
- a = 0, `PUNCTURE_FLAG = 0` against `PUNCTURE_FLAG = 1` (or against `ScalarSchwarzschildCircular_QuadDomain`):
  `Ft_m` must agree to the truncation error, about 1e-10 at N = 60. `Fr_m` agrees to about 1e-5, as the
  per-m conservative force depends on the puncture.
- Ring test: with `rho_min = 0.9`, the operator applied to the puncture must equal minus the source in
  the particle domain.

## Normalisation of Patrick's data

Patrick's data use the Schwarzschild angular factor (1 - y)^{-|m|/2} in the field rescaling Z, while
`func_Z` here uses cos(theta/2)^{-|m|} sin(theta/2)^{-|m|} = 2^{|m|} (1 - y)^{-|m|/2}. `load_data.c`
therefore multiplies the loaded puncture and source by 2^{-|m|} (checked for m = 2). With lambda = rh
here and lambda = 2 rh in the Schwarzschild code, the hyperboloidal field of this code is 1/8 of the
Schwarzschild one for m = 2; physical quantities (self-force) agree.
