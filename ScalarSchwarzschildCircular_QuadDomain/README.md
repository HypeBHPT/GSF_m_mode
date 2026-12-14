# ScalarSchwarzschildCircular_QuadDomain

Four-domain spectral solver for the m-modes of a massless scalar field sourced by a scalar charge on a
circular orbit in Schwarzschild (hyperboloidal coordinates, frequency domain, puncture / effective-source
method). Output: the m-mode of the field on the whole domain (null infinity to horizon), the self-force
modes Ft_m, Fr_m, and the energy fluxes.

This code is identical to `../ScalarSchwarzschildCircular_QuadDomain_LAPACK` except that the band LU of
the preconditioner is always the Numerical Recipes routine (no external library at all). The LAPACK
version is 1.5-2x faster and is the one kept up to date; **see its README** for references, parameters,
output and reference values, which all apply here.

What is specific to this folder:

- **Build:** `make` (Mac: gcc/clang + MacPorts libomp) produces `./SolveODE`; `make -f Makefile_Cluster`
  (Intel icc) produces `./SolvePDE`. No library besides OpenMP. Run `make clean` after editing `header/`.
- **Input data generator:** `ExternalCodes/PunctureParticleFrame/230517_PuncEffectiveSource.m` (Mathematica)
  lives here; it writes the puncture and effective source into this folder's `InputData/` (see the LAPACK
  README for the settings). The files are not in the repository: compute them locally and do not commit them.
- **Benchmarks:** `benchmarks/` holds timing plots of the BiCGStab solver of this version.

Quick start: in `src/Solve_PDE.c` set `r0`, `N`, `m_min`, `m_max`; in `src/parameters.c` set
`SOLVER_METHOD = 2` (BiCGStab) and `TEST_Func_FLAG = 0` (puncture data needed) or 1 (test function, no
input data); then `make && ./SolveODE > log.txt`. Results go to `data/<SimName>/`.
