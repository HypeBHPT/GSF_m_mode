# GSF_m_mode

Multi-domain spectral solvers for gravitational self-force calculations in the frequency domain, using the
m-mode decomposition (a 2D elliptic problem in (sigma, y)) on hyperboloidal slices. Source: a point particle
on a circular equatorial orbit, treated with the puncture / effective-source method. Each solver gives the
m-mode of the field from future null infinity (sigma = 0) to the horizon (sigma = 1), and the self-force
modes or energy fluxes derived from it.

## Codes

Each folder is a self-contained C code with its own README, Makefiles and run settings.

| folder | field | background | status |
|---|---|---|---|
| [`TeulkolskyKerrCircular_QuadDomain`](TeulkolskyKerrCircular_QuadDomain/README.md) | Teukolsky, s = -2 (psi_4) | Kerr | current; energy flux at infinity |
| [`ScalarKerrCircular_QuadDomain`](ScalarKerrCircular_QuadDomain/README.md) | scalar, s = 0 | Kerr | current; self-force and fluxes |
| [`ScalarSchwarzschildCircular_QuadDomain_LAPACK`](ScalarSchwarzschildCircular_QuadDomain_LAPACK/README.md) | scalar | Schwarzschild | current; reference for the Kerr codes at a = 0 |
| [`ScalarSchwarzschildCircular_QuadDomain`](ScalarSchwarzschildCircular_QuadDomain/README.md) | scalar | Schwarzschild | as above, without the LAPACK option |
| [`ScalarSchwarzschildCircular_DoubleDomain`](ScalarSchwarzschildCircular_DoubleDomain/README.md) | scalar | Schwarzschild | published code of PRD 110, 084008 (2024); needs boundary data from an lm-mode code |

The four-domain codes share the same solver: Newton iteration with BiCGStab preconditioned by a sixth-order
finite-difference version of the operator (band LU, optionally from LAPACK), or a dense LU for small
resolutions.

## Getting started

    git clone --recursive git@github.com:HypeBHPT/GSF_m_mode.git    # --recursive fetches the ScalarKerr submodule
    cd TeulkolskyKerrCircular_QuadDomain                            # or any other code folder
    make -j8
    ./SolveODE > log.txt

- There are no input files: the physical parameters (spin, orbital radius, m, resolution) are in
  `src/Solve_PDE.c` and the numerical ones (solver, grids, per-domain resolution) in `src/parameters.c`.
  Edit, `make`, run. The repository version has production settings (BiCGStab solver, physical source).
- Results go to `<code>/data/<SimName>/`, together with a copy of `src/parameters.c`.
- Requirements: a C compiler with OpenMP; GSL and a C++ compiler for the Kerr codes; LAPACK optional. The Mac
  Makefiles assume MacPorts in `/opt/local`; `Makefile_Cluster` uses Intel compilers and MKL.
- The Schwarzschild codes need puncture and effective-source data generated locally with Mathematica (see
  their READMEs). This input data is never committed to the repository. The Kerr codes compute the puncture
  and source at run time.

## References

- B. Cownden, R. Panosso Macedo, C. Pantelidou, S. D. Upton, B. Wardell, *Multi-domain spectral method for
  Kerr spacetimes: a hyperboloidal Teukolsky m-mode solver for self-force computations*, arXiv:2611.03870.
- R. Panosso Macedo, P. Bourg, A. Pound, S. D. Upton, *Multidomain spectral method for self-force
  calculations*, Phys. Rev. D 110, 084008 (2024).
- P. Bourg, A. Pound, S. D. Upton, R. Panosso Macedo, *Simple, efficient method of calculating the
  Detweiler-Whiting singular field to very high order*, Phys. Rev. D 110, 084007 (2024).
- R. Panosso Macedo, B. Leather, N. Warburton, B. Wardell, A. Zenginoglu, *Hyperboloidal method for
  frequency-domain self-force calculations*, Phys. Rev. D 105, 104033 (2022).
- R. Panosso Macedo, *Hyperboloidal framework for the Kerr spacetime*, Class. Quantum Grav. 37, 065019 (2020).
- J. Assaad, R. Panosso Macedo, *Quasinormal modes in Kerr spacetime as a 2D eigenvalue problem*,
  Class. Quantum Grav. 42, 245008 (2025).
- M. Ansorg, A. Kleinwaechter, R. Meinel, arXiv:astro-ph/0301173; M. Ansorg, Class. Quantum Grav. 24, S1
  (2007): the spectral Newton / BiCGStab / finite-difference preconditioner strategy.

## Licence

BSD 3-Clause, see [LICENSE](LICENSE).
