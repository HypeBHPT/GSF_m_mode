Puncture and effective source for Psi4 (s = -2), circular equatorial orbits in Kerr
====================================================================================

Barry Wardell and Sam Upton (2025). The Mathematica derivation is not part of this repository: it is the
folder Notebooks/m-modeEffectiveSource of Brad Cownden's Teukolsky code repository (a git submodule there,
from the SecondOrderSelfForce repository; PunctureDerivation/README.md in it describes the workflow).

Origin
------
kerr-circular-comoving_C.c and effsource_comoving_C.h are taken from ANSORG_2D_QuadDomain/puncture_tests/
of Brad Cownden's Teukolsky code (restored there unchanged from his git c367a4b, the last double-precision
version; that code is not part of this repository). This is a copy, not a submodule: once the upstream
repository of the C files is known (possibly the SecondOrderSelfForce repository), it should become a git
submodule, as ExternalCodes/ScalarFieldKerr_EffectiveSource in ScalarKerrCircular_QuadDomain.

Changes in this copy:
 - hype_2F1 (from Barry's scalar kerr-circular-comoving.c, EffectiveSource commit dacc0e0) replaces
   gsl_sf_hyperg_2F1_renorm in LegendreP. In the logarithmic case of these Legendre functions GSL returns
   wrong values (100% error) for x = (z-1)/(z+1) > 1 - 1e-3, i.e. close to the particle; hype_2F1 agrees with
   a quad evaluation to 2e-15 for 1 - x down to 1e-12.
 - effsource_comoving_C.h: struct coordinate defined here; Brad's test-only _exactLeg prototypes removed.

Interface (Boyer-Lindquist; comoving X = (r - r0)/B, Y = -M rho0 cos(theta)):
   effsource_init(M, a); effsource_set_particle(r0);
   effsource_Psi4S_m(m, x, &re, &im)                   puncture Psi4 (m-mode)
   effsource_Psi4S_m_derivs(m, x, &dX_re, ...)         d/dX, d/dY of the puncture
   effsource_OPsi4S_m(m, x, &re, &im)                  effective source O[Psi4]: do NOT use, see below

Why the effective source is in double-double (dd/)
--------------------------------------------------
O[Psi4] is computed as the Teukolsky operator applied to the m-mode puncture: terms of order rho^-5 (four
derivatives of a 1/rho puncture) cancel to a logarithm. The cancellation is numerical, so any rounding is
amplified roughly as rho^-4.5 (rho = sqrt(X^2 + Y^2), comoving distance to the particle). Relative error of
effsource_OPsi4S_m against Brad's quad implementation (m = 2, a = 0.6, r0 = 10):
   rho = 0.5: 1e-8,  0.05: 3e-4,  5e-3: 9,  5e-4: 6e5.
The D2 nodes nearest the particle are at rho ~ 5e-3 (N2 = 30) and ~2e-4 (N2 = 150). A mixed-precision test
(coefficients, building blocks and assembly each in double or double-double) showed that every layer
contributes: the formula is ill-conditioned near the particle, and no reordering in double avoids it. The
Mathematica notebooks build the source in the same way. A double-precision source would need the
cancellation done symbolically (as Barry did for the scalar field: 4D source expanded about the particle,
or a series near the worldline).

dd/ evaluates the same expressions in double-double (pair of doubles, ~32 digits; portable, no external
library; long double is not an alternative: it equals double on Apple arm64 and has 3 extra digits on x86):
   dd.hpp, dd.cpp            double-double arithmetic, Power (integer/half-integer exponents), Sqrt, Exp, Log
   legendre_dd.hpp/.cpp      LegendreP and gsl_sf_poch in double-double: regularised 2F1 by its series
                             (x <= 1/2) and by the Euler transformation + DLMF 15.8.10 (x > 1/2)
   gen_split.py              writes generated/ from kerr-circular-comoving_C.c: effsource_set_particle and
                             effsource_OPsi4S_m in dd, split into ~37 files (coefficients, building blocks
                             filling a struct, assembly expressions cut at top-level sums into chunk
                             functions) for a fast parallel build
   generated/                output of gen_split.py (committed; do not edit, regenerate)
   esdd_api.h                C interface:
                               effsource_dd_init(M, a); effsource_dd_set_particle(r0);
                               effsource_OPsi4S_m_dd(m, r, theta, y, NSFLAG, &re, &im)
                             same quantity and arguments as effsource_OPsi4S_m (struct coordinate by members);
                             thread safe after effsource_dd_set_particle.

Checks (2026.11.27, against Brad's quad kerr_eval, built on the Mac with boost cpp_bin_float_quad):
 - legendre_dd: P^m_l(z) for l = -9/2..9/2, m = -12..12, z = 1.0001..1e6 against exact Mathematica values:
   relative error < 2e-27.
 - effsource_OPsi4S_m_dd, (m, a, r0) = (2, 0.6, 10), (0, 0.9, 10), (5, -0.9, 10), (-3, 0, 6), (1, 0.6, 6):
   equal to quad after rounding to double for rho >= 5e-3; 1e-13 at rho = 5e-4; < 2e-11 at rho = 1.6e-4.
 - Cost: 1.6 ms per point (the double version: 2.0 ms). Build: ~1 s per file, < 50 MB; whole code 9 s with
   make -j8 on an M2 Max. (A single-file dd version needed ~30 min and 1.6 GB to compile.)

Regenerating (after a change of kerr-circular-comoving_C.c):
   cd dd; python3 gen_split.py ../kerr-circular-comoving_C.c generated
