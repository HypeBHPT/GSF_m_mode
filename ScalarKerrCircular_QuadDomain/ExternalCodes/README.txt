Folder ScalarFieldKerr_EffectiveSource:
- Codes to calculate puncture/effective source according to Barry (fixed puncture order)
- Valid for Kerr
- Git submodule of https://github.com/barrywardell/EffectiveSource (see ../README.md for clone, update and checks)
- The Makefiles compile kerr-circular.c and include effsource.h directly from this folder (no links in src/ or header/)

Patrick's puncture code (PunctureParticleFrame, Schwarzschild only) is kept in the Schwarzschild codes;
its use in this code ended at the git tag scalarkerr-with-patrick.
