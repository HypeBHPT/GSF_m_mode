1) Folder PunctureParticleFrame:
- Codes to calculate puncture/effective source according to Patrick/Sam's  strategy on Papers XXXX a XXXXX
- Valid only for Schwarzschild
- Note: the data use the Schwarzschild angular factor (1-y)^{-|m|/2}; load_data.c rescales them by 2^{-|m|} (see ../README.md)

2) Folder ScalarFieldKerr_EffectiveSource:
- Codes to calculate puncture/effective source according to Barry (fixed puncture order)
- Valid for Kerr
- Git submodule of https://github.com/barrywardell/EffectiveSource (see ../README.md for clone, update and checks)
- The Makefiles compile kerr-circular.c and include effsource.h directly from this folder (no links in src/ or header/)
