# Method 2, Chebyshev transforms (old) vs differentiation matrices (new): minimum over repeated runs.
# usage: python3 extract_method2.py <dir_old> <dir_new> > timing_method2_ChebEnhance.dat
# reads <dir>/logs/rep<r>_N<N>_m2.txt
import re, glob, os, sys
def read(d):
    out = {}
    for f in glob.glob(os.path.join(d, 'logs', 'rep*_N*_m2.txt')):
        N = int(re.search(r'_N(\d+)_m2', f).group(1))
        t = open(f).read()
        tot = re.search(r'Total time = ([\d.e+-]+)', t); pc = re.search(r'band LU time = ([\d.e+-]+)', t)
        if not tot: continue
        out.setdefault(N, []).append((float(tot.group(1)), float(pc.group(1))))
    return out
o, n = read(sys.argv[1]), read(sys.argv[2])
print('# N  tot_old pc_old  tot_new pc_new  nrep_old nrep_new   (minimum wall time over repeats; pc = FD preconditioner build + band LU)')
for N in sorted(set(o) & set(n)):
    to = min(o[N]); tn = min(n[N])
    print(N, to[0], to[1], tn[0], tn[1], len(o[N]), len(n[N]))
