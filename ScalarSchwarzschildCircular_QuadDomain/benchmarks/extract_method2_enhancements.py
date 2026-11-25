# Method 2 timings for successive code versions: minimum wall time over repeated runs.
# usage: python3 extract_method2_enhancements.py <dir_1> <dir_2> ... > timing_method2_enhancements.dat
# reads <dir>/logs/rep<r>_N<N>_m2.txt; output columns: N, then (total, pc) for each version in the order given
# (pc = FD preconditioner build + band LU)
import re, glob, os, sys
def read(d):
    out = {}
    for f in glob.glob(os.path.join(d, 'logs', 'rep*_N*_m2.txt')):
        N = int(re.search(r'_N(\d+)_m2', f).group(1))
        t = open(f).read()
        tot = re.search(r'Total time = ([\d.e+-]+)', t); pc = re.search(r'band LU time = ([\d.e+-]+)', t)
        if tot: out.setdefault(N, []).append((float(tot.group(1)), float(pc.group(1))))
    return out
V = [read(d) for d in sys.argv[1:]]
Ns = sorted(set.intersection(*[set(v) for v in V]))
print('# N ' + ' '.join('tot_v%d pc_v%d' % (i+1, i+1) for i in range(len(V))) + '   (minimum over %s repeats)' % '/'.join(str(len(V[0][Ns[0]])) for _ in V[:1]))
for N in Ns:
    print(N, *[x for v in V for x in min(v[N])])
