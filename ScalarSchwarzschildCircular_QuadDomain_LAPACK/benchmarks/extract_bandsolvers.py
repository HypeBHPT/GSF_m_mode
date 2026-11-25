# Method 2 timings for different band solvers of the FD preconditioner: minimum over repeated runs.
# usage: python3 extract_bandsolvers.py <dir_1> <dir_2> ... > timing_bandsolvers.dat
# reads <dir>/logs/rep<r>_N<N>_m2.txt; output: N, n, bandwidth, then per version (in the order given):
#   total, J_FD assembly + RCM, band LU factorisation, preconditioner solves, number of solves   (run with minimum total)
import re, glob, os, sys
num = r'([\d.e+-]+)'
def read(d):
    out = {}
    for f in glob.glob(os.path.join(d, 'logs', 'rep*_N*_m2.txt')):
        N = int(re.search(r'_N(\d+)_m2', f).group(1))
        t = open(f).read()
        tot = re.search(r'Total time = ' + num, t)
        tim = re.search(r'J_FD assembly \+ RCM = ' + num + r' s, band LU = ' + num + r' s, (\d+) solves = ' + num, t)
        nb = re.search(r'n = (\d+), bandwidth.*RCM ordering = \((\d+)', t)
        if tot and tim:
            out.setdefault(N, []).append((float(tot.group(1)), float(tim.group(1)), float(tim.group(2)), float(tim.group(4)), int(tim.group(3)), int(nb.group(1)), int(nb.group(2))))
    return out
V = [read(d) for d in sys.argv[1:]]
Ns = sorted(set.intersection(*[set(v) for v in V]))
print('# N n bw ' + ' '.join('tot_v{0} asm_v{0} lu_v{0} slv_v{0} nslv_v{0}'.format(i+1) for i in range(len(V))) + '   (run with minimum total over repeats)')
for N in Ns:
    best = [min(v[N]) for v in V]
    print(N, best[0][5], best[0][6], *[x for b in best for x in b[:5]])
