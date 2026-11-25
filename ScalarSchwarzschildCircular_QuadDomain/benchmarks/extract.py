# Builds timing.dat from logs/stdout_N<N>_m<k>.txt; k = 0: method 1 old Jacobian, 1: method 1 new Jacobian, 2: method 2
import re, glob, os, sys
d = sys.argv[1]
rows = {}
for f in glob.glob(os.path.join(d, 'logs', 'stdout_N*_m*.txt')):
    N, k = map(int, re.search(r'N(\d+)_m(\d)', f).groups())
    t = open(f).read().replace('\r', '\n')
    tot = re.search(r'Total time = ([\d.e+-]+)', t)
    if not tot: continue
    r = rows.setdefault(N, {})
    r['tot%d' % k] = float(tot.group(1))
    r['F%d' % k] = float(re.findall(r'\|F\| = ([\d.e+-]+) \(', t)[-1])
    r['it%d' % k] = len(re.findall(r' Newton: iter =', t))
    if k == 2:
        r['pc'] = float(re.search(r'band LU time = ([\d.e+-]+)', t).group(1))
        r['n'] = int(re.search(r'n = (\d+), bandwidth', t).group(1))
        r['bw'] = int(re.search(r'RCM ordering = \((\d+)', t).group(1))
        r['bisteps'] = sum(int(x) for x in re.findall(r'bicgstab-steps = *(\d+)', t))
    else:
        r['jac%d' % k] = float(re.search(r'Jacobian build = ([\d.e+-]+)', t).group(1))
        r['lu%d' % k] = float(re.search(r'BENCH LU = ([\d.e+-]+)', t).group(1))
cols = ['n','bw','tot0','jac0','lu0','tot1','jac1','lu1','tot2','pc','F0','F1','F2','it0','it1','it2','bisteps']
print('# N ' + ' '.join(cols) + ' speedup_newLU speedup_BiCGStab   (speed-ups relative to tot0, the original method 1)')
nan = float('nan')
for N in sorted(rows):
    r = rows[N]; v = [r.get(c, nan) for c in cols]
    s1 = r['tot0']/r['tot1'] if 'tot0' in r and 'tot1' in r else nan
    s2 = r['tot0']/r['tot2'] if 'tot0' in r and 'tot2' in r else nan
    print(N, *v, s1, s2)
