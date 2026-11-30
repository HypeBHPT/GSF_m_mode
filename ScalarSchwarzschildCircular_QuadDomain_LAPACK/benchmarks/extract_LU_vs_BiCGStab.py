# usage: python3 extract_LU_vs_BiCGStab.py <log folder>  ->  LU_vs_BiCGStab_m<m>.dat (in this folder)
# The per-run logs are not kept; LU_vs_BiCGStab.log holds their relevant lines (Newton steps, Time=, DIAG, peak memory).
# logs: S<solver>_m<m>_N<N>.log (solver 1 = dense LU, 2 = BiCGStab + FD_6, LAPACK band LU), run under /usr/bin/time -l
import re, sys, os, glob
logdir = sys.argv[1]; here = os.path.dirname(os.path.abspath(__file__))
def parse(f):
    t = open(f).read()
    d = {}
    m = re.search(r'Time=\s*(\S+)', t); d['time'] = float(m.group(1)) if m else float('nan')
    m = re.search(r'(\d+)\s+maximum resident set size', t); d['mem'] = int(m.group(1))/2**20 if m else float('nan')
    st = [int(x) for x in re.findall(r'bicgstab-steps =\s*(\d+)', t)]
    d['maxbi'] = max(st) if st else float('nan'); d['totbi'] = sum(st) if st else float('nan')
    m = re.search(r'Ft_m=(\S+) Fr_m=(\S+) psi\(scri,y=0\)=(\S+)', t)
    d['Ft'], d['Fr'], d['psi'] = (float(m.group(1)), float(m.group(2)), float(m.group(3))) if m else (float('nan'),)*3
    d['fail'] = 'NOT conv' in t or m is None
    return d
for mm in (0, 2, 10):
    runs = {}
    for f in glob.glob(f'{logdir}/S*_m{mm}_N*.log'):
        S, N = map(int, re.findall(rf'S(\d)_m{mm}_N(\d+)', f)[0]); runs[(S, N)] = parse(f)
    Ns = sorted({N for (_, N) in runs})
    q = 'psi' if mm == 0 else 'Ft'          # convergence quantity
    Nref = max(N for (S, N) in runs if S == 2); ref = runs[(2, Nref)][q]
    with open(f'{here}/LU_vs_BiCGStab_m{mm}.dat', 'w') as fo:
        fo.write(f'# m = {mm}, r0 = 10M, puncture + effective source, N1 = N/2, N2 = N, ROW_SCALING 1, wall time\n')
        fo.write(f'# convergence quantity Q = {"psi(sigma=0, y=0)" if mm == 0 else "Ft_m"}, reference BiCGStab N = {Nref}: {ref:.15e}\n')
        fo.write('# 1:N 2:t_LU[s] 3:mem_LU[MB] 4:t_BiCG[s] 5:mem_BiCG[MB] 6:max BiCG steps/Newton 7:total BiCG steps 8:|Q_LU/Q_ref-1| 9:|Q_BiCG/Q_ref-1| 10:Q_LU 11:Q_BiCG\n')
        nan = float('nan')
        for N in Ns:
            L = runs.get((1, N)); B = runs.get((2, N))
            def g(r, k): return nan if (r is None or r['fail']) else r[k]
            eL = abs(g(L, q)/ref - 1) if L else nan; eB = abs(g(B, q)/ref - 1) if (B and N != Nref) else nan
            fo.write(f'{N} {g(L,"time"):.4e} {g(L,"mem"):.1f} {g(B,"time"):.4e} {g(B,"mem"):.1f} {g(B,"maxbi")} {g(B,"totbi")} {eL:.3e} {eB:.3e} {g(L,q):.15e} {g(B,q):.15e}\n')
    print(f'm={mm}: {len(Ns)} N values, ref N={Nref}')
