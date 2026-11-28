#!/usr/bin/env python3
"""gen_split.py SRC OUTDIR (from this folder: python3 gen_split.py ../kerr-circular-comoving_C.c generated): double-double effective source O[Psi4] from Barry/Sam's kerr-circular-comoving_C.c,
split into many small translation units for a fast parallel build.

Generated (namespace esdd, all arithmetic in dd):
  esdd.hpp            Env struct (every intermediate of effsource_OPsi4S_m), extern globals, prototypes
  esdd_setpart_K.cpp  effsource_set_particle, statements distributed over several functions
  esdd_blocks_K.cpp   building blocks (Legendre loop) and h-derivatives, sequential parts filling Env
  esdd_chunk_K.cpp    the assembly expressions (Psi4R ... DYYPsi4I, OPsi4R/I), cut at top-level sums
  esdd_main.cpp       extern "C" API: effsource_dd_init, effsource_dd_set_particle, effsource_OPsi4S_m_dd
"""
import re, sys, os
SRC, OUT = sys.argv[1], sys.argv[2]
CHUNK = 6000          # target characters per chunk function
FILE = 40000          # target characters per translation unit
src = open(SRC).read().splitlines()
def find(pat, start=0):
    for i in range(start, len(src)):
        if re.search(pat, src[i]): return i
    raise SystemExit("not found: " + pat)
# ---- locate the pieces
g0 = find(r'^static double r0;'); g1 = find(r'^static double rho0, B, zc, Omega;')
f0 = find(r'^void effsource_OPsi4S_m\('); put = find(r'/\* Put everything together \*/', f0)
f1 = find(r'^}', put)
s0 = find(r'^void effsource_set_particle\('); s1 = find(r'^}', s0)
glob_text = "\n".join(src[g0:g1+1])
gnames = [n for n in re.findall(r'\b([A-Za-z_]\w*)\b', re.sub(r'/\*.*?\*/', '', glob_text, flags=re.S)) if n not in ('static', 'double')]
def common(t):
    t = re.sub(r'//.*', '', t)
    t = re.sub(r'\bpow\(', 'Power(', t); t = re.sub(r'\bsqrt\(', 'Sqrt(', t)
    t = t.replace('Sqrt(2)', 'Sqrt(dd(2.))')
    t = re.sub(r'\b1\./(\d+)\.', r'(dd(1.)/\1.)', t)
    return t
def subst(t, names, pre):
    if not names: return t
    pat = r'(?<![\w.])(' + '|'.join(sorted(names, key=len, reverse=True)) + r')\b(?!\s*\()'
    return re.sub(pat, pre + r'\1', t)
def statements(body):
    """split a sequence of ';'-terminated statements at depth 0 (no braces expected)"""
    out, cur, depth = [], [], 0
    for ch in body:
        cur.append(ch)
        if ch in '([{': depth += 1
        elif ch in ')]}': depth -= 1
        elif ch == ';' and depth == 0:
            s = ''.join(cur).strip()
            if s: out.append(s)
            cur = []
    rest = ''.join(cur).strip()
    if rest: raise SystemExit("trailing text: " + rest[:200])
    return out
# ---- top-level term splitting of a long expression
chunks = []                # (name, text)
def top_terms(e):
    terms, depth, start = [], 0, 0
    for i, ch in enumerate(e):
        if ch == '(': depth += 1
        elif ch == ')': depth -= 1
        elif ch in '+-' and depth == 0 and i > 0:
            j = i - 1
            while j >= 0 and e[j] == ' ': j -= 1
            if j >= 0 and e[j] not in '(*/+-,eE':
                terms.append(e[start:i]); start = i
            elif j >= 1 and e[j] in 'eE' and not (e[j-1].isdigit() or e[j-1] == '.'):
                terms.append(e[start:i]); start = i
    terms.append(e[start:])
    return [t for t in terms if t.strip()]
def split(e):
    e = e.strip()
    if len(e) <= CHUNK: return e
    terms = top_terms(e)
    if len(terms) > 1:
        groups, cur = [], []
        for t in terms:
            if cur and sum(map(len, cur)) + len(t) > CHUNK: groups.append(cur); cur = []
            cur.append(t)
        if cur: groups.append(cur)
        calls = []
        for g in groups:
            body = ''.join(split(t) if len(t) > CHUNK else t for t in g)
            name = "chunk_%d" % len(chunks); chunks.append((name, body)); calls.append(name + "(e)")
        return "(" + " + ".join(calls) + ")"
    # single term: split the longest parenthesised group inside it
    best, depth, st = None, 0, 0
    for i, ch in enumerate(e):
        if ch == '(':
            if depth == 0: st = i
            depth += 1
        elif ch == ')':
            depth -= 1
            if depth == 0 and (best is None or i - st > best[1] - best[0]): best = (st, i)
    if best is None or best[1] - best[0] < CHUNK // 2: return e
    inner = e[best[0]+1:best[1]]
    new = split(inner)
    return e[:best[0]+1] + new + e[best[1]:] if new != inner else e
# ---- set_particle: globals in dd; locals of set_particle become globals too
sp_body = "\n".join(src[s0+2:s1])
sp_body = common(sp_body)
sp_locals = re.findall(r'\bconst double (\w+)\s*=', sp_body)
sp_body = re.sub(r'\bconst double (\w+)\s*=', r'\1 =', sp_body)
sp_body = sp_body.replace("r0 = rp;", "")
sp_stmts = [s for s in statements(re.sub(r'/\*.*?\*/', '', sp_body, flags=re.S).replace('{', ' ').replace('}', ' '))]
# ---- OPsi4: head (r .. z), Legendre loop, post-loop statements, assembly
body = "\n".join(src[f0+2:put])
body = common(re.sub(r'/\*.*?\*/', '', body, flags=re.S))
i_for = body.index('for(int i=0;')
depth, j = 0, body.index('{', i_for)
for k in range(j, len(body)):
    if body[k] == '{': depth += 1
    elif body[k] == '}':
        depth -= 1
        if depth == 0: end_for = k + 1; break
loop = body[i_for:end_for]
post = body[end_for:]
head = body[:i_for]
arrays = []
for decl in re.findall(r'^\s*double\s+([^;=]+);', head, flags=re.M):
    arrays += [re.match(r'\s*(\w+)', p).group(1) for p in decl.split(',') if '[' in p]   # 'double Y;' is a scalar
loop_locals = set(re.findall(r'\bconst double (\w+)\s*=', loop))
post_stmts = statements(post)
post_names = [re.match(r'const double (\w+)\s*=', s).group(1) for s in post_stmts]
asm = "\n".join(src[put+1:f1])
asm = common(re.sub(r'/\*.*?\*/', '', asm, flags=re.S))
asm_stmts = [s for s in statements(asm) if not s.startswith('*OPsi4S_')]
asm_names = [re.match(r'const double (\w+)\s*=', s).group(1) for s in asm_stmts]
envs = ['r', 'theta', 'dr', 'X', 'Y', 'rho', 'R0', 'z'] + post_names + asm_names
env_sub = lambda t: subst(t, envs + arrays, 'e.')
# loop: arrays and env scalars -> e., dd types, Legendre/poch/pi in dd
loop = re.sub(r'\bconst double\b', 'const dd', loop)
loop = re.sub(r'\bgsl_sf_poch\(', 'poch_dd(', loop)
loop = re.sub(r'\bLegendreP\(', 'LegendreP_dd(', loop)
loop = re.sub(r'\bM_PI\b', 'dd_pi()', loop)
loop = subst(loop, [n for n in envs + arrays if n not in loop_locals], 'e.')
def assign(s):
    m_ = re.match(r'const double (\w+)\s*=(.*);$', s, flags=re.S)
    return m_.group(1), env_sub(m_.group(2))
# ---- emit
os.makedirs(OUT, exist_ok=True)
H = ["// esdd.hpp: generated by gen_split.py from kerr-circular-comoving_C.c (Barry Wardell and Sam Upton).",
     "// Double-double effective source O[Psi4]; do not edit, regenerate.", "#ifndef ESDD_HPP", "#define ESDD_HPP",
     '#include "dd.hpp"', '#include "legendre_dd.hpp"', "namespace esdd {",
     "extern dd " + ", ".join(gnames + sp_locals) + ";",
     "struct Env {", "  int m;", "  dd " + ", ".join(envs) + ";", "  dd " + ", ".join(a + "[9]" for a in arrays) + ";", "};"]
proto = []
files = {}
def emit(kind, code):
    lst = files.setdefault(kind, [[]])
    if sum(map(len, lst[-1])) + len(code) > FILE and lst[-1]: lst.append([])
    lst[-1].append(code)
# set_particle parts
part, parts_sp = [], []
for s in sp_stmts:
    part.append("  " + s + ";" if not s.endswith(';') else "  " + s)
    if sum(map(len, part)) > FILE // 2: parts_sp.append(part); part = []
if part: parts_sp.append(part)
for k, p in enumerate(parts_sp):
    proto.append("void setpart_%d();" % k); emit('setpart', "void setpart_%d(){\n%s\n}\n" % (k, "\n".join(p)))
# blocks: part 0 = head + loop
head_code = """void blocks_0(Env& e, double xr, double xtheta, double xy, int NSFLAG){
  const int m = e.m;
  e.r = dd(xr); e.theta = dd(xtheta);
  e.dr = e.r - r0;
  e.X = e.dr/B;
  if (NSFLAG) e.Y = NSFLAG > 0 ? -M*rho0*Sqrt(dd(xy)) : M*rho0*Sqrt(dd(xy));
  else        e.Y = -M*rho0*dd(std::cos(xtheta));
  e.rho = Sqrt(Power(e.X,2) + Power(e.Y,2));
  e.R0 = Sqrt(Power(e.rho,2) + Power(zc,2));
  e.z = (Power(e.rho,2) + Power(zc,2)/2.0)/(e.rho*e.R0);
  int mBlock, mp1, mm1;
%s
}
""" % loop
proto.append("void blocks_0(Env& e, double xr, double xtheta, double xy, int NSFLAG);"); emit('blocks', head_code)
part, nb = [], 1
for s in post_stmts:
    n_, ex = assign(s); part.append("  e.%s =%s;" % (n_, ex))
    if sum(map(len, part)) > FILE // 2:
        proto.append("void blocks_%d(Env& e);" % nb); emit('blocks', "void blocks_%d(Env& e){\n  const int m = e.m; (void)m;\n%s\n}\n" % (nb, "\n".join(part))); nb += 1; part = []
if part: proto.append("void blocks_%d(Env& e);" % nb); emit('blocks', "void blocks_%d(Env& e){\n  const int m = e.m; (void)m;\n%s\n}\n" % (nb, "\n".join(part))); nb += 1
# assembly
asm_lines = []
for s in asm_stmts:
    n_, ex = assign(s); asm_lines.append("  e.%s = %s;" % (n_, split(ex)))
for name, text in chunks:
    proto.append("dd %s(const Env& e);" % name); emit('chunk', "dd %s(const Env& e){\n  const int m = e.m; (void)m;\n  return %s;\n}\n" % (name, text))
H += proto + ["}", "#endif"]
open(os.path.join(OUT, "esdd.hpp"), "w").write("\n".join(H) + "\n")
hdr = '// generated by gen_split.py; do not edit\n#include "esdd.hpp"\n#include <cmath>\nnamespace esdd {\n'
nfiles = 0
for kind, lst in files.items():
    for k, codes in enumerate(lst):
        extra = ("dd " + ", ".join(gnames + sp_locals) + ";\n") if (kind == 'setpart' and k == 0) else ""
        open(os.path.join(OUT, "esdd_%s_%d.cpp" % (kind, k)), "w").write(hdr + extra + "\n".join(codes) + "}\n"); nfiles += 1
main = hdr.replace('#include "esdd.hpp"', '#include "esdd.hpp"\n#include "esdd_api.h"') + """void run_setpart(){
%s
}
void run(Env& e, double xr, double xtheta, double xy, int NSFLAG){
  blocks_0(e, xr, xtheta, xy, NSFLAG);
%s
  const int m = e.m; (void)m;
%s
}
}
extern "C" {
// Same arguments as effsource_init / effsource_set_particle / effsource_OPsi4S_m (kerr-circular-comoving_C.c);
// struct coordinate is passed by its members.
void effsource_dd_init(double mass, double spin){ esdd::M = dd(mass); esdd::a = dd(spin); }
void effsource_dd_set_particle(double rp){ esdd::run_setpart_rp(rp); }
void effsource_OPsi4S_m_dd(int m, double r, double theta, double y, int NSFLAG, double *OPsi4S_re, double *OPsi4S_im){
  esdd::Env e; e.m = m;
  esdd::run(e, r, theta, y, NSFLAG);
  *OPsi4S_re = (double) e.OPsi4R; *OPsi4S_im = (double) e.OPsi4I;
}
}
""" % ("\n".join("  setpart_%d();" % k for k in range(len(parts_sp))),
       "\n".join("  blocks_%d(e);" % k for k in range(1, nb)), "\n".join(asm_lines))
main = main.replace("void run_setpart(){", "void run_setpart_rp(double rp){\n  r0 = dd(rp);", 1)
open(os.path.join(OUT, "esdd_main.cpp"), "w").write(main)
print("globals %d (+%d set_particle locals), env %d, arrays %d, set_particle parts %d, block parts %d, chunks %d, files %d+main"
      % (len(gnames), len(sp_locals), len(envs), len(arrays), len(parts_sp), nb, len(chunks), nfiles))
