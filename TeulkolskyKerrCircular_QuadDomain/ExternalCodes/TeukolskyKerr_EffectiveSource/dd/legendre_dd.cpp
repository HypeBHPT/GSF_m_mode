// legendre_dd.cpp: P^m_l(z) = Gamma ratio * (z-1)^(m/2) (z+1)^(-m/2) ((1+z)/2)^(-b) 2F1(c-a, b; c; x)/Gamma(c),
// x = (z-1)/(z+1), a = -n, b = 1+n, c = 1+|m|, n = l or -(l+1). The regularised 2F1 has half-integer
// A = 1+|m|+n, B = 1+n and A + B - C = 1+2n = M >= 0 (logarithmic case):
//  x <= 1/2: direct series;
//  x >  1/2: Euler transformation (DLMF 15.8.1) to F(C-A, C-B; C; x) w^(-M), w = 1-x = 2/(z+1), then the
//            expansion about x = 1, DLMF 15.8.10 (as hype_2F1 of Barry's scalar code). Euler's constant
//            cancels in the digamma combination, so only psi + gamma is used (harmonic sums and -2 ln2).
#include "legendre_dd.hpp"
#include <cstdlib>
dd poch_dd(double x, int m){
  dd p(1.);
  if (m >= 0) for (int k = 0; k < m; k++) p *= dd(x + k);
  else for (int k = 1; k <= -m; k++) p /= dd(x - k);
  return p;
}
static dd gamma_half(double x){ // Gamma(x), x half-integer (positive or negative)
  dd g = Sqrt(dd_pi()); double y = 0.5;
  while (y < x){ g *= dd(y); y += 1.; }
  while (y > x){ y -= 1.; g /= dd(y); }
  return g;
}
static dd fact(int k){ dd f(1.); for (int i = 2; i <= k; i++) f *= dd((double)i); return f; }
static dd psig_int(int k){ dd h(0.); for (int i = 1; i < k; i++) h += 1./dd((double)i); return h; }         // psi(k) + gamma, k >= 1
static dd psig_half(double x){ dd h = -2.*dd_ln2(); for (double y = 0.5; y < x; y += 1.) h += 1./dd(y); return h; } // psi(x) + gamma, x = 1/2, 3/2, ...
static dd F2reg(double A, double B, int C, const dd& x, const dd& w){
  const double eps = 1e-34;
  if (x <= 0.5){
    dd s(1.), t(1.);
    for (int k = 0; k < 2000; k++){
      t = t * (dd(A + k)*dd(B + k)/(dd(C + k)*dd(k + 1.))) * x;   // ratio in dd: a double ratio would round every term
      s += t;
      if (std::fabs(t.hi) < eps*std::fabs(s.hi)) break;
    }
    return s / fact(C - 1);
  }
  const int M = (int)std::lround(A + B - C);
  const double a = C - A, b = C - B;               // F(a, b; a+b+M; x)
  dd s1(0.), mw = -w;
  { dd pa(1.), pb(1.), mwk(1.);
    for (int k = 0; k <= M - 1; k++){ s1 += pa*pb*fact(M - k - 1)/fact(k)*mwk; pa *= dd(a + k); pb *= dd(b + k); mwk *= mw; } }
  const dd lw = Log(w);
  dd s2(0.), t = 1./fact(M);                        // t = (a+M)_k (b+M)_k w^k / (k! (k+M)!)
  dd p1 = psig_int(1), p2 = psig_int(M + 1), p3 = psig_half(a + M), p4 = psig_half(b + M);
  for (int k = 0; k < 2000; k++){
    const dd term = t * (lw - p1 - p2 + p3 + p4);
    s2 += term;
    if (k > 2 && std::fabs(term.hi) < eps*std::fabs(s2.hi)) break;
    t = t * (dd(a + M + k)*dd(b + M + k)/(dd(k + 1.)*dd(k + M + 1.))) * w;
    p1 += 1./dd(k + 1.); p2 += 1./dd(k + M + 1.); p3 += 1./dd(a + M + k); p4 += 1./dd(b + M + k);
  }
  const dd F = s1/(gamma_half(a + M)*gamma_half(b + M)) - Power(mw, M)*s2/(gamma_half(a)*gamma_half(b));
  return F * Power(w, -M);
}
dd LegendreP_dd(double l, int m, const dd& z){
  const double n = l < 0 ? -(l+1) : l; const int mm = std::abs(m);
  const dd x = (z - 1.)/(z + 1.), w = 2./(z + 1.);
  const dd F = F2reg(1 + mm + n, 1 + n, 1 + mm, x, w);
  const double b = 1 + n;
  if (m >= 0) return poch_dd(n - m + 1, 2*m) * Power(z - 1., m/2.) * Power(z + 1., -m/2.) * Power((1. + z)/2., -b) * F;
  return Power(z - 1., -m/2.) * Power(z + 1., m/2.) * Power((1. + z)/2., -b) * F;
}
