// dd.cpp: double-double operations (Dekker/Knuth error-free transformations with fma)
#include "dd.hpp"
#include <cstdio>
#include <cstdlib>
static inline dd two_sum(double a, double b){ double s = a + b, bb = s - a, e = (a - (s - bb)) + (b - bb); return dd(s, e); }
static inline dd quick_two_sum(double a, double b){ double s = a + b; return dd(s, b - (s - a)); }
dd operator+(const dd& a, const dd& b){ dd s = two_sum(a.hi, b.hi), t = two_sum(a.lo, b.lo); s.lo += t.hi; s = quick_two_sum(s.hi, s.lo); s.lo += t.lo; return quick_two_sum(s.hi, s.lo); }
dd operator+(const dd& a, double b){ dd s = two_sum(a.hi, b); s.lo += a.lo; return quick_two_sum(s.hi, s.lo); }
dd operator+(double a, const dd& b){ return b + a; }
dd operator-(const dd& a){ return dd(-a.hi, -a.lo); }
dd operator-(const dd& a, const dd& b){ return a + (-b); }
dd operator-(const dd& a, double b){ return a + (-b); }
dd operator-(double a, const dd& b){ return (-b) + a; }
dd operator*(const dd& a, const dd& b){ double p = a.hi*b.hi, e = std::fma(a.hi, b.hi, -p); e += a.hi*b.lo + a.lo*b.hi; return quick_two_sum(p, e); }
dd operator*(const dd& a, double b){ double p = a.hi*b, e = std::fma(a.hi, b, -p); e += a.lo*b; return quick_two_sum(p, e); }
dd operator*(double a, const dd& b){ return b*a; }
dd operator/(const dd& a, const dd& b){ double q1 = a.hi/b.hi; dd r = a - q1*b; double q2 = r.hi/b.hi; r = r - q2*b; double q3 = r.hi/b.hi; return quick_two_sum(q1, q2) + q3; }
dd operator/(const dd& a, double b){ return a/dd(b); }
dd operator/(double a, const dd& b){ return dd(a)/b; }
dd& dd::operator+=(const dd& b){ *this = *this + b; return *this; }
dd& dd::operator-=(const dd& b){ *this = *this - b; return *this; }
dd& dd::operator*=(const dd& b){ *this = *this * b; return *this; }
dd& dd::operator/=(const dd& b){ *this = *this / b; return *this; }
bool operator<(const dd& a, const dd& b){ return a.hi < b.hi || (a.hi == b.hi && a.lo < b.lo); }
bool operator<=(const dd& a, double b){ return a.hi < b || (a.hi == b && a.lo <= 0); }
dd Sqrt(const dd& x){ if (x.hi <= 0) return dd(0.); double s = std::sqrt(x.hi); dd r(s); return r + (x - r*r)/(2.*r); }
static dd powi(dd x, long k){ if (k < 0) return dd(1.)/powi(x, -k); dd r(1.); while (k){ if (k & 1) r = r*x; x = x*x; k >>= 1; } return r; }
dd Power(const dd& x, double y){
  if (y == std::floor(y)) return powi(x, (long)y);
  if (2*y == std::floor(2*y)) return powi(Sqrt(x), (long)(2*y));
  fprintf(stderr, "dd Power: exponent %g is not an integer or half-integer\n", y); abort();
}
dd dd_pi(){ return dd(3.141592653589793116, 1.224646799147353207e-16); }
dd dd_ln2(){ return dd(6.931471805599452862e-01, 2.319046813846299558e-17); }
dd Exp(const dd& x){ // exp(x) = 2^k exp(r)^(2^8), |r| <= ln2/2^9, Taylor to r^12
  const double k = std::nearbyint(x.hi/dd_ln2().hi);
  dd r = (x - dd_ln2()*k) / 256.;
  dd s(1.), t(1.);
  for (int i = 1; i <= 12; i++){ t = t*r/(double)i; s += t; }
  for (int i = 0; i < 8; i++) s = s*s;
  return dd(std::ldexp(s.hi, (int)k), std::ldexp(s.lo, (int)k));
}
dd Log(const dd& x){ // one Newton step from the double log: y + (x exp(-y) - 1)
  const double y = std::log(x.hi);
  return dd(y) + (x*Exp(dd(-y)) - 1.);
}
