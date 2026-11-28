// dd.hpp: minimal double-double arithmetic (value = hi + lo, ~32 significant digits), portable C++,
// no external library. Operators are out of line (dd.cpp) to keep the compile memory of the large
// generated expressions low.
#ifndef DD_HPP
#define DD_HPP
#include <cmath>
struct dd {
  double hi, lo;
  dd() : hi(0), lo(0) {}
  dd(double x) : hi(x), lo(0) {}
  dd(double h, double l) : hi(h), lo(l) {}
  explicit operator double() const { return hi + lo; }
  dd& operator+=(const dd& b); dd& operator-=(const dd& b); dd& operator*=(const dd& b); dd& operator/=(const dd& b);
};
dd operator+(const dd&, const dd&); dd operator+(const dd&, double); dd operator+(double, const dd&);
dd operator-(const dd&, const dd&); dd operator-(const dd&, double); dd operator-(double, const dd&);
dd operator*(const dd&, const dd&); dd operator*(const dd&, double); dd operator*(double, const dd&);
dd operator/(const dd&, const dd&); dd operator/(const dd&, double); dd operator/(double, const dd&);
dd operator-(const dd&);
inline dd operator+(const dd& a){ return a; }
bool operator<(const dd&, const dd&); bool operator<=(const dd&, double);
dd Power(const dd& x, double y);   // y integer or half-integer
dd Sqrt(const dd& x);
dd Exp(const dd& x);
dd Log(const dd& x);
dd dd_pi();
dd dd_ln2();
inline double Power(double x, double y){ return std::pow(x, y); }
inline double Sqrt(double x){ return std::sqrt(x); }
#endif
