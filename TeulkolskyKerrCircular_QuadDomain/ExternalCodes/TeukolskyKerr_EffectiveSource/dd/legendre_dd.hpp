// Associated Legendre function P^m_l(z), z > 1, l half-integer, m integer, in double-double (no external
// library); same definition as LegendreP of kerr-circular-comoving_C.c (Barry Wardell and Sam Upton).
#ifndef LEGENDRE_DD_HPP
#define LEGENDRE_DD_HPP
#include "dd.hpp"
dd LegendreP_dd(double l, int m, const dd& z);
dd poch_dd(double x, int m);       // Gamma(x+m)/Gamma(x), x half-integer, m integer (replaces gsl_sf_poch)
#endif
