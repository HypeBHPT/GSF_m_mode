/*******************************************************************************
 * Copyright (C) 2025 Barry Wardell and Sam Upton
 ******************************************************************************/

// Header of kerr-circular-comoving_C.c (double-precision puncture and effective source for Psi4),
// from TeukolskyKerrCircular_BradCode/ANSORG_2D_QuadDomain/puncture_tests/. Changed in this copy:
// struct coordinate is defined here (members as in Brad's ctypes.h) and the _exactLeg prototypes
// (Brad's test variant) are removed.

#ifndef EFFSOURCE_COMOVING_C_H
#define EFFSOURCE_COMOVING_C_H

#include <stdio.h>
#include <string.h>
#define _USE_MATH_DEFINES
#include <math.h>
#include <gsl/gsl_sf.h>

/* Field point: Boyer-Lindquist (t, r, theta, phi). If NSFLAG != 0 the comoving Y is taken from y = cos^2(theta)
   (NSFLAG > 0: north, Y = -M rho0 sqrt(y); NSFLAG < 0: south) in effsource_Psi4S_m and effsource_OPsi4S_m;
   effsource_Psi4S_m_derivs always uses theta (Y = -M rho0 cos(theta)). */
struct coordinate {
	double t;
	double r;
	double theta;
	double phi;
	double y;
	int NSFLAG;
};

#ifdef __cplusplus
extern "C" {
#endif

	void effsource_init(double mass, double spin);
	void effsource_set_particle(double rp);

	void effsource_Psi4S_m(int m, struct coordinate x, double* Psi4S_re, double* Psi4S_im);
	void effsource_OPsi4S_m(int m, struct coordinate x, double* OPsi4S_re, double* OPsi4S_im);
	void effsource_Psi4S_m_derivs(int m, struct coordinate x,
		double* dPsi4SdX_re, double* dPsi4SdX_im, double* dPsi4SdY_re, double* dPsi4SdY_im);

#ifdef __cplusplus
}
#endif

#endif // EFFSOURCE_COMOVING_C_H
