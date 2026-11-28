#include "Solve_PDE.h"
#include "effsource_comoving_C.h"
#include "esdd_api.h"
#include <gsl/gsl_errno.h>
//-------------------------------------------------------------------------------------------------------
// Puncture and effective source for s = -2 (Barry Wardell and Sam Upton; ExternalCodes/TeukolskyKerr_EffectiveSource).
//
// Their code gives, for the m-mode (normalised as in Ref. 7: no 1/(2 pi)) at Boyer-Lindquist (r, theta):
//   the puncture psi4_P and its derivatives in the comoving coordinates X = (r - r0)/B, Y = -M rho0 cos(theta)
//   (double precision, kerr-circular-comoving_C.c), and the effective source O[psi4_P] (double-double, dd/).
// The hyperboloidal field of this code is Psi/Z with Psi = zeta^4 psi4, zeta = r - i a x, x = cos(theta), and Z of
// func_Z (north: x = sqrt(y), south: x = -sqrt(y)). The even and odd fields are
//   f_E = (f_N + f_S)/2,   f_O = (f_N - f_S)/(2 sqrt(y)).
// The source of the field equations, F = A[phi] - S, is S = -A[phi_P] = SOURCE_FAC * zeta^4 O[psi4_P]/Z
// (SOURCE_FAC fixed by the ring test, Puncture_Ring_Test).
//
// Sampling (Gauss in chi_1 avoids y = 0, where the odd split is 0/0):
//   - puncture on the D1-D2 interface (chi_2 = 1): Gauss grid in chi_1 (N1_PuncSeff), 1D Chebyshev coefficients
//     of phi_P, d phi_P/d sigma, d phi_P/d y (used by the jump conditions in FieldEqs.c);
//   - effective source: on the D2 grid of the solver along chi_2 (no interpolation; N2_PuncSeff = N2), and along
//     chi_1 on a Gauss grid, interpolated to the Lobatto nodes (the source is smooth in chi_1).
//-------------------------------------------------------------------------------------------------------
#define SOURCE_FAC(Sigma) (2.*(Sigma))   // S = -A[phi_P]: A[phi_P] = -2 Sigma zeta^4 O[psi4_P]/Z (ring test)

typedef struct PUNC_SAMPLE{
	double complex PE, PO, PE_s, PO_s, PE_y, PO_y, SE, SO;
} punc_sample;
//-------------------------------------------------------------------------------------------------------
static void puncture_at(parameters *par, double chi_1, double chi_2, int derivs, int source, punc_sample *out){
	// Even/odd hyperboloidal puncture (and d/dsigma, d/dy if derivs) and source (if source) at (chi_1, chi_2) of D2
	int m = (*par).m, NS;
	double a = (*par).a_over_M, r0 = (*par).r0_over_M, alpha = a/sqrt(r0), B = sqrt((sqr(alpha) + r0 - 2.)/r0),
		   r, dr_dsigma;
	func_derivs_2D sigma, y;
	double complex F[2], Fs[2], Fy[2], S[2];

	get_sigma(par, (*par).Dom_ptcl, chi_1, chi_2, &sigma);
	get_y(par, (*par).Dom_ptcl, chi_1, chi_2, &y);
	if( !(y.d0 > 0.) ){
		fprintf(stderr, "Error in puncture_at: y = %3.15e <= 0 at (chi_1, chi_2) = (%3.15e, %3.15e); the even/odd split needs y > 0\n", y.d0, chi_1, chi_2);
		exit(1);
	}
	func_r_of_sigma(par, sigma.d0, &r, &dr_dsigma);

	for(int k=0; k<2; k++){
		NS = k==0 ? 1 : -1;
		double x = NS*sqrt(y.d0), theta = acos(x), pr, pi;
		struct coordinate c = {.t = 0., .r = r, .theta = theta, .phi = 0., .y = y.d0, .NSFLAG = NS};
		double complex zeta = r - I*a*x, zeta3 = zeta*zeta*zeta, zeta4 = zeta3*zeta, psi4, Z, dlnZ_dsigma, dlnZ_dy;

		func_Z(par, sigma.d0, y.d0, NS, &Z, &dlnZ_dsigma, &dlnZ_dy);
		effsource_Psi4S_m(m, c, &pr, &pi);
		psi4 = pr + I*pi;
		F[k] = zeta4*psi4/Z;

		if(derivs){
			double dXr, dXi, dYr, dYi;
			effsource_Psi4S_m_derivs(m, c, &dXr, &dXi, &dYr, &dYi);
			double complex dpsi4_dr = (dXr + I*dXi)/B,              // X = (r - r0)/B
						   dpsi4_dx = -r0*(dYr + I*dYi),            // Y = -M rho0 x, rho0 = r0/M (M = 1)
						   dPsi_dsigma = (4.*zeta3*psi4 + zeta4*dpsi4_dr)*dr_dsigma,
						   dPsi_dy = (-4.*I*a*zeta3*psi4 + zeta4*dpsi4_dx)/(2.*x);   // x^2 = y
			Fs[k] = dPsi_dsigma/Z - F[k]*dlnZ_dsigma;
			Fy[k] = dPsi_dy/Z - F[k]*dlnZ_dy;
		}
		if(source){
			double orr, oi, Sigma = sqr(r) + sqr(a*x);
			effsource_OPsi4S_m_dd(m, r, theta, y.d0, NS, &orr, &oi);
			S[k] = SOURCE_FAC(Sigma)*zeta4*(orr + I*oi)/Z;
		}
	}
	double sq = sqrt(y.d0);
	(*out).PE = 0.5*(F[0] + F[1]);
	(*out).PO = 0.5*(F[0] - F[1])/sq;
	if(derivs){
		(*out).PE_s = 0.5*(Fs[0] + Fs[1]);
		(*out).PO_s = 0.5*(Fs[0] - Fs[1])/sq;
		(*out).PE_y = 0.5*(Fy[0] + Fy[1]);
		(*out).PO_y = 0.5*(Fy[0] - Fy[1])/sq - 0.25*(F[0] - F[1])/(sq*y.d0);
	}
	if(source){
		(*out).SE = 0.5*(S[0] + S[1]);
		(*out).SO = 0.5*(S[0] - S[1])/sq;
	}
	return;
}
//-------------------------------------------------------------------------------------------------------
static void chi1_lines_to_grid(parameters *par, int field, double complex **line_vals, double **Re_grid, double **Im_grid){
	// line_vals[j2][i1]: values on the Gauss grid in chi_1 for each chi_2 node j2 of D2 -> Lobatto nodes of D2
	int iDom = (*par).Dom_ptcl, N1 = (*par).N1[iDom], N2 = (*par).N2[iDom], N1g = (*par).N1_PuncSeff;
	double *re = dvector(0, N1g), *im = dvector(0, N1g), *cre = dvector(0, N1g), *cim = dvector(0, N1g);
	(void) field;
	for(int j2=0; j2<=N2; j2++){
		for(int i1=0; i1<=N1g; i1++){ re[i1] = creal(line_vals[j2][i1]); im[i1] = cimag(line_vals[j2][i1]); }
		Chebyshev_Coefficients(re, cre, N1g, (*par).grid_1_PuncSeff);
		Chebyshev_Coefficients(im, cim, N1g, (*par).grid_1_PuncSeff);
		for(int j1=0; j1<=N1; j1++){
			Re_grid[j1][j2] = Clenshaw_Chebyshev(cre, N1g, (*par).grid_chi_1[iDom][j1]);
			Im_grid[j1][j2] = Clenshaw_Chebyshev(cim, N1g, (*par).grid_chi_1[iDom][j1]);
		}
	}
	free_dvector(re, 0, N1g); free_dvector(im, 0, N1g); free_dvector(cre, 0, N1g); free_dvector(cim, 0, N1g);
}
//-------------------------------------------------------------------------------------------------------
static void sample_D2_lines(parameters *par, int source, double complex **PE, double complex **PO, double complex **SE, double complex **SO){
	// Puncture (and source) on the Gauss grid in chi_1 for every chi_2 node of the D2 solver grid
	int iDom = (*par).Dom_ptcl, N2 = (*par).N2[iDom], N1g = (*par).N1_PuncSeff;
	#pragma omp parallel for collapse(2) schedule(dynamic)
	for(int j2=0; j2<=N2; j2++){
		for(int i1=0; i1<=N1g; i1++){
			punc_sample p;
			puncture_at(par, get_grid((*par).grid_1_PuncSeff, i1, N1g), (*par).grid_chi_2[iDom][j2], 0, source, &p);
			PE[j2][i1] = p.PE; PO[j2][i1] = p.PO;
			if(source){ SE[j2][i1] = p.SE; SO[j2][i1] = p.SO; }
		}
	}
}
//-------------------------------------------------------------------------------------------------------
static double complex **cmatrix_alloc(int n1, int n2){
	double complex **a = (double complex **) malloc((size_t)(n1+1)*sizeof(double complex *));
	for(int i=0; i<=n1; i++) a[i] = (double complex *) malloc((size_t)(n2+1)*sizeof(double complex));
	return a;
}
static void cmatrix_free(double complex **a, int n1){
	for(int i=0; i<=n1; i++) free(a[i]);
	free(a);
}
//-------------------------------------------------------------------------------------------------------
void get_Puncture_EffectiveSource(parameters *par){
	int iDom = (*par).Dom_ptcl, N1 = (*par).N1[iDom], N2 = (*par).N2[iDom], N1g = (*par).N1_PuncSeff;
	double t0 = omp_get_wtime();

	if( (*par).N2_PuncSeff != N2 || strcmp((*par).grid_2_PuncSeff, (*par).grid_2[iDom]) != 0 ){
		fprintf(stderr, "Error in get_Puncture_EffectiveSource: the source is evaluated on the D2 grid along chi_2 (N2_PuncSeff = %d, grid %s; D2: N2 = %d, grid %s)\n",
			(*par).N2_PuncSeff, (*par).grid_2_PuncSeff, N2, (*par).grid_2[iDom]);
		exit(1);
	}
	if( N1g < N1 )
		fprintf((*par).fout, "WARNING: N1_PuncSeff = %d < N1 = %d (Gauss samples in chi_1 for the puncture and source)\n", N1g, N1);

	gsl_set_error_handler_off(); // GSL special functions in kerr-circular-comoving_C.c: return their best value
	effsource_init(1., (*par).a_over_M);
	effsource_set_particle((*par).r0_over_M);
	effsource_dd_init(1., (*par).a_over_M);
	effsource_dd_set_particle((*par).r0_over_M);

	//Puncture and its derivatives on the D1-D2 interface (chi_2 = 1): 1D Chebyshev coefficients in chi_1
	double *v[12], **c[12] = {&(*par).Re_E_cheb_phi_Punc, &(*par).Im_E_cheb_phi_Punc, &(*par).Re_O_cheb_phi_Punc, &(*par).Im_O_cheb_phi_Punc,
							  &(*par).Re_E_cheb_phi_Punc_sigma, &(*par).Im_E_cheb_phi_Punc_sigma, &(*par).Re_O_cheb_phi_Punc_sigma, &(*par).Im_O_cheb_phi_Punc_sigma,
							  &(*par).Re_E_cheb_phi_Punc_y, &(*par).Im_E_cheb_phi_Punc_y, &(*par).Re_O_cheb_phi_Punc_y, &(*par).Im_O_cheb_phi_Punc_y};
	for(int k=0; k<12; k++){ v[k] = dvector(0, N1g); *c[k] = dvector(0, N1g); }
	#pragma omp parallel for schedule(dynamic)
	for(int i1=0; i1<=N1g; i1++){
		punc_sample p;
		puncture_at(par, get_grid((*par).grid_1_PuncSeff, i1, N1g), 1., 1, 0, &p);
		double complex f[6] = {p.PE, p.PO, p.PE_s, p.PO_s, p.PE_y, p.PO_y};
		for(int q=0; q<6; q++){ v[2*q][i1] = creal(f[q]); v[2*q+1][i1] = cimag(f[q]); }
	}
	for(int k=0; k<12; k++){ Chebyshev_Coefficients(v[k], *c[k], N1g, (*par).grid_1_PuncSeff); free_dvector(v[k], 0, N1g); }

	//Effective source on the D2 grid
	double complex **PE = cmatrix_alloc(N2, N1g), **PO = cmatrix_alloc(N2, N1g), **SE = cmatrix_alloc(N2, N1g), **SO = cmatrix_alloc(N2, N1g);
	sample_D2_lines(par, 1, PE, PO, SE, SO);
	(*par).Re_E_Seff_grid = dmatrix(0, N1, 0, N2); (*par).Im_E_Seff_grid = dmatrix(0, N1, 0, N2);
	(*par).Re_O_Seff_grid = dmatrix(0, N1, 0, N2); (*par).Im_O_Seff_grid = dmatrix(0, N1, 0, N2);
	chi1_lines_to_grid(par, 0, SE, (*par).Re_E_Seff_grid, (*par).Im_E_Seff_grid);
	chi1_lines_to_grid(par, 1, SO, (*par).Re_O_Seff_grid, (*par).Im_O_Seff_grid);
	cmatrix_free(PE, N2); cmatrix_free(PO, N2); cmatrix_free(SE, N2); cmatrix_free(SO, N2);

	fprintf((*par).fout, "Puncture and effective source: %d interface points, %d x %d source points (x2 hemispheres), %3.3e s\n",
		N1g+1, N2+1, N1g+1, omp_get_wtime() - t0);
	return;
}
//-------------------------------------------------------------------------------------------------------
void Puncture_Ring_Test(parameters *par){
	// rho_min > 0 (D2 is an annulus around the particle): the puncture is smooth there, so the operator of the
	// field equations applied to it (spectral derivatives) must give A[phi_P] = -S. Prints max |A[phi_P] + S|.
	int iDom = (*par).Dom_ptcl, N1 = (*par).N1[iDom], N2 = (*par).N2[iDom], N1g = (*par).N1_PuncSeff, ntotal = (*par).Ntotal + 1;
	double *X = dvector(0, (*par).Ntotal), **g[4];
	double complex **PE = cmatrix_alloc(N2, N1g), **PO = cmatrix_alloc(N2, N1g);
	for(int k=0; k<4; k++) g[k] = dmatrix(0, N1, 0, N2);
	fill0_dvector(X, 0, ntotal);
	sample_D2_lines(par, 0, PE, PO, NULL, NULL);
	chi1_lines_to_grid(par, 0, PE, g[0], g[1]);
	chi1_lines_to_grid(par, 1, PO, g[2], g[3]);
	for(int j2=0; j2<=N2; j2++) for(int j1=0; j1<=N1; j1++) for(int k=0; k<4; k++) X[Index(par, iDom, k, j1, j2)] = g[k][j1][j2];

	derivs_2D W;
	allocate_derivs_2D(&W, ntotal);
	copy_X_to_W(par, X, W);
	Get_Derivatives(par, W);
	double resE = 0., resO = 0., AE = 0., AO = 0., SEm = 0., SOm = 0.;
	int jE1 = 0, jE2 = 0;
	for(int j2=0; j2<=N2; j2++){
		for(int j1=0; j1<=N1; j1++){
			complex_derivs_2D phiE, phiO;
			double complex S_E, S_O, A_E, A_O;
			get_ComplexField(par, Index(par, iDom, 0, j1, j2), Index(par, iDom, 1, j1, j2), W, &phiE);
			get_ComplexField(par, Index(par, iDom, 2, j1, j2), Index(par, iDom, 3, j1, j2), W, &phiO);
			A_E = Diff_OperatorE(par, phiE, phiO, iDom, j1, j2);
			A_O = Diff_OperatorO(par, phiE, phiO, iDom, j1, j2);
			HyperboloidalEffectiveSource(par, iDom, j1, j2, &S_E, &S_O);
			if(cabs(A_E + S_E) > resE){ resE = cabs(A_E + S_E); jE1 = j1; jE2 = j2; }
			resO = fmax(resO, cabs(A_O + S_O));
			AE = fmax(AE, cabs(A_E)); AO = fmax(AO, cabs(A_O)); SEm = fmax(SEm, cabs(S_E)); SOm = fmax(SOm, cabs(S_O));
		}
	}
	fprintf((*par).fout, "Ring test (rho_min = %g, N1 = %d, N2 = %d, N1_PuncSeff = %d): max|A_E + S_E| = %3.3e (max|A_E| = %3.3e, max|S_E| = %3.3e, worst node j1 = %d, j2 = %d); max|A_O + S_O| = %3.3e (max|A_O| = %3.3e, max|S_O| = %3.3e)\n",
		(*par).rho_min, N1, N2, N1g, resE, AE, SEm, jE1, jE2, resO, AO, SOm);

	free_derivs_2D(&W, ntotal);
	for(int k=0; k<4; k++) free_dmatrix(g[k], 0, N1, 0, N2);
	cmatrix_free(PE, N2); cmatrix_free(PO, N2);
	free_dvector(X, 0, (*par).Ntotal);
	return;
}
//-------------------------------------------------------------------------------------------------------
static double Flux_Scri(parameters *par, double ***cD0, int Nq){
	// Energy flux to infinity of the m-mode (Ref. 7, Eq. 116; m-modes without 1/(2 pi)), units (mu/M)^2:
	//   Edot = 1/(8 pi^2 w^2) Int_{-1}^{1} |lim r psi4_m|^2 dx,   w = m Omega_phi,
	// with r psi4 = r Z phi/zeta^4 at sigma -> 0 (phi = psi_E + x psi_O from the D0 solution at chi_1 = -1;
	// r |Z|/|zeta|^4 from func_Z at sigma = 1e-10). Gauss-Chebyshev quadrature in x (Nq + 1 nodes, no node at the
	// poles or, for odd Nq, at x = 0).
	int D0 = (*par).Dom_scri, N1 = (*par).N1[D0], N2 = (*par).N2[D0];
	double w = (*par).m*(*par).M_Omega0, a = (*par).a_over_M, sig = 1e-10, r, dr, *Int = dvector(0, Nq), sum = 0.;
	func_r_of_sigma(par, sig, &r, &dr);
	Chebyshev_Integration_Vector_Gauss(Nq, Int);
	for(int j=0; j<=Nq; j++){
		double x = cos(Pi*(j + 0.5)/(Nq + 1)), y = x*x, chi_2 = 2.*y - 1.;   // D0: y = (1 + chi_2)/2
		int NS = x >= 0. ? 1 : -1;
		double complex Z, dlnZs, dlnZy, zeta = r - I*a*x,
			psiE = Clenshaw_Chebyshev_2D(cD0[0], N1, N2, -1., chi_2) + I*Clenshaw_Chebyshev_2D(cD0[1], N1, N2, -1., chi_2),
			psiO = Clenshaw_Chebyshev_2D(cD0[2], N1, N2, -1., chi_2) + I*Clenshaw_Chebyshev_2D(cD0[3], N1, N2, -1., chi_2);
		func_Z(par, sig, y, NS, &Z, &dlnZs, &dlnZy);
		double G = r*cabs(Z)/pow(cabs(zeta), 4);
		sum += Int[j]*sqr(G*cabs(psiE + x*psiO));
	}
	free_dvector(Int, 0, Nq);
	return sum/(8.*Pi*Pi*w*w);
}
//-------------------------------------------------------------------------------------------------------
static double Flux_Scri_Projection(parameters *par, double ***cD0, int Nq, int nmax, int *n_used){
	// Same flux by Parseval in the orthonormal basis e_n = (1-x)^(al/2) (1+x)^(be/2) P_n^(al,be)(x)/sqrt(h_n) of L2[-1,1]
	// (spin-weighted spherical harmonics, al = delta2 = |m+s|, be = delta1 = |m-s|). With r psi4 = L0 K(x) phi,
	// K = ((1+x)/2)^(-be/2) ((1-x)/2)^(-al/2) (axis factor of func_Z) and |L0| = lim r|Z|/(|zeta|^4 K), the pole factors
	// cancel:  c_n = L0 2^((al+be)/2)/sqrt(h_n) Int phi(x) P_n^(al,be)(x) dx  (regular integrand, Gauss-Chebyshev),
	// Edot = sum_n |c_n|^2/(8 pi^2 w^2). For large |m| this avoids the round-off amplification of the direct integral.
	int D0 = (*par).Dom_scri, N1 = (*par).N1[D0], N2 = (*par).N2[D0], m = (*par).m, s = (*par).spin;
	double al = abs(m + s), be = abs(m - s), w = m*(*par).M_Omega0, a = (*par).a_over_M, sig = 1e-10, r, dr,
		   *Int = dvector(0, Nq), L0, sum = 0.;
	double complex *cn = (double complex *) calloc((size_t)(nmax+1), sizeof(double complex));
	func_r_of_sigma(par, sig, &r, &dr);
	{ double x = 0.3, y = x*x; double complex Z, d1, d2, zeta = r - I*a*x;
	  func_Z(par, sig, y, 1, &Z, &d1, &d2);
	  L0 = r*cabs(Z)/pow(cabs(zeta), 4) / (pow(0.5*(1. + x), -0.5*be)*pow(0.5*(1. - x), -0.5*al)); }
	Chebyshev_Integration_Vector_Gauss(Nq, Int);
	for(int j=0; j<=Nq; j++){
		double x = cos(Pi*(j + 0.5)/(Nq + 1)), chi_2 = 2.*x*x - 1., Pm2 = 0., Pm1 = 1., P;
		double complex phi = Clenshaw_Chebyshev_2D(cD0[0], N1, N2, -1., chi_2) + I*Clenshaw_Chebyshev_2D(cD0[1], N1, N2, -1., chi_2)
						   + x*(Clenshaw_Chebyshev_2D(cD0[2], N1, N2, -1., chi_2) + I*Clenshaw_Chebyshev_2D(cD0[3], N1, N2, -1., chi_2));
		for(int n=0; n<=nmax; n++){   // Jacobi P_n^(al,be)(x) by the three-term recurrence
			if(n == 0) P = 1.;
			else if(n == 1) P = (al + 1.) + (al + be + 2.)*0.5*(x - 1.);
			else{
				double c2 = 2.*n + al + be;
				P = ((c2 - 1.)*(c2*(c2 - 2.)*x + al*al - be*be)*Pm1 - 2.*(n + al - 1.)*(n + be - 1.)*c2*Pm2)/(2.*n*(n + al + be)*(c2 - 2.));
			}
			cn[n] += Int[j]*phi*P;
			Pm2 = Pm1; Pm1 = P;
		}
	}
	*n_used = nmax;
	for(int n=0; n<=nmax; n++){
		double lh = (al + be + 1.)*log(2.) - log(2.*n + al + be + 1.) + lgamma(n + al + 1.) + lgamma(n + be + 1.) - lgamma(n + al + be + 1.) - lgamma(n + 1.);
		double t = sqr(L0*pow(2., 0.5*(al + be))*cabs(cn[n]))/exp(lh);
		sum += t;
		if(n > 4 && t < 1e-17*sum){ *n_used = n; break; }
	}
	free(cn); free_dvector(Int, 0, Nq);
	return sum/(8.*Pi*Pi*w*w);
}
//-------------------------------------------------------------------------------------------------------
void Check_Solution_Puncture(parameters *par, double *X){
	// After the solve (TEST_Func_FLAG = 0):
	//  1. continuity of the retarded field across the D1-D2 interface between the collocation points:
	//     max over 101 chi_1 points of |phi_D1(chi_1, -1) - phi_D2(chi_1, +1) - phi_P(chi_1)| (2D Chebyshev interpolants);
	//  2. the field at future null infinity (D0, chi_1 = -1, sigma = 0) on 41 points in chi_2, written to
	//     data/<SimName>/Scri_Field.dat (columns: chi_2, y, Re/Im psi_E, Re/Im psi_O).
	int D1 = (*par).Dom_bulk, D2 = (*par).Dom_ptcl, D0 = (*par).Dom_scri, doms[3] = {D0, D1, D2};
	double **c[nDom][nFields];
	for(int k=0; k<3; k++){
		int iDom = doms[k], N1 = (*par).N1[iDom], N2 = (*par).N2[iDom];
		double **v = dmatrix(0, N1, 0, N2);
		for(int iF=0; iF<nFields; iF++){
			for(int j1=0; j1<=N1; j1++) for(int j2=0; j2<=N2; j2++) v[j1][j2] = X[Index(par, iDom, iF, j1, j2)];
			c[iDom][iF] = dmatrix(0, N1, 0, N2);
			Chebyshev_Coefficients_2D(v, c[iDom][iF], N1, (*par).grid_1[iDom], N2, (*par).grid_2[iDom]);
		}
		free_dmatrix(v, 0, N1, 0, N2);
	}
	double *cP[nFields] = {(*par).Re_E_cheb_phi_Punc, (*par).Im_E_cheb_phi_Punc, (*par).Re_O_cheb_phi_Punc, (*par).Im_O_cheb_phi_Punc};
	double jump = 0., scale = 0., dcoord = 0.;
	int nk = 101;
	for(int k=0; k<nk; k++){
		double chi_1 = cos(M_PI*(k + 0.5)/nk);
		func_derivs_2D s1, y1, s2, y2;
		get_sigma(par, D1, chi_1, -1., &s1); get_y(par, D1, chi_1, -1., &y1);
		get_sigma(par, D2, chi_1,  1., &s2); get_y(par, D2, chi_1,  1., &y2);
		dcoord = fmax(dcoord, fabs(s1.d0 - s2.d0) + fabs(y1.d0 - y2.d0));
		for(int iF=0; iF<nFields; iF++){
			double f1 = Clenshaw_Chebyshev_2D(c[D1][iF], (*par).N1[D1], (*par).N2[D1], chi_1, -1.),
				   f2 = Clenshaw_Chebyshev_2D(c[D2][iF], (*par).N1[D2], (*par).N2[D2], chi_1,  1.),
				   fP = Clenshaw_Chebyshev(cP[iF], (*par).N1_PuncSeff, chi_1);
			jump = fmax(jump, fabs(f1 - f2 - fP));
			scale = fmax(scale, fabs(f1));
		}
	}
	fprintf((*par).fout, "Interface D1-D2 (101 points between the nodes): max|phi_D1 - phi_D2 - phi_P| = %3.3e (max|phi_D1| = %3.3e; coordinate mismatch %3.1e)\n", jump, scale, dcoord);

	if((*par).m != 0){
		int n1, n2;
		double Ep1 = Flux_Scri_Projection(par, c[D0], 255, 80, &n1), Ep2 = Flux_Scri_Projection(par, c[D0], 511, 80, &n2);
		fprintf((*par).fout, "Flux at scri: Edot_inf = %3.15e (projection, 256 Gauss points, n <= %d), %3.15e (512 points, n <= %d); direct integral: %3.15e (64 points), %3.15e (128 points)\n",
			Ep1, n1, Ep2, n2, Flux_Scri(par, c[D0], 63), Flux_Scri(par, c[D0], 127));
	}

	char fn[1000];
	sprintf(fn, "data/%s/Scri_Field.dat", (*par).SimName);
	FILE *fp = fopen(fn, "w");
	fprintf(fp, "#1: chi_2\t2: y\t3: Re psi_E\t4: Im psi_E\t5: Re psi_O\t6: Im psi_O   (D0 at chi_1 = -1, sigma = 0)\n");
	for(int k=0; k<=40; k++){
		double chi_2 = cos(M_PI*(k + 0.5)/41.);
		func_derivs_2D y;
		get_y(par, D0, -1., chi_2, &y);
		fprintf(fp, "%3.15e\t%3.15e", chi_2, y.d0);
		for(int iF=0; iF<nFields; iF++) fprintf(fp, "\t%3.15e", Clenshaw_Chebyshev_2D(c[D0][iF], (*par).N1[D0], (*par).N2[D0], -1., chi_2));
		fprintf(fp, "\n");
	}
	fclose(fp);
	for(int k=0; k<3; k++) for(int iF=0; iF<nFields; iF++) free_dmatrix(c[doms[k]][iF], 0, (*par).N1[doms[k]], 0, (*par).N2[doms[k]]);
	return;
}
