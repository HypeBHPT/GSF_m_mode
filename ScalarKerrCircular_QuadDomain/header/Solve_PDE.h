// source /home_local/ansorg/src/intel/bin/compilervars.sh intel64
// source /home_local/nb-oma/Downloads/src_Intel/bin/compilervars.sh intel64
// clear; icc -O2 *.c -o Solve_PDEs

#include "utilities.h"
#include "spectral_utilities.h"
#include "effsource.h"

#ifdef _OPENMP
#include <omp.h>
#endif

#define nDom 4
#define nFields 2
#define nPar 0


#define Newton_itmin  2  
#define Newton_itmax  5  
#define Newton_tol    1.e-12 // stop if |F| < Newton_tol ...
#define Newton_stag   1.e-1  // ... or on stagnation, |F| > Newton_stag*|F_prev| (residual floor reached; it grows with N, ~1e-9 at N=30, ~1e-6 at N=80)
#define Newton_floor  1.e-8  // stagnation after a BiCGStab failure counts as the residual floor (FLAG 2) if |F| < Newton_floor*|F_initial|,
                             // otherwise as a failure (FLAG 3). Seen (Teukolsky code): floor at |F|/|F_initial| ~ 1e-13 (N=30) to 1e-11 (N=80); real failures ~ 1e-3
#define Newton_verb   1 
#define ROW_SCALING   0      // 1: Newton and BiCGStab work with the row-scaled system (D J) DX = D F, D_j = 1/max_k|J_FD[j][k]| (JFD.row_scale;
                             // Ref. 7 App. A): |F| below means |D F|, and Newton converges if |D F| < Newton_tol_scaled*|D F_initial|.
                             // 0: unscaled system, |F| absolute against Newton_tol. Newton_stag and Newton_floor are relative in both cases.
#define Newton_tol_scaled 1.e-14

#define bicgstab_itmax 200
#define bicgstab_decr 1.e-3
#define bicgstab_verb 1


#define FD_ORDER 6 // FD preconditioner: with FD_ORDER 2 or 4, BiCGStab stagnates in this 4-domain set-up (as in DoubleDomain, use 6)
#if FD_ORDER == 2
 #define STENCILSIZE 9 
#elif FD_ORDER == 4
 #define STENCILSIZE 25
#elif FD_ORDER == 6
 #define STENCILSIZE 49
#endif

#define JFD_REBUILD 0 // 0: FD preconditioner built once per solve (linear problems); 1: rebuilt at every Newton step (non-linear problems)

// Domain connectivity: edges of a domain are labelled
//   EDGE_1_LHS: j1 = 0,  EDGE_1_RHS: j1 = N1,  EDGE_2_LHS: j2 = 0,  EDGE_2_RHS: j2 = N2
// Interface_Dom[iDom][iEdge] = neighbouring domain glued at that edge (-1: physical boundary / regularity condition)
// Interface_Edge[iDom][iEdge] = edge of the neighbouring domain that is glued to it
// The tangential grid index is assumed to be identical on both sides of an interface (checked in Check_Interfaces)
#define nEdges 4
#define EDGE_1_LHS 0
#define EDGE_1_RHS 1
#define EDGE_2_LHS 2
#define EDGE_2_RHS 3

typedef struct PARAMETERS{ 
	int N1[nDom], N2[nDom], n1[nDom], n2[nDom], n1n2[nDom+1], n_2D, ntotal, Ntotal, SOLVER_METHOD;//, N1_max[nDom], N2_max[nDom];
	int Interface_Dom[nDom][nEdges], Interface_Edge[nDom][nEdges];
	double bicgstab_tol;
	
	
	char grid_1[nDom][50], grid_2[nDom][50], SimName[800];

	double 	*grid_chi_1[nDom], *grid_chi_2[nDom],
			**D1_chi_1[nDom], **D2_chi_1[nDom], **D1_chi_2[nDom], **D2_chi_2[nDom], // 1D differentiation matrices (Construct_grid), used in Get_Derivatives
			AnMR_kappa_1[nDom], AnMR_x_boundary_1[nDom], AnMR_kappa_2[nDom], AnMR_x_boundary_2[nDom];
	
	//---- HYPERBOLOIDAL SELF FORCE PARAMETERS
	
	int spin, m;
	int Dom_scri, Dom_bulk, Dom_ptcl, Dom_hrzn;
	double q, a_over_M, kappa, r0_over_M, r_plus_over_M, r_minus_over_M, lambda_over_M, rh_over_M, rC_over_M, rho_0, rho_1, f0, E0, M_Omega0, L0_over_M, eta, WT_scale,
	sigma0, sigma_minus, sigma_plus, sigma_hrz, sigma_Cauchy;


	int N1_PuncSeff, N2_PuncSeff; //Resolution for inbuilt Puncture and Effective Source

	char grid_1_PuncSeff[50], grid_2_PuncSeff[50]; //grid for inbuilt Puncture and Effective Source
	
	double 	**Re_cheb_Seff, **Im_cheb_Seff, 
			**Re_cheb_PuncField, **Im_cheb_PuncField,
			*Re_cheb_phi_Punc, *Re_cheb_phi_Punc_sigma, *Re_cheb_phi_Punc_y,
			*Im_cheb_phi_Punc, *Im_cheb_phi_Punc_sigma, *Im_cheb_phi_Punc_y;

	double complex s;

	double rho_min;

	FILE *fout; 
	int i_omp,  CoordMap_FLAG, TEST_Func_FLAG;
	
} parameters;

typedef struct DERIVS_Space_VECTOR{ 
	double *d0, 
		   *d1, *d2,
		   *d11,  *d22, *d12,
		   *d111, *d112, *d122, *d222,
		   *d1111, *d1112, *d1122, *d1222, *d2222,
		   *d11222;

} derivs_2D;

typedef struct DERIVS_Space_{ 
	double d0, d1, d2,
		   d11,  d22, d12,
		   d111, d112, d122, d222,
		   d1111, d1112, d1122, d1222, d2222,
		   d11222;

} func_derivs_2D;

typedef struct SIGMA_DERIVS_Space_{ 
	double d0, dsigma, d2sigma, dy, d2y, d2sigmay;

} func_sigma_derivs_2D;

typedef struct COMPLEX_DERIVS_Space{ 
	double complex d0, d1, d2,
		   		   d11,  d22, d12,
		           d111, d112, d122, d222,
		           d1111, d1112, d1122, d1222, d2222,
				   d11222;
	
} complex_derivs_2D;

typedef struct COMPLEX_SIGMA_DERIVS_Space{ 
	double complex d0, dsigma, d2sigma, dy, d2y, d2sigmay;
	
} complex_sigma_derivs;



typedef struct JFD_COMPONENTS{
	double	**J_UL, **K_UL, **Kl_UL;
	int	*ncols_J_UL, **cols_J_UL, *iK_UL,
		m1, m2, maxcol;

	// Ordering of the band matrix K_UL (Reverse Cuthill-McKee), independent of the storage index in X:
	//   n_of_Index[Indx] = row/column of K_UL (offset 0) for storage index Indx = Index(par, iDom, iField, j1, j2)
	//   Index_of_n[n]    = inverse map
	int *n_of_Index, *Index_of_n;

	// Row equilibration: row j of K_UL is row j of J_UL times row_scale[j] = 1/max_k |J_UL[j][k]|.
	// Rows near the particle are ~10^10 larger than elsewhere; without scaling the band LU loses accuracy at high N.
	double *row_scale;

	double	**J_UR, **J_LL, **J_LR, **K_UR, **K_LR;
	int    *indx_LR;

	// LAPACK band LU (compiled with -DUSE_LAPACK, see Makefile): K_UL in LAPACK band storage (column-major),
	// AB[(kl+ku+i-j) + j*ldab] = K_UL(i,j), kl = m1, ku = m2, ldab = 2*kl+ku+1; pivots in ipiv.
	// Without USE_LAPACK the Numerical Recipes band routines (bandec/banbks) on K_UL, Kl_UL, iK_UL are used.
	double *AB;
	int    *ipiv, ldab;

	// Timers (s), accumulated through the pointer since JFD is passed by value:
	// [0] J_FD assembly + RCM, [1] band LU factorisation, [2] preconditioner solves; [3] number of solves
	double *timers;
	
	
	
} JFD_Components;

// Routines in "test_routines.c"
func_sigma_derivs_2D Test_Func(parameters *par, double sigma, double y);
void output_test_function(parameters *par);
double complex Test_Effective_Source(parameters *par, int iDom, int i1, int i2);
void output_test_Effective_Source(parameters *par);
void output_test_function_error(parameters *par, double *X);
void Check_Derivative(parameters *par, char *fn, int j1, int j2, derivs_2D W, int FLAG);

// Routines in "parameters.c"
void set_parameters(parameters *par, int N, int m, double r0_over_M, double a_over_M);
void set_Interfaces(parameters *par);
void Check_Interfaces(parameters *par);

// Routines in "solve_equations.c"
void get_Solution(parameters *par, double *X, derivs_2D Sol);
int solve_equations(parameters *par, double *X);

// Routines in "load_data.c"
void free_external_data(parameters *par);
void free_puncture_domain(parameters *par);


// Routines in "SelfForce_functions.c"
double get_clm(int l, int m);
complex_derivs_2D get_complex_dervs_conjugate(complex_derivs_2D z);
double complex Get_phi_From_hyp_phi(parameters *par, double sigma, double y, int FLAG_NS, double complex V);
void Get_SelfForce_Ft_m(parameters *par, double *X, double complex *Ft_m_bulk, double complex *Ft_m_equator);
void Get_EnergyFlux(parameters *par, double *X);
void Get_SelfForce_Fr_m(parameters *par, double *X, double complex *Fr_m_bulk, double complex *Fr_m_equator);
void get_Puncture_EffectiveSource(parameters *par);
double complex Get_HypFunc_From_BLFunc(parameters *par, double sigma, double y, int FLAG_NS, double complex BL_Func);
void get_HypDerv_from_BLDerv(parameters *par, double sigma, double y, int FLAG_NS,  double complex d_phi_dr, double complex d_phi_dtheta, double complex *d_phi_dsigma, double complex *d_phi_dy);
void get_Derivatives_HypFunc_From_BLFunc(parameters *par, double sigma, double y, int FLAG_NS, double complex BL_Func, double complex dBL_Func_dsigma, double complex dBL_Func_dy, double complex *dHypFunc_dsigma, double complex *dHypFunc_dy);
double complex Rescale_Source(parameters *par, double sigma, double y,  double complex SourceIn);
void Check_Seff_from_Punc(parameters *par);

 // Routines in "hyperboloidal_functions.c"
void func_rho(parameters *par, double sigma, double *rho, double *drho_dsigma, double *d2rho_dsigma2);
void func_beta(parameters *par, double sigma, double *beta, double *dbeta_dsigma);
void func_r_of_sigma(parameters *par, double sigma, double *r, double *dr_dsigma);
void func_sigma_of_r(parameters *par, double r, double *sigma, double *dsigma_dr);
void func_f(parameters *par,double r_over_M, double *f, double *df_dr);
void func_Delta(parameters *par, double r_over_M, double *Delta, double *d_Delta_dr);
void func_Sigma(parameters *par, double r_over_M, double y, double *Sigma);
void get_x_infty(parameters *par, double sigma, double *x_infty, double *dx_infty_dsigma);
void get_x_horizon(parameters *par, double sigma, double *x_hrz, double *dx_hrz_hrz_dsigma);
void get_x_Cauchy(parameters *par, double sigma, double *x_C, double *dx_C_dsigma);
void get_x_Regular(parameters *par, double sigma, double *x_Reg, double *dx_Reg_dsigma);
void func_tortoise_x(parameters *par, double sigma, double *x, double *dx_dsigma);
void get_Chi_horizon(parameters *par, double sigma, double *Chi_hrz, double *dChi_hrz_hrz_dsigma);
void get_Chi_Cauchy(parameters *par, double sigma, double *Chi_C, double *dChi_C_dsigma);
void get_Chi_Regular(parameters *par, double sigma, double *Chi_Reg, double *dChi_Reg_dsigma);
void func_tortoise_Chi(parameters *par, double sigma, double *Chi, double *dChi_dsigma);
void func_Height(parameters *par, double sigma, double *H, double *dH_dsigma);
void func_Omega(parameters *par, double sigma, double *Omega, double *dOmega_dsigma);
void func_Z(parameters *par, double sigma, double y, int FLAG_NS, double complex *Z, double complex *dlnZ_dsigma, double complex *dlnZ_dy);

void func_alpha2(parameters *par, double sig, double complex *alpha2);
void func_alpha1(parameters *par, double sig, double complex *alpha1);
void func_alpha0(parameters *par, double sig, double y, double complex *alpha0);
void func_gamma2(parameters *par, double y, double complex *gamma2);
void func_gamma1(parameters *par, double y, double complex *gamma1);
double complex HyperboloidalEffectiveSource(parameters *par, int iDom, int j1, int j2);
double complex Diff_Operator(parameters *par, complex_derivs_2D W, int iDom, int j1, int j2, int FLAG_dr0);


// Routines in "Allocate.c"
void allocate_derivs_2D(derivs_2D *v, int n);
void fill0_derivs_2D(derivs_2D v, int n);
void fill0_derivs_2D_atIndex(derivs_2D v, int indx);
void free_derivs_2D(derivs_2D *v, int n);


// Routines in "newton_direct.c"
void Jacobian_FD(parameters *par, double *X, double **J);
void Jacobian(parameters *par, double *X, double **J);
void Jacobian_Local(parameters *par, double *X, double **J);
int Newton_Status(double norm, double norm_prev, double norm_initial);
void Newton_Report(parameters *par, int FLAG);
void JacobianBand(parameters *par, double *X, double **J);
int newton_direct(parameters *par, double *X);
int newton_SVN(parameters *par, double *X);

// Routines in "newton.c"
void get_BandMatrix(parameters *par,double *X, JFD_Components *JFD);
void free_bandMatrix(parameters *par,JFD_Components *JFD);
void Get_Interface_gridpoints(parameters *par, int iDom, int iEdge, int ai0_box, int ai1_box, int aj0_box, int aj1_box, int *mdom, int *adom, int *ai0, int *ai1, int *aj0, int *aj1);
void Get_gridpoints(parameters *par, int n, int *mdom, int *adom, int *ai0, int *ai1, int *aj0, int *aj1);
void Get_JFD_Matrix(parameters *par, double *X, JFD_Components *JFD);
void Get_Bandwidth(parameters *par, JFD_Components JFD, int *n_of_Index, int *m1, int *m2);
void Get_JFD_Components(parameters *par, double *X, JFD_Components *JFD);
void Solve_JFD_UL(parameters *par, JFD_Components JFD, double *b);
#ifdef USE_LAPACK
// LAPACK (Fortran symbols, LP64 integers): Accelerate (Mac), OpenBLAS / reference LAPACK (Linux), MKL (cluster)
void dgbtrf_(int *m, int *n, int *kl, int *ku, double *ab, int *ldab, int *ipiv, int *info);
void dgbtrs_(char *trans, int *n, int *kl, int *ku, int *nrhs, double *ab, int *ldab, int *ipiv, double *b, int *ldb, int *info, size_t len_trans);
#endif
void PreCond(parameters *par, JFD_Components JFD, double *X, double *b, double *Y, double *res);
void PreCondLU(parameters *par, double **J, int *indx, double *X, double *b, double *Y, double *res);
int bicgstab(parameters *par, double *X, double *DX, double *F, double *normres, JFD_Components JFD, double *D);
void Get_Row_Scale(parameters *par, double *X, double *D);
void Get_Row_Scale_from_JFD(parameters *par, JFD_Components JFD, double *D);
double norm2_scaled(double *F, double *D, int n);
void Residual_Report(parameters *par, double *X, double *D);
int newton(parameters *par, double *X);
int newton_error(parameters *par, double *X);


// Routines in "FieldEqs.c"
void get_ComplexField(parameters *par, int indx_Re, int indx_Im, derivs_2D W , complex_derivs_2D *z);
void FieldEquations(parameters *par, derivs_2D W, double *Xpar, int iDom, int j1, int j2, double *F);
void LinearFieldEquations(parameters *par, derivs_2D w, derivs_2D Dw, double *Xpar, double *DXpar, int iDom, int j1, int j2, double *J);
void PoleConditions(parameters *par, derivs_2D W, double *Xpar, int iDom, int j1, int j2, double *F);
void LinearPoleConditions(parameters *par, derivs_2D W, derivs_2D DW, double *Xpar, double *DXpar, int iDom, int j1, int j2, double *J);
double complex FieldEquation_Source(parameters *par, int iDom, int j1, int j2);
double complex FieldEquation_Source_dsigma(parameters *par, int iDom, int j1, int j2);
void ScriConditions_m0(parameters *par, derivs_2D W, double *Xpar, int iDom, int j1, int j2, double *F);
void LinearScriConditions_m0(parameters *par, derivs_2D W, derivs_2D DW, double *Xpar, double *DXpar, int iDom, int j1, int j2, double *J);
void BoundaryCondition(parameters *par, derivs_2D W, double *Xpar, int iDom, int j1, int j2, double *F);
void LinearBoundaryCondition(parameters *par, derivs_2D w, derivs_2D Dw, double *Xpar, double *DXpar, int iDom, int j1, int j2, double *J);
void ParameterEquations(parameters *par, derivs_2D w, double *Xpar, double *F);
void LinearParameterEquations(parameters *par, derivs_2D w, derivs_2D Dw, double *Xpar, double *DXpar, double *J);
void FieldJumpEquations_Boundary_chi1(parameters *par, derivs_2D W, double *Xpar, int iDom_a, int iDom_b, int j1_a, int j1_b, int j2, double *F);
void LinearFieldJumpEquations_Boundary_chi1(parameters *par, derivs_2D W, derivs_2D DW, double *Xpar, double *DXpar, int iDom_a, int iDom_b, int j1_a, int j1_b, int j2, double *J);
void FieldDerivativeJumpEquations_Boundary_chi1(parameters *par, derivs_2D W, double *Xpar, int iDom_a, int iDom_b, int j1_a, int j1_b, int j2, double *F);
void LinearFieldDerivativeJumpEquations_Boundary_chi1(parameters *par, derivs_2D W, derivs_2D DW, double *Xpar, double *DXpar, int iDom_a, int iDom_b, int j1_a, int j1_b, int j2, double *J);
void FieldJumpEquations_Boundary_chi2(parameters *par, derivs_2D W, double *Xpar, int iDom_a, int iDom_b, int j1, int j2_a, int j2_b, double *F);
void LinearFieldJumpEquations_Boundary_chi2(parameters *par, derivs_2D W, derivs_2D DW, double *Xpar, double *DXpar, int iDom_a, int iDom_b, int j1, int j2_a, int j2_b, double *J);
void FieldDerivativeJumpEquations_Boundary_chi2(parameters *par, derivs_2D W, double *Xpar, int iDom_a, int iDom_b, int j1, int j2_a, int j2_b, double *F);
void LinearFieldDerivativeJumpEquations_Boundary_chi2(parameters *par, derivs_2D W, derivs_2D DW, double *Xpar, double *DXpar, int iDom_a, int iDom_b, int j1, int j2_a, int j2_b, double *J);


// Routines in "derivatives.c"
void Spectral_derivative(char *grid, double *f, double *df, double *d2f, int N);
void Get_Derivatives_Transforms(parameters *par, derivs_2D W);
void MatVec(double **D, double *f, double *df, int n);
void Get_Derivatives(parameters *par, derivs_2D W);
void Get_DerivativesFinDif(parameters *par, derivs_2D v);
void Get_DerivativesFinDif_grid(parameters *par, int i, int j, int i_field, int idom, derivs_2D v);

// Routines in "FuncAndJacobian.c"
void copy_X_to_W(parameters *par, double *X, derivs_2D W);
void get_W_at_Grid(parameters *par, int iDom, int j1, int j2, derivs_2D W, derivs_2D W_atGrid);
void get_ExtraPar_from_X(parameters *par, double *X, double *ExtraParameters);
void F_of_X(parameters *par, double *X, double *F);
void J_times_DX(parameters *par, double *X, double *DX, double *F);
void J_times_DX_W(parameters *par, derivs_2D W, double *ExtraParameters, double *DX, double *JDX);
void J_times_DX_FD(parameters *par, double *X,double *DX, double *JDX);
void Jacobian(parameters *par, double *X, double **J);


//Routine in get_InitialGuess.c
void get_InitialGuess_test(parameters *par, double *X);
void get_InitialGuess(parameters *par, double *X);
void input_Solution(parameters *par, double *X);


//Routines in IndexRoutines.c
int Index_Boundary(char grid[], int i, int n);
void Get_Index_Arrays(parameters *par);
int Index(parameters *par, int iDom, int iField, int j1, int j2);
void Get_Indices_From_Index(parameters *par, int indx, int *idom, int *If, int *i, int *j);
void Get_RCM_Ordering(int n, int *ncols, int **cols, int *n_of_Index, int *Index_of_n);

// Routines in "output.c"
void output_Solution(parameters *par, double *X);
void output_SpecCoef(parameters *par, double *X);
void output_SolutionChebyshevPostProc(parameters *par, double *X);
void output_SelfForce(parameters *par, double *X);

void output_F_of_X(parameters *par, double *X);
void output_EffectiveSource(parameters *par);
void output_Seff_SpecCoef(parameters *par, double **Seff, char *Seff_sector);
void output_DifferentialOperator(parameters *par, double *X);
void A_of_X(parameters *par, double *X, double *F);
void FieldEquations_AX(parameters *par, derivs_2D W, double *Xpar, int iDom, int j1, int j2, double *F);
void output_SpecCoef_AX(parameters *par, double *X);
void output_Solution_AX(parameters *par, double *X);




void output_FieldParticle(parameters *par, double *X);
void output_SolutionDerivatives(parameters *par, double *X);


void output_PunctureField(parameters *par);
void output_Puncture_at_Boundary(parameters *par);


// Routines in "Coordinates.c"
int total_grid_points(char *grid, int N);
double get_grid(char *grid, int i, int N);
void Construct_grid(parameters *par);
void Get_DifferentiationMatrices(char *grid, int N, double **D1, double **D2);
void free_grid(parameters *par);
double get_Jacobian(parameters *par, int iDom, int j1, int j2);
double get_x_from_chi(double x_boundary, double kappa, double chi);
double get_chi_from_x(double x_boundary, double kappa, double x);
void get_sigma(parameters *par, int iDom, double chi_1, double chi_2, func_derivs_2D *sigma);
void get_y(parameters *par, int iDom, double chi_1, double chi_2, func_derivs_2D *y);
void MapFirstDerivative_Dom_a_to_Dom_b(parameters *par, 
	int iDom_a, double chi_a_1, double chi_a_2, complex_derivs_2D W_a, 
	int iDom_b, double chi_b_1, double chi_b_2, complex_derivs_2D *W_b);
void get_chi1_chi2_From_sigma_y(parameters *par, int iDom, func_derivs_2D sigma, func_derivs_2D y, double *chi_1, double *chi_2);
void get_PhysDerv_from_SpecDerv_complex(parameters *par, int iDom, int j1, int j2, complex_derivs_2D W, complex_sigma_derivs *U);

double get_sigma_from_x1(double kappa, double x1);
double get_tau_from_x2(parameters *par, double x2);
double get_x1_from_sigma(double kappa, double z);
double get_x2_from_tau(parameters *par, double x);
void get_SpecDerv_from_x1x2(parameters *par, derivs_2D W, derivs_2D U, double x1, int n);
double get_AngleIncrement(char *grid, int N);

// Routines in "SCDD.c"
void get_B_indexRange(parameters *par, int idom, int *i1_initial, int *i1_final, int *i2_initial, int *i2_final, int *nB_total);
void B_times_v(parameters *par, int idom, double *X, double *DX, double *B_v);
void get_B(parameters *par, double *X, double ***J);

// Routine in debug.c
void pause();
void PrintVector(parameters *par, double *J, int na, int nb);
void PrintMatrix(parameters *par, char *fp, double **J, int la, int lb, int ca, int cb);
void create_directory(char *dir_name);
void Check_OS();

// Routines in "Solve_PDEs.c"
int main() ;


