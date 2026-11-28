#include "Solve_PDE.h"

// -------------------------------------------------------------------------------
void Jacobian_FD(parameters *par, double *X, double **J)
{
	int j, k, Ntotal = (*par).Ntotal;
	double *Xp, *Fp, *Xm, *Fm, eps = 5.e-6;
	
	Xp = dvector(0, Ntotal);
	Fp = dvector(0, Ntotal);
	Xm = dvector(0, Ntotal);
	Fm = dvector(0, Ntotal);
	
	for(j=0; j<= Ntotal; j++)
		Xp[j] = Xm[j] = X[j];

	for(j=0; j<= Ntotal; j++){
		Xp[j] += eps; 
		Xm[j] -= eps;
		
		F_of_X(par, Xp, Fp);
		F_of_X(par, Xm, Fm);
		
		for(k=0; k<= Ntotal; k++)			
		  J[k][j] = 0.5*(Fp[k]-Fm[k])/eps;
		
		
		Xp[j] = Xm[j] = X[j];
	}
	
	free_dvector(Xp, 0, Ntotal);
	free_dvector(Xm, 0, Ntotal);
	free_dvector(Fm, 0, Ntotal);
	free_dvector(Fp, 0, Ntotal);
}
//-----------------------------------------------------------------------------
// Reference spectral Jacobian: J_times_DX applied to every unit vector, cost O(n^2 N). Not used by the solvers
// (they use Jacobian_Local); keep it to check Jacobian_Local whenever field equations, boundary/transition
// conditions or the interface table change: both must agree to round-off at small N.
void Jacobian(parameters *par, double *X, double **J)
{
	int j, l, Ntotal = (*par).Ntotal, ntotal=Ntotal+1;
	double *DX, *JDX;

	DX  = dvector(0, Ntotal);
	JDX = dvector(0, Ntotal);
	
	fill0_dvector(DX,   0, ntotal);
	fill0_dvector(JDX,  0, ntotal);

	for(j=0; j <= Ntotal; j++){

		DX[j] = 1.;
		
		// J_times_DX_FD(par, X, DX, JDX);
		J_times_DX(par, X, DX, JDX);
		
		
		for(l=0; l <= Ntotal; l++)
			J[l][j] = JDX[l];
		
		DX[j] = 0.;
	}
	free_dvector(DX,  0, Ntotal);
	free_dvector(JDX, 0, Ntotal);	
	
}

//-----------------------------------------------------------------------------
// Spectral Jacobian assembled column by column, but exploiting locality (cost O(n * n_Dom) instead of O(n^2 N)).
// The spectral derivatives are linear and act per domain, per field, per grid line. For the unit vector
// e at (iDom0, iF0, k1, k2):
//   pure chi1-derivatives (d1, d11, d111, d1111) are non-zero only on the line j2 = k2 of iDom0,
//   pure chi2-derivatives (d2, d22, d222, d2222) only on the line j1 = k1,
//   mixed derivatives are outer products D1^(p)[j1][k1] * D2^(q)[j2][k2] over the whole domain iDom0.
// The 1D differentiation matrices D^(p) are built from the matrices of Construct_grid, with the same
// products as in Get_Derivatives. The rows that can be non-zero are: all points of iDom0 and the
// glued edges of its neighbours (interface table Interface_Dom / Interface_Edge). All other entries of J are 0.
//-----------------------------------------------------------------------------
static void Get_DiffMatrices_1D(double **Dm1, double **Dm2, int N, double ***D)
{	// D[p] = p-th derivative matrix, p = 1..4 (D[0] unused), built as in Get_Derivatives:
	// D[1] = D1, D[2] = D2, D[3] = D1.D2 (d111 = D1 d11), D[4] = D2.D2 (d1111 = D2 d11)
	int j, k, l, n = N+1;
	for(j=0; j<n; j++){
		for(k=0; k<n; k++){
			double s3 = 0., s4 = 0.;
			for(l=0; l<n; l++){ s3 += Dm1[j][l]*Dm2[l][k]; s4 += Dm2[j][l]*Dm2[l][k]; }
			D[1][j][k] = Dm1[j][k]; D[2][j][k] = Dm2[j][k]; D[3][j][k] = s3; D[4][j][k] = s4;
		}
	}
}
//-----------------------------------------------------------------------------
static void Set_UnitVector_Derivatives(parameters *par, derivs_2D DW, double ***D1, double ***D2,
									   int iDom, int iF, int k1, int k2, double value)
{	// value = 1: set derivatives of the unit vector at (iDom, iF, k1, k2); value = 0: reset them
	int j1, j2, n1 = (*par).n1[iDom], n2 = (*par).n2[iDom], indx;
	int set = (value != 0.);

	for(j2=0; j2<n2; j2++){
		for(j1=0; j1<n1; j1++){
			indx = Index(par, iDom, iF, j1, j2);
			double a1 = D1[1][j1][k1], a2 = D1[2][j1][k1], a3 = D1[3][j1][k1], a4 = D1[4][j1][k1],
				   b1 = D2[1][j2][k2], b2 = D2[2][j2][k2], b3 = D2[3][j2][k2], b4 = D2[4][j2][k2];
			int on1 = (j2 == k2), on2 = (j1 == k1);

			DW.d0[indx]    = set*(on1 && on2);
			DW.d1[indx]    = set*on1*a1;   DW.d11[indx]   = set*on1*a2;
			DW.d111[indx]  = set*on1*a3;   DW.d1111[indx] = set*on1*a4;
			DW.d2[indx]    = set*on2*b1;   DW.d22[indx]   = set*on2*b2;
			DW.d222[indx]  = set*on2*b3;   DW.d2222[indx] = set*on2*b4;

			DW.d12[indx]    = set*a1*b1;
			DW.d112[indx]   = set*a2*b1;   DW.d122[indx]   = set*a1*b2;
			DW.d1112[indx]  = set*a3*b1;   DW.d1122[indx]  = set*a2*b2;   DW.d1222[indx] = set*a1*b3;
			DW.d11222[indx] = set*a2*b3;
		}
	}
}
//-----------------------------------------------------------------------------
static void Jacobian_Rows_atPoint(parameters *par, derivs_2D W, derivs_2D DW, double *Xpar, double *DXpar,
								  int iDom, int j1, int j2, int col, double *Eq, double **J)
{
	int iF, N1 = (*par).N1[iDom], N2 = (*par).N2[iDom];
	if(j1*j2*( j1-N1 )*( j2-N2 )!=0 )
		LinearFieldEquations(par, W, DW, Xpar, DXpar, iDom, j1, j2, Eq);
	else
		LinearBoundaryCondition(par, W, DW, Xpar, DXpar, iDom, j1, j2, Eq);
	for(iF=0; iF<nFields; iF++)
		J[Index(par, iDom, iF, j1, j2)][col] = Eq[iF];
}
//-----------------------------------------------------------------------------
void Jacobian_Local(parameters *par, double *X, double **J)
{
	int iDom, iF, k1, k2, j1, j2, iEdge, Ntotal = (*par).Ntotal, nTotal = Ntotal+1, col, i;
	double *Eq = dvector(0, nFields-1), *EqPar = dvector(0, nPar),
		   *Xpar = dvector(0, nPar), *DXpar = dvector(0, nPar);
	double ***D1[nDom], ***D2[nDom];
	derivs_2D W, DW;

	allocate_derivs_2D(&W,  nTotal);
	allocate_derivs_2D(&DW, nTotal);
	fill0_derivs_2D(DW, nTotal);
	copy_X_to_W(par, X, W);
	Get_Derivatives(par, W);           // background: computed once, not once per column
	get_ExtraPar_from_X(par, X, Xpar);
	for(i=0; i<=nPar; i++) DXpar[i] = 0.;

	fill0_dmatrix(J, 0, nTotal, 0, nTotal);

	for(iDom=0; iDom<nDom; iDom++){
		int N1 = (*par).N1[iDom], N2 = (*par).N2[iDom];
		D1[iDom] = (double ***) malloc(5*sizeof(double **));
		D2[iDom] = (double ***) malloc(5*sizeof(double **));
		for(i=1; i<=4; i++){
			D1[iDom][i] = dmatrix(0, N1, 0, N1);
			D2[iDom][i] = dmatrix(0, N2, 0, N2);
		}
		Get_DiffMatrices_1D((*par).D1_chi_1[iDom], (*par).D2_chi_1[iDom], N1, D1[iDom]);
		Get_DiffMatrices_1D((*par).D1_chi_2[iDom], (*par).D2_chi_2[iDom], N2, D2[iDom]);
	}

	// columns of the grid unknowns
	for(iDom=0; iDom<nDom; iDom++){
		int N1 = (*par).N1[iDom], N2 = (*par).N2[iDom];
		for(k2=0; k2<=N2; k2++){
			for(k1=0; k1<=N1; k1++){
				for(iF=0; iF<nFields; iF++){
					col = Index(par, iDom, iF, k1, k2);
					Set_UnitVector_Derivatives(par, DW, D1[iDom], D2[iDom], iDom, iF, k1, k2, 1.);

					// rows in the own domain
					for(j2=0; j2<=N2; j2++)
						for(j1=0; j1<=N1; j1++)
							Jacobian_Rows_atPoint(par, W, DW, Xpar, DXpar, iDom, j1, j2, col, Eq, J);

					// rows on the edges of the neighbouring domains glued to iDom
					for(iEdge=0; iEdge<nEdges; iEdge++){
						int mDom = (*par).Interface_Dom[iDom][iEdge], mEdge = (*par).Interface_Edge[iDom][iEdge];
						if(mDom < 0) continue;
						int M1 = (*par).N1[mDom], M2 = (*par).N2[mDom], m;
						if(mEdge == EDGE_1_LHS || mEdge == EDGE_1_RHS){
							j1 = (mEdge == EDGE_1_LHS) ? 0 : M1;
							for(m=0; m<=M2; m++) Jacobian_Rows_atPoint(par, W, DW, Xpar, DXpar, mDom, j1, m, col, Eq, J);
						}
						else{
							j2 = (mEdge == EDGE_2_LHS) ? 0 : M2;
							for(m=0; m<=M1; m++) Jacobian_Rows_atPoint(par, W, DW, Xpar, DXpar, mDom, m, j2, col, Eq, J);
						}
					}

					// rows of the extra parameters (if any)
					if(nPar > 0){
						LinearParameterEquations(par, W, DW, Xpar, DXpar, EqPar);
						for(i=0; i<nPar; i++) J[Ntotal-i][col] = EqPar[i];
					}

					Set_UnitVector_Derivatives(par, DW, D1[iDom], D2[iDom], iDom, iF, k1, k2, 0.);
				}
			}
		}
	}

	// columns of the extra parameters: they may couple to every row, use the full J_times_DX
	if(nPar > 0){
		double *DX = dvector(0, Ntotal), *JDX = dvector(0, Ntotal);
		fill0_dvector(DX, 0, nTotal);
		for(i=0; i<nPar; i++){
			col = Ntotal-i;
			DX[col] = 1.;
			J_times_DX(par, X, DX, JDX);
			for(j1=0; j1<=Ntotal; j1++) J[j1][col] = JDX[j1];
			DX[col] = 0.;
		}
		free_dvector(DX, 0, Ntotal); free_dvector(JDX, 0, Ntotal);
	}

	for(iDom=0; iDom<nDom; iDom++){
		for(i=1; i<=4; i++){
			free_dmatrix(D1[iDom][i], 0, (*par).N1[iDom], 0, (*par).N1[iDom]);
			free_dmatrix(D2[iDom][i], 0, (*par).N2[iDom], 0, (*par).N2[iDom]);
		}
		free(D1[iDom]); free(D2[iDom]);
	}
	free_derivs_2D(&W,  nTotal);
	free_derivs_2D(&DW, nTotal);
	free_dvector(Eq, 0, nFields-1);   free_dvector(EqPar, 0, nPar);
	free_dvector(Xpar, 0, nPar);      free_dvector(DXpar, 0, nPar);
}

//-----------------------------------------------------------------------------
void JacobianBand(parameters *par, double *X, double **J)
{
	int j, l, Ntotal = (*par).Ntotal, ntotal=Ntotal+1;
	double *DX, *JDX;

	DX  = dvector(0, Ntotal);
	JDX = dvector(0, Ntotal);
	
	fill0_dvector(DX,   0, ntotal);
	fill0_dvector(JDX,  0, ntotal);

	for(j=0; j <= Ntotal; j++){

		DX[j] = 1.;
		
		J_times_DX_FD(par, X, DX, JDX);
		
		for(l=0; l <= Ntotal; l++)
			J[l][j] = JDX[l];
		DX[j] = 0.;
	}
	free_dvector(DX,  0, Ntotal);
	free_dvector(JDX, 0, Ntotal);	
	
}
// -------------------------------------------------------------------
int newton_direct(parameters *par, double *X)
{	// Newton Raphson Method, see pages 1, 2
	int Ntotal = (*par).Ntotal, ntotal=Ntotal+1, *indx, iter=0, j, FLAG=0;
	double *F, *DX, **J, *D, *Dsc, d, norm, norm_prev, norm_initial;
	
	F     = dvector(0, Ntotal);
	DX    = dvector(0, Ntotal);
	D     = dvector(0, Ntotal);
	
	indx  = ivector(0, Ntotal);
	J     = dmatrix(0, Ntotal, 0, Ntotal);

	// row scaling D (as in the BiCGStab solver): Newton norms if ROW_SCALING == 1, scaled residual in the output.
	// The LU itself needs no scaling: ludcmp chooses the pivots with implicit row scaling.
	Get_Row_Scale(par, X, D);
	Dsc = (ROW_SCALING == 1) ? D : NULL;

	F_of_X(par, X, F);
	// PrintVector(par, F, 0, Ntotal);
	// exit(-1);

	norm = norm2_scaled(F, Dsc, ntotal);
	norm_initial = norm;
	
	copy_dvector(DX, F, 0, ntotal); 
	
	if (Newton_verb == 1){
		fprintf((*par).fout, " Newton Raphson Method (ROW_SCALING = %d): Initial Residual: \t |F| = %e, |D F| = %e \n", ROW_SCALING, norm2(F, ntotal), norm2_scaled(F, D, ntotal));
		fprintf((*par).fout, " ------------------------------------------------------------------\n");
		
	}
	// exit(-1);
	printf("Computing Jacobian ..\n");
	Jacobian_Local(par, X, J);
	printf("Done.\n");
	// PrintMatrix(par, "Jacobian.txt", J, 0, Ntotal, 0, Ntotal);
	// exit(-1);

	// double **J_FD;
	// J_FD = dmatrix(0, Ntotal, 0, Ntotal);
	// Jacobian_FD(par, X, J_FD);
	// PrintMatrix(par, "Jacobian_FD.txt", J_FD, 0, Ntotal, 0, Ntotal);
	// exit(-1);
	printf("Computing LU decomposition...\n");
	ludcmp(J, Ntotal, indx, &d, 0);
	printf("Done.\n");
	
	
	// FLAG (see Newton_Status in newton.c): 0 = continue, 1 = |F| < Newton_tol, 2 = stagnation (residual floor reached)
	while(iter < Newton_itmin || (FLAG == 0  && iter < Newton_itmax)){
		norm_prev = norm;
		iter += 1;
		// Jacobian_FD(par, X, J);			
		// PrintMatrix(par, "Jacobian_FD.txt", J, 0, Ntotal, 0, Ntotal);

		
		// PrintMatrix(par, "Jacobian.txt", J, 0, Ntotal, 0, Ntotal);
		// exit(-1);
		// JacobianBand(par, X, J);
		// PrintMatrix(par, "Jacobian_Band.txt", J, 0, Ntotal, 0, Ntotal);
		
		
		// int i;
		// Jacobian_FD(par, X, err_J);			
		// for(i=0; i<=Ntotal; i++){
		//   for(j=0; j<=Ntotal; j++){
		//     err_J[i][j]-=J[i][j];
		//   }
		// }
		// PrintMatrix(par, "Jacobian_Diff.txt", err_J, 0, Ntotal, 0, Ntotal);
		// exit(1);
		
		
		lubksb(J, Ntotal, indx, DX, 0);
		

		for (j = 0; j < ntotal; j++) 
			X[j] -= DX[j];

		F_of_X(par, X, F);

		// PrintVector(par, F, 0, Ntotal);
	    // exit(-1);

		norm = norm2_scaled(F, Dsc, ntotal);
		FLAG = Newton_Status(norm, norm_prev, norm_initial);
		copy_dvector(DX, F, 0, ntotal); 
		if (Newton_verb == 1){
// 			printf(" Newton: iter = %3d \t Number of bicgstab-steps = %3d \t |F| = %e \n",
			if (isinf(norm) || isnan(norm) || norm > 1.0e+10) {
				fprintf((*par).fout, "\n No Convergence of the Newton Raphson Method. Now exiting to system.\n\n");
// 				exit(1);
			}
			fprintf((*par).fout," Newton: iter = %3d \t |F| = %e (%3.2e), %d \t |D F| = %e\n", iter, norm2(F, ntotal), ROW_SCALING == 1 ? Newton_tol_scaled*norm_initial : Newton_tol, FLAG, norm2_scaled(F, D, ntotal));
		}	
	}
	Newton_Report(par, FLAG);
	Residual_Report(par, X, D);

	free_dvector(F,    0, Ntotal);
	free_dvector(DX,   0, Ntotal);
	free_dvector(D,    0, Ntotal);
	free_ivector(indx, 0, Ntotal);
	free_dmatrix(J,    0, Ntotal, 0, Ntotal);
	return iter;
}
// -------------------------------------------------------------------
int newton_SVN(parameters *par, double *X)
{	// Newton Raphson Method, see pages 1, 2
	int Ntotal = (*par).Ntotal, ntotal=Ntotal+1, iter=0, i,j, FLAG=-1;
	double *F, **J, norm, **V, *W, **U, *b, *dx;
	
	
	F     = dvector(0, Ntotal);
	F_of_X(par, X, F);
	norm = norm2(F, ntotal);	
	
	J     = dmatrix(0, Ntotal, 0, Ntotal);
	
	//NOTE: SVN uses Matrix with index i = 1...n
	U     = dmatrix(1, ntotal, 1, ntotal);
	V     = dmatrix(1, ntotal, 1, ntotal);
	W     = dvector(1, ntotal);
	b     = dvector(1, ntotal);
	dx     = dvector(1, ntotal);

	Jacobian_Local(par, X, J);
	
	
	for(i=0; i<=Ntotal; i++){
		b[i+1] = F[i];
		for(j=0; j<=Ntotal; j++){
			U[i+1][j+1]=J[i][j];
		}
	}

	double scale = 0.0;
	for (i = 1; i <= ntotal; i++)
		for (j = 1; j <= ntotal; j++)
			scale = DMAX(scale, fabs(U[i][j]));

			if (scale > 0.0) {
				for (i = 1; i <= ntotal; i++)
					for (j = 1; j <= ntotal; j++)
						U[i][j] /= scale;
			}

	
	svdcmp(U,ntotal,ntotal,W,V);
	
	

	double wabs, wmax=0, wmin=1.e20, w_small, w_threshold=1.e-8;
	for (i=1; i<=ntotal; i++) {
		W[i] *= scale;
		wabs = fabs(W[i]);

		if (wabs > wmax) wmax = wabs;
		if (wabs > 0.0 && wabs < wmin) wmin = wabs;
	}
	

	w_small = wmin/wmax;
	printf("%3.15e\n", w_small);
	exit(-1);

	// for(i=1; i<=ntotal; i++){
	// 	if(fabs(W[i]/wmax) < w_threshold) W[i]=0.;
	// }
	// // printf("%3.15e\n", w_threshold);

	// for(i=1; i<=ntotal; i++){
	// 	printf("%d, %3.15e\n", i , W[i]);
	// }

	// // exit(-1);

	
	
	
	
	if (Newton_verb == 1){
		printf(" Newton Raphson Method: Initial Residual: \t |F| = %e \n", norm);
		printf(" ------------------------------------------------------------------\n");
		
	}


	
	
	while(iter < Newton_itmin || (FLAG < 0  && iter < Newton_itmax)){
		if(norm < Newton_tol) FLAG++;
		iter += 1;

		svbksb(U,W,V,ntotal,ntotal, b, dx);
		// lubksb(J, Ntotal, indx, DX, 0);

		for (j = 0; j < ntotal; j++) X[j] -= dx[j+1];

		F_of_X(par, X, F);
		norm = norm2(F, ntotal);
		for(i=0; i<=Ntotal; i++) b[i+1] = F[i];
		
		if (Newton_verb == 1){
// 			printf(" Newton: iter = %3d \t Number of bicgstab-steps = %3d \t |F| = %e \n",
			if (isinf(norm) || isnan(norm) || norm > 1.0e+10) {
				printf("\n No Convergence of the Newton Raphson Method. Now exiting to system.\n\n");
// 				exit(1);
			}
			printf(" Newton: iter = %3d \t |F| = %e (%3.2e), %d \n", iter, norm, Newton_tol, FLAG);
		}	
	}
	if(norm > Newton_tol)
		printf(
		" Newton Raphson Method failed to converge to prescribed tolerance. Now move on to the next sequence element.\n"
		);

	free_dvector(F,    0, Ntotal);	
	free_dmatrix(J,    0, Ntotal, 0, Ntotal);
	free_dmatrix(U,    1, ntotal, 1, ntotal);
	free_dmatrix(V,    1, ntotal, 1, ntotal);
	free_dvector(W,    1, ntotal);
	free_dvector(b,    1, ntotal);
	free_dvector(dx,   1, ntotal);
	
	return iter;
}
//-----------------------------------------------------------------------------

