#include "Solve_PDE.h"
// -------------------------------------------------------------------
int newton(parameters *par, double *X)
{	// Newton Raphson Method, see pages 1, 2
	int Ntotal = (*par).Ntotal, ntotal=Ntotal+1, iter=0, j, output_bicgstab=0, FLAG=0;
	double *F, *DX, *D, *Dsc, norm, norm_prev, norm_initial, norm_F, norm_DF;
	
	F     = dvector(0, Ntotal);
	DX    = dvector(0, Ntotal);
	D     = dvector(0, Ntotal);

	// FD preconditioner: for linear problems J_FD does not depend on X and is built only once (see JFD_REBUILD)
	JFD_Components JFD;
	double time_JFD = omp_get_wtime();
	get_BandMatrix(par, X, &JFD);
	time_JFD = omp_get_wtime() - time_JFD;
	if (Newton_verb == 1){
		fprintf((*par).fout, " FD preconditioner: construction + band LU time = %3.3e s\n", time_JFD);fflush(0);
	}
	// row scaling D (rows of J_FD equilibrated, as in the band LU): used by Newton and BiCGStab if ROW_SCALING == 1,
	// and always for the scaled residual |D F| in the output
	Get_Row_Scale_from_JFD(par, JFD, D);
	Dsc = (ROW_SCALING == 1) ? D : NULL;

	F_of_X(par, X, F);
	// PrintVector(par, F, 0, Ntotal);


	norm = norm2_scaled(F, Dsc, ntotal);///sqrt(ntotal);	
	norm_initial = norm;
	if (Newton_verb == 1){
		fprintf((*par).fout, " Newton Raphson Method (ROW_SCALING = %d): Initial Residual: \t |F| = %e, |D F| = %e \n", ROW_SCALING, norm2(F, ntotal), norm2_scaled(F, D, ntotal));fflush(0);
		fprintf((*par).fout, " ------------------------------------------------------------------\n");fflush(0);
		// exit(1);	
	}
 	
	// FLAG (see Newton_Status): 0 = continue, 1 = |F| < Newton_tol, 2 = stagnation (residual floor reached),
	//                           3 = stagnation after a BiCGStab failure with |F| > Newton_floor*|F_initial| (not a residual floor).
	// Near the floor BiCGStab cannot reach bicgstab_tol = bicgstab_decr*|F| and may stop at bicgstab_itmax: a stagnation
	// with |F| < Newton_floor*|F_initial| is then still the residual floor (FLAG 2), whether BiCGStab converged or not.
	while(iter < Newton_itmin || (FLAG == 0 && iter < Newton_itmax)){
		double normres=-1.0;
		norm_prev = norm;
		iter += 1;
		fill0_dvector(DX, 0, ntotal); 
		

		(*par).bicgstab_tol = bicgstab_decr*norm;

		if(JFD_REBUILD == 1 && iter > 1){
			free_bandMatrix(par, &JFD);
			get_BandMatrix(par, X, &JFD);
		}
		output_bicgstab = bicgstab(par, X, DX, F, &normres, JFD, Dsc);
		if (output_bicgstab < 0){ // -1: bicgstab_itmax reached, -10/-11: breakdown (rho/omega); DX is the best iterate so far
			fprintf((*par).fout, "\n WARNING: BiCGStab did not converge (code %d), |r| = %e > tol = %e\n", output_bicgstab, normres, (*par).bicgstab_tol); fflush(0);
		}
// 		printf("in newton after bicgstab\n"); exit(1);
		
		for (j = 0; j < ntotal; j++) X[j] -= DX[j];

		F_of_X(par, X, F);
		norm = norm2_scaled(F, Dsc, ntotal);///sqrt(ntotal);
		FLAG = Newton_Status(norm, norm_prev, norm_initial);
		if(FLAG == 2 && output_bicgstab < 0 && norm > Newton_floor*norm_initial) FLAG = 3;
		
		if (Newton_verb == 1){
			norm_F  = norm2(F, ntotal);
			norm_DF = norm2_scaled(F, D, ntotal);
			if (isinf(norm_F) || isnan(norm_F) || norm_F > 1.0e+10) {
				fprintf((*par).fout, "\n No Convergence of the Newton Raphson Method. Now exiting to system.\n\n"); fflush(0);
				exit(1);
			}		
			fprintf((*par).fout, " Newton: iter = %3d \t Number of bicgstab-steps = %3d \t |F| = %e (%3.2e), %d \t |D F| = %e\n", iter, output_bicgstab, norm_F, ROW_SCALING == 1 ? Newton_tol_scaled*norm_initial : Newton_tol, FLAG, norm_DF);
		}	
	}
	Newton_Report(par, FLAG);
	Residual_Report(par, X, D);

	// PrintVector(par, F, 0, Ntotal);

	if (Newton_verb == 1){
#ifdef USE_LAPACK
		const char *band_solver = "LAPACK dgbtrf/dgbtrs";
#else
		const char *band_solver = "Numerical Recipes bandec/banbks";
#endif
		fprintf((*par).fout, " FD preconditioner (%s): J_FD assembly + RCM = %3.3e s, band LU = %3.3e s, %d solves = %3.3e s\n",
			band_solver, JFD.timers[0], JFD.timers[1], (int) JFD.timers[3], JFD.timers[2]); fflush(0);
	}
	free_bandMatrix(par, &JFD);
	free_dvector(F,    0, Ntotal);
	free_dvector(DX,   0, Ntotal);
	free_dvector(D,    0, Ntotal);
	return iter;
}
//-----------------------------------------------------------------------------
int Newton_Status(double norm, double norm_prev, double norm_initial)
{	// Newton stopping criterion, evaluated after each update:
	// 1: converged to Newton_tol (ROW_SCALING 0, absolute) or Newton_tol_scaled*|D F_initial| (ROW_SCALING 1);
	// 2: stagnation, the residual no longer decreases by at least 1/Newton_stag
	//    (round-off floor of the discrete problem, which grows with the resolution); 0: continue
	double tol = (ROW_SCALING == 1) ? Newton_tol_scaled*norm_initial : Newton_tol;
	if(norm < tol) return 1;
	if(norm > Newton_stag*norm_prev) return 2;
	return 0;
}
//-----------------------------------------------------------------------------
void Newton_Report(parameters *par, int FLAG)
{
	if(FLAG == 0)
		fprintf((*par).fout, " Newton Raphson Method: Newton_itmax reached before |F| < Newton_tol or stagnation. Now move on to the next sequence element.\n");
	else if(FLAG == 2 && Newton_verb == 1)
		fprintf((*par).fout, " Newton Raphson Method: stopped on stagnation (residual floor)\n");
	else if(FLAG == 3)
		fprintf((*par).fout, " Newton Raphson Method: stopped, BiCGStab did not converge and |F| no longer decreases. Solution NOT converged.\n");
	fflush(0);
}
//-----------------------------------------------------------------------------
int bicgstab(parameters *par, double *X, double *DX, double *F, double *normres, JFD_Components JFD, double *D)
{	// Biconjugate Stabilized Gradient Method, see pages 1, 2, http://www.netlib.org/templates/
	// D == NULL: solves J DX = F. D != NULL (ROW_SCALING): solves the row-scaled system (D J) DX = D F, with the
	// preconditioner (D J_FD)^{-1} = J_FD^{-1} D^{-1}; r, s, normres and bicgstab_tol then refer to the scaled residual.
	int Ntotal=(*par).Ntotal,ntotal=Ntotal+1, iter, n, converged = 0, nsteps = 0;
	double alpha = 0., beta = 0., rho = 0., rho1 = 1., rhotol = 1e-50, omega = 1.0e-50, omegatol = 1e-50,
		*p, *ph, *q, *r, *rt, *s, *sh, *t, *u;

	p  = dvector(0, ntotal-1);		ph = dvector(0, ntotal-1);
	q  = dvector(0, ntotal-1);		r  = dvector(0, ntotal-1);
	s  = dvector(0, ntotal-1);		sh = dvector(0, ntotal-1);
	rt = dvector(0, ntotal-1);		t  = dvector(0, ntotal-1);
	u  = dvector(0, ntotal-1);	// D^{-1} p and D^{-1} s, input of the preconditioner (ROW_SCALING)
	
	
	// JFD (FD preconditioner) is now built in newton() and passed as argument
	// printf("m1=%d, m2=%d\n", JFD.m1, JFD.m2);
	// exit(-1);


	//-------- SOLVE BAND BRUTAL FORCE
	// double **J = dmatrix(0, Ntotal, 0, Ntotal), res, d;
	// int *indx  = ivector(0, Ntotal);
	// JacobianBand(par, X, J);
	// PrintMatrix(par, "Jacobian_Band.txt", J, 0, Ntotal, 0, Ntotal);

	// Jacobian(par, X, J);
	// PrintMatrix(par, "Jacobian.txt", J, 0, Ntotal, 0, Ntotal);
	

	// // ludcmp(J, Ntotal, indx, &d, 0);
	
	// printf("%d %d\n",JFD.m1, JFD.m2);
	// exit(-1);
	//---------



	double resprecond;

	// background X is fixed during the solve (also for non-linear problems: J = J(X) within one Newton step):
	// its derivatives are computed once here instead of in every J_times_DX call
	double *Xpar = dvector(0, nPar);
	derivs_2D W;
	allocate_derivs_2D(&W, ntotal);
	copy_X_to_W(par, X, W);
	Get_Derivatives(par, W);
	get_ExtraPar_from_X(par, X, Xpar);

	// 	compute initial residual rt = r = p = F - J*DX
	J_times_DX_W(par, W, Xpar, DX, r);	
	for (n = 0; n < ntotal; n++) rt[n] = r[n] = p[n] = (D == NULL) ? F[n] - r[n] : D[n]*(F[n] - r[n]);
	

	*normres = norm2(r, ntotal);
	if (*normres <= (*par).bicgstab_tol) converged = 1; // already converged: skip the loop, but still free the vectors below

	for (iter = 0; iter < bicgstab_itmax && !converged; iter++){
		nsteps = iter+1;
		rho = scalarproduct(rt, r, ntotal);
		if (fabs(rho) < rhotol)	  break;		
		if (iter > 0){ // compute direction vector p
			beta = (rho/rho1)*(alpha/omega);
			for (n = 0; n < ntotal; n++) 
				p[n] = r[n] + beta * (p[n] - omega * q[n]);
		}
		
		// compute direction adjusting vector ph and scalar alpha :		
		if (D == NULL) PreCond(par, JFD,  X, p, ph, &resprecond); //J_FD*ph=p (solve for ph)		
		else{ for (n = 0; n < ntotal; n++) u[n] = p[n]/D[n];  PreCond(par, JFD, X, u, ph, &resprecond); } // (D J_FD)*ph = p
		// PreCondLU(par, J, indx, X, p, ph, &res);
		
		J_times_DX_W(par, W, Xpar, ph, q);	// q = J*ph
		if (D != NULL) for (n = 0; n < ntotal; n++) q[n] *= D[n]; // q = D J ph
		alpha = rho/scalarproduct(rt, q, ntotal);
		
		for (n = 0; n < ntotal; n++) s[n] = r[n] - alpha * q[n];
			
		// early check of tolerance:
		*normres = norm2(s, ntotal);
	
		if (*normres <= (*par).bicgstab_tol){
			for (n = 0; n < ntotal; n++)
				DX[n] += alpha * ph[n];
			converged = 1;
			break;
		}
		// compute stabilizer vector sh and scalar omega:
		if (D == NULL) PreCond(par, JFD, X, s, sh, &resprecond);//J_FD*sh=s (solve for sh)
		else{ for (n = 0; n < ntotal; n++) u[n] = s[n]/D[n];  PreCond(par, JFD, X, u, sh, &resprecond); } // (D J_FD)*sh = s
		// PreCondLU(par, J, indx, X, s, sh, &res);

		J_times_DX_W(par, W, Xpar, sh, t);	// t = J*sh
		if (D != NULL) for (n = 0; n < ntotal; n++) t[n] *= D[n]; // t = D J sh
		omega = scalarproduct(t, s, ntotal) / scalarproduct(t, t, ntotal);
		
		// compute new solution approximation:
		for (n = 0; n < ntotal; n++) {
			if(n<ntotal) DX[n] += alpha * ph[n] + omega * sh[n];
			r[n]   = s[n] - omega * t[n];
		}		
		rho1 = rho;

		// are we done? 
		*normres = norm2(r, ntotal);
		if (bicgstab_verb == 1) {fprintf((*par).fout, "BiCGStab: iter = %2d  norm = %6.1e\r", iter+1, *normres);fflush(0); }
		if (*normres <= (*par).bicgstab_tol){ converged = 1; break; }
		
		if (fabs(omega) < omegatol)  break;
	}


	free_dvector(p,  0, ntotal-1);		free_dvector(ph, 0, ntotal-1); 
	free_dvector(q,  0, ntotal-1); 		free_dvector(r,  0, ntotal-1);
	free_dvector(s,  0, ntotal-1); 		free_dvector(sh, 0, ntotal-1); 
	free_dvector(rt, 0, ntotal-1); 		free_dvector(t,  0, ntotal-1);
	free_dvector(u,  0, ntotal-1);
	free_derivs_2D(&W, ntotal);			free_dvector(Xpar, 0, nPar);
		
	/* success! returns the number of BiCGStab steps (0 if the initial residual was already below tolerance) */
	if (converged){
		if (bicgstab_verb == 1){fprintf((*par).fout, "BiCGStab: iter = %2d  norm = %6.1e\n", nsteps, *normres);fflush(0); }
		return nsteps;
	}

	/* breakdown */
	if (fabs(rho) < rhotol) return -10;
	if (fabs(omega) < omegatol) return -11;

	/* iteration failed: bicgstab_itmax reached */
	return  -1;

	// free_dmatrix(J,    0, Ntotal, 0, Ntotal);
}
//--------------------------------------------------------------------------------------------------------------------
void get_BandMatrix(parameters *par, double *X, JFD_Components *JFD){

    int n=(*par).ntotal - nPar, N = n-1, NPar = nPar-1, i, m1_natural, m2_natural, maxcol;

    (*JFD).maxcol = maxcol = 2*nFields*STENCILSIZE; // interface rows couple to the stencils of two domains
    (*JFD).timers = dvector(0, 3);	fill0_dvector((*JFD).timers, 0, 4);
    double time_start = omp_get_wtime();
    
//  allocating the components of JFD
    (*JFD).J_UL         = dmatrix(0, N, 0, maxcol-1);	fill0_dmatrix((*JFD).J_UL,        0, n,   0, maxcol);
    (*JFD).cols_J_UL    = imatrix(0, N, 0, maxcol-1);	fill0_imatrix((*JFD).cols_J_UL,   0, n,   0, maxcol);
    (*JFD).ncols_J_UL   = ivector(0, N);				fill0_ivector((*JFD).ncols_J_UL,  0, n);

    if(nPar>0){
      (*JFD).J_UR         = dmatrix(0, N, 0, NPar);		fill0_dmatrix((*JFD).J_UR,        0, n,   0, nPar);
      (*JFD).J_LL         = dmatrix(0, NPar, 0, N);		fill0_dmatrix((*JFD).J_LL,        0, nPar,0, n);
      (*JFD).J_LR         = dmatrix(0, NPar, 0, NPar);	fill0_dmatrix((*JFD).J_LR,        0, nPar,      0, nPar);
    }   

    Get_JFD_Matrix(par, X, JFD);

//  ordering of the band matrix: Reverse Cuthill-McKee on the sparsity pattern of J_FD
    (*JFD).n_of_Index   = ivector(0, N);
    (*JFD).Index_of_n   = ivector(0, N);
    (*JFD).row_scale    = dvector(0, N);
    for(i=0; i<n; i++) (*JFD).n_of_Index[i] = (*JFD).Index_of_n[i] = i;
    Get_Bandwidth(par, *JFD, (*JFD).n_of_Index, &m1_natural, &m2_natural);

    Get_RCM_Ordering(n, (*JFD).ncols_J_UL, (*JFD).cols_J_UL, (*JFD).n_of_Index, (*JFD).Index_of_n);
    Get_Bandwidth(par, *JFD, (*JFD).n_of_Index, &(*JFD).m1, &(*JFD).m2);

    if (Newton_verb == 1){
      fprintf((*par).fout, " FD preconditioner: n = %d, bandwidth (m1, m2): natural ordering = (%d, %d), RCM ordering = (%d, %d)\n",
              n, m1_natural, m2_natural, (*JFD).m1, (*JFD).m2);fflush(0);
    }

    (*JFD).timers[0] = omp_get_wtime() - time_start; // J_FD assembly + RCM ordering

#ifdef USE_LAPACK
    (*JFD).ldab         = 2*(*JFD).m1 + (*JFD).m2 + 1;
    (*JFD).AB           = (double *) calloc((size_t)(*JFD).ldab * (size_t)n, sizeof(double));
    (*JFD).ipiv         = (int *)    malloc((size_t)n * sizeof(int));
    if((*JFD).AB == NULL || (*JFD).ipiv == NULL){ fprintf(stderr, "get_BandMatrix: allocation of the LAPACK band matrix failed (n = %d, ldab = %d)\n", n, (*JFD).ldab); exit(1); }
#else
    int m1_alloc = maximum2((*JFD).m1, 1);
    (*JFD).K_UL         = dmatrix(1, n, 1, (*JFD).m1+(*JFD).m2+1); fill0_dmatrix((*JFD).K_UL,    1, n+1, 1, (*JFD).m1+(*JFD).m2+2);    
    (*JFD).Kl_UL        = dmatrix(1, n, 1, m1_alloc);			   fill0_dmatrix((*JFD).Kl_UL,   1, n+1, 1, m1_alloc+1);
    (*JFD).iK_UL        = ivector(1, n);						   fill0_ivector((*JFD).iK_UL,   1, n+1);
#endif
//     
    if(nPar>0){
      (*JFD).K_UR        = dmatrix(1, n,    1, nPar);			   fill0_dmatrix((*JFD).K_UR,    1, n+1,   1, nPar+1);
      (*JFD).K_LR        = dmatrix(1, nPar,    1, nPar);  		   fill0_dmatrix((*JFD).K_LR,    1, nPar+1,1, nPar+1);    
      (*JFD).indx_LR     = ivector(1, nPar); 				       fill0_ivector((*JFD).indx_LR, 1, nPar+1);
    }

    Get_JFD_Components(par,X, JFD);
   return;
}
//----------------------------------------------------------
void free_bandMatrix(parameters *par,JFD_Components *JFD){

  int n=(*par).ntotal - nPar, N = n-1, NPar = nPar-1,       
      maxcol = (*JFD).maxcol;

  free_dmatrix((*JFD).J_UL, 0, N, 0, maxcol-1);
  if(nPar>0){
    free_dmatrix((*JFD).J_UR, 0, N, 0, NPar);
    free_dmatrix((*JFD).J_LL, 0, NPar, 0, N);
    free_dmatrix((*JFD).J_LR, 0, NPar, 0, NPar);
    
    free_dmatrix((*JFD).K_UR, 1, n,    1, nPar);
    free_dmatrix((*JFD).K_LR, 1, nPar,    1, nPar);
    free_ivector((*JFD).indx_LR, 1, nPar);
  }
  
  
  free_imatrix((*JFD).cols_J_UL, 0, N, 0, maxcol-1);
  free_ivector((*JFD).ncols_J_UL , 0, N);	  
#ifdef USE_LAPACK
  free((*JFD).AB);
  free((*JFD).ipiv);
#else
  int m1_alloc = maximum2((*JFD).m1, 1);
  free_dmatrix((*JFD).K_UL , 1, n,    1, (*JFD).m1+(*JFD).m2+1);
  free_dmatrix((*JFD).Kl_UL, 1, n,    1, m1_alloc);
  free_ivector((*JFD).iK_UL, 1, n);
#endif
  free_dvector((*JFD).timers, 0, 3);

  free_ivector((*JFD).n_of_Index, 0, N);
  free_ivector((*JFD).Index_of_n, 0, N);
  free_dvector((*JFD).row_scale, 0, N);

  return;
}
// -------------------------------------------------------------------------------
void Get_Interface_gridpoints(parameters *par, int iDom, int iEdge, int ai0_box, int ai1_box, int aj0_box, int aj1_box, 
                              int *mdom, int *adom, int *ai0, int *ai1, int *aj0, int *aj1)
{	// If the box [ai0_box, ai1_box] x [aj0_box, aj1_box] of domain iDom touches the edge iEdge, and this edge is 
	// glued to a neighbouring domain (see set_Interfaces), then the interface conditions of the neighbouring domain 
	// read the field at the box points on that edge. The corresponding interface points of the neighbouring domain 
	// are appended to the list (adom, ai0, ai1, aj0, aj1).
	int jDom  = (*par).Interface_Dom[iDom][iEdge],
	    jEdge = (*par).Interface_Edge[iDom][iEdge],
	    t0, t1; // tangential index range on the edge

	if(jDom < 0) return;

	switch(iEdge){
		case EDGE_1_LHS: if(ai0_box != 0)              return;  t0 = aj0_box; t1 = aj1_box; break;
		case EDGE_1_RHS: if(ai1_box != (*par).N1[iDom])   return;  t0 = aj0_box; t1 = aj1_box; break;
		case EDGE_2_LHS: if(aj0_box != 0)              return;  t0 = ai0_box; t1 = ai1_box; break;
		case EDGE_2_RHS: if(aj1_box != (*par).N2[iDom])   return;  t0 = ai0_box; t1 = ai1_box; break;
		default:
			fprintf(stderr, "Error in Get_Interface_gridpoints: iEdge = %d does not exist\n", iEdge);
			exit(-1);
	}

	adom[*mdom] = jDom;
	switch(jEdge){
		case EDGE_1_LHS: ai0[*mdom] = ai1[*mdom] = 0;            aj0[*mdom] = t0; aj1[*mdom] = t1; break;
		case EDGE_1_RHS: ai0[*mdom] = ai1[*mdom] = (*par).N1[jDom]; aj0[*mdom] = t0; aj1[*mdom] = t1; break;
		case EDGE_2_LHS: aj0[*mdom] = aj1[*mdom] = 0;            ai0[*mdom] = t0; ai1[*mdom] = t1; break;
		case EDGE_2_RHS: aj0[*mdom] = aj1[*mdom] = (*par).N2[jDom]; ai0[*mdom] = t0; ai1[*mdom] = t1; break;
		default:
			fprintf(stderr, "Error in Get_Interface_gridpoints: jEdge = %d does not exist\n", jEdge);
			exit(-1);
	}
	*mdom += 1;
}
// -------------------------------------------------------------------------------
void Get_gridpoints(parameters *par, int n, int *mdom, int *adom, int *ai0, int *ai1, int *aj0, int *aj1)
{	// Getting the relevant gridpoints at which for a given unit vector DX the evaluation of the
	// field equations and boundary conditions yields a non-vanishing entry for J*DX
	// At the exit:
	//      mdom: number of boxes (at most 1+nEdges) within which relevant gridpoints are located
	//      for (jdom = 0; jdom < mdom; jdom ++) :
	//          adom[jdom]: contains the number of the domain of the box jdom 
	//                      (jdom = 0: stencil box in the domain of the unit vector; jdom > 0: interface points of neighbours)
	//           ai0[jdom]: contains the minimal x1-index of gridpoints in the domain adom[jdom]
	//           ai1[jdom]: contains the maximal x1-index of gridpoints in the domain adom[jdom]
	//           aj0[jdom]: contains the minimal x2-index of gridpoints in the domain adom[jdom]
	//           aj1[jdom]: contains the maximal x2-index of gridpoints in the domain adom[jdom]

	int idom, iF, i, j, iEdge, N1, N2, d = FD_ORDER/2 + 1; // d: reach of the FD stencils in Get_DerivativesFinDif_grid
	
	Get_Indices_From_Index(par, n, &idom, &iF, &i, &j);
		
	N1 = (*par).N1[idom];              
	N2 = (*par).N2[idom];

	*mdom   = 1;
	adom[0] = idom;
	ai0[0]  = maximum2(0,i-d);
	ai1[0]  = minimum2(i+d,N1);
	aj0[0]  = maximum2(0,j-d);
	aj1[0]  = minimum2(j+d,N2);

	for(iEdge=0; iEdge<nEdges; iEdge++)
		Get_Interface_gridpoints(par, idom, iEdge, ai0[0], ai1[0], aj0[0], aj1[0], mdom, adom, ai0, ai1, aj0, aj1);

	return;
}
//----------------------------------------------------------------------------------------------------------
void Get_JFD_Matrix(parameters *par, double *X, JFD_Components *JFD){ // Calculating JFD (rows and columns in storage indices)
	int iDom, N1, N2,
	    ntotal=(*par).ntotal, 
	    n=ntotal - nPar, N = n-1,
	    iDom_col, iF, i, j, row, column, mcol, ii, jj, J, i0, i1, j0, j1, jdom,
	    mdom, adom[1+nEdges], ai0[1+nEdges], aj0[1+nEdges], ai1[1+nEdges], aj1[1+nEdges],
	    *row_stamp;
	
	
	double *Eq=dvector(0, nFields-1), *EqPar=dvector(0,nPar),
	*ExtraParameters=dvector(0,nPar), *DExtraParameters=dvector(0,nPar);

	derivs_2D W, DW;	
	allocate_derivs_2D(&W, ntotal);
	
	copy_X_to_W(par, X, W);
	Get_Derivatives(par, W);	
	get_ExtraPar_from_X(par, X, ExtraParameters);
	
	allocate_derivs_2D(&DW, ntotal);
	fill0_derivs_2D(DW, ntotal);	// only once: inside the loop, DW is reset only where it was set
	fill0_dvector(DExtraParameters,0,nPar);

	row_stamp = ivector(0, N); // row_stamp[row] = last column for which row was evaluated
	for(row=0; row<n; row++) row_stamp[row] = -1;

	for(column = 0; column < n; column ++){	
		Get_Indices_From_Index(par, column, &iDom_col, &iF, &i, &j);
		Get_gridpoints(par, column, &mdom, adom, ai0, ai1, aj0, aj1);

		// unit vector DX = e_column: its FD derivatives are non-vanishing only within the stencil box (adom[0] = iDom_col)
		DW.d0[column]=1.;
		for(jj=aj0[0]; jj<=aj1[0]; jj++)
			for(ii=ai0[0]; ii<=ai1[0]; ii++)
				Get_DerivativesFinDif_grid(par, ii, jj, iF, iDom_col, DW);
		
		for(jdom=0; jdom < mdom; jdom++){
			iDom = adom[jdom];
			i0   = ai0[jdom];	i1 = ai1[jdom];
			j0   = aj0[jdom]; j1 = aj1[jdom]; 
			N1=(*par).N1[iDom]; 
			N2=(*par).N2[iDom]; 
 		
			for(jj=j0; jj<=j1; jj++){
				for(ii=i0; ii<=i1; ii++){
					if(ii*jj*( ii-N1 )*( jj-N2 )!=0 )
						LinearFieldEquations(par, W, DW, ExtraParameters, DExtraParameters, iDom, ii, jj, Eq);    		
					else
						LinearBoundaryCondition(par, W, DW, ExtraParameters, DExtraParameters, iDom, ii, jj, Eq);

					for(J=0;J<nFields; J++){
						row = Index(par, iDom, J, ii, jj);
						if(row_stamp[row] == column) continue; // row already evaluated for this column
						row_stamp[row] = column;

						if (fabs(Eq[J]) > TINY){
							mcol = (*JFD).ncols_J_UL[row];
							if(mcol >= (*JFD).maxcol){
								fprintf(stderr, "Error in Get_JFD_Matrix: row %d has more than maxcol = %d non-vanishing entries\n", row, (*JFD).maxcol);
								exit(-1);
							}
							(*JFD).cols_J_UL[row][mcol] =  column;
							(*JFD).J_UL[row][mcol]      =  Eq[J];
							(*JFD).ncols_J_UL[row]     +=  1;
						}
					}
				}
			}
		}

		for(J=0; J<nPar; J++){
			LinearParameterEquations(par, W, DW, ExtraParameters, DExtraParameters, EqPar);
			(*JFD).J_LL[J][column]=EqPar[J];
		}

		// reset DW only within the stencil box (avoids an O(n) reset per column, i.e. O(n^2) in total)
		for(jj=aj0[0]; jj<=aj1[0]; jj++)
			for(ii=ai0[0]; ii<=ai1[0]; ii++)
				fill0_derivs_2D_atIndex(DW, Index(par, iDom_col, iF, ii, jj));
	}
	
	for(column = 0; column < nPar; column ++){
		DExtraParameters[column]=1.;
		
		for(iDom=0; iDom<nDom; iDom++){
			N1=(*par).N1[iDom];
			N2=(*par).N2[iDom];
			for(jj=0; jj<=N2; jj++){
				for(ii=0; ii<=N1; ii++){
					if(ii*jj*( ii-N1 )*( jj-N2 )!=0 )
						LinearFieldEquations(par, W, DW, ExtraParameters, DExtraParameters, iDom, ii, jj, Eq);
					else
						LinearBoundaryCondition(par, W, DW, ExtraParameters, DExtraParameters, iDom, ii, jj, Eq);

					for(J=0; J<nFields; J++){
						int Indx = Index(par, iDom, J, ii, jj);
						(*JFD).J_UR[Indx][column] = Eq[J];
					}
				}
			}
		}

		for(J=0; J<nPar; J++){
			LinearParameterEquations(par, W, DW, ExtraParameters, DExtraParameters, EqPar);
			(*JFD).J_LR[J][column] = EqPar[J];
		}
		DExtraParameters[column]=0.;
	}
	

	free_derivs_2D(&W, ntotal);
	free_derivs_2D(&DW, ntotal);
	free_ivector(row_stamp, 0, N);
	free_dvector(Eq, 0, nFields-1);
	free_dvector(ExtraParameters, 0, nPar);
	free_dvector(DExtraParameters, 0, nPar);
	free_dvector(EqPar, 0, nPar);

	return;
}
//----------------------------------------------------------------------------------------------------------
void Get_Bandwidth(parameters *par, JFD_Components JFD, int *n_of_Index, int *m1, int *m2){
	// Lower (m1) and upper (m2) bandwidth of J_UL in the ordering n_of_Index
	int n=(*par).ntotal - nPar, row, k, r, c;

	*m1 = *m2 = 0;
	for(row=0; row<n; row++){
		r = n_of_Index[row];
		for(k=0; k<JFD.ncols_J_UL[row]; k++){
			c = n_of_Index[JFD.cols_J_UL[row][k]];
			if(c > r) *m2 = maximum2(*m2, c-r);
			else      *m1 = maximum2(*m1, r-c);
		}
	}
	return;
}
// //-----------------------------------------------------------------------------
void Get_JFD_Components(parameters *par, double *X, JFD_Components *JFD){
// Calculates the remaining components of JFD
 // Note: For the band-matrix operations we use the 'Numerical Recipes in C'
 // which provide the corresponding routines for matrices and vectors with indices
 // starting from 1. Rows and columns of K_UL follow the ordering n_of_Index.
	int n=(*par).ntotal - nPar, N = n-1,
	    m1=(*JFD).m1, m2=(*JFD).m2,
		j, k, row_K, col_K, col_J;
	double d=-1., row_max;

	for(j=0; j<n; j++){
		row_max = 0.;
		for(k=0; k < (*JFD).ncols_J_UL[j]; k++) row_max = dmaximum2(row_max, fabs((*JFD).J_UL[j][k]));
		(*JFD).row_scale[j] = row_max > 0. ? 1./row_max : 1.;

#ifdef USE_LAPACK
		row_K = (*JFD).n_of_Index[j];   // LAPACK: offset 0, column-major band storage
		for(k=0; k < (*JFD).ncols_J_UL[j]; k++){
			col_J = (*JFD).cols_J_UL[j][k];
			col_K = (*JFD).n_of_Index[col_J];
			(*JFD).AB[(size_t)(m1+m2+row_K-col_K) + (size_t)col_K*(*JFD).ldab] = (*JFD).J_UL[j][k]*(*JFD).row_scale[j];	// writing K (equilibrated)
		}
#else
		row_K = (*JFD).n_of_Index[j]+1; // see Note
		for(k=0; k < (*JFD).ncols_J_UL[j]; k++){
			col_J = (*JFD).cols_J_UL[j][k];
			col_K = (*JFD).n_of_Index[col_J]+1; // see Note
			(*JFD).K_UL[row_K][m1+1+col_K-row_K] = (*JFD).J_UL[j][k]*(*JFD).row_scale[j];	// writing K (equilibrated)
		}
#endif
	}

	// PrintMatrix(par, "K_UL_Band.txt", (*JFD).K_UL, 1, n, 1, (*JFD).m1+(*JFD).m2+1);
	
	double time_start = omp_get_wtime();
#ifdef USE_LAPACK
	// LU-decomposition of K with partial pivoting, LAPACK dgbtrf (blocked)
	int info = 0, kl = m1, ku = m2;
	dgbtrf_(&n, &n, &kl, &ku, (*JFD).AB, &(*JFD).ldab, (*JFD).ipiv, &info);
	if(info != 0){ fprintf(stderr, "Get_JFD_Components: dgbtrf failed, info = %d\n", info); exit(1); }
	(void) d;
#else
	// Calculating the LU-decomposition of K; introducing Kl and iK,
	// see 'Numerical Recipes in C' pages 51-54
	bandec((*JFD).K_UL, n, m1, m2, (*JFD).Kl_UL, (*JFD).iK_UL, &d);
#endif
	(*JFD).timers[1] += omp_get_wtime() - time_start;
	
	if(nPar>0){
	  
	  double *col_J_UR=dvector(0,N);
	  
	  int iF, jF;
	  for(iF=0; iF<nPar; iF++){
	    for(j=0; j<n; j++) col_J_UR[j] = (*JFD).J_UR[j][iF];
	    
	    Solve_JFD_UL(par, *JFD, col_J_UR);
	    
	    for(j=0; j<n; j++) (*JFD).K_UR[j+1][iF+1] = col_J_UR[j];
	  }
	  
	  for(iF=0; iF<nPar; iF++){
	    for(jF=0; jF<nPar; jF++){
	      (*JFD).K_LR[iF+1][jF+1] = (*JFD).J_LR[iF][jF];
	      
	      for(j=0; j<n; j++)
		(*JFD).K_LR[iF+1][jF+1] -= (*JFD).J_LL[iF][j] * (*JFD).K_UR[j+1][jF+1];	      
	    }
	  }
	  
	  double d_LR;
	  
	  ludcmp((*JFD).K_LR, nPar, (*JFD).indx_LR, &d_LR, 1);		  
	  
	  free_dvector(col_J_UR,0,N);	  
	}
}
// -------------------------------------------------------------------
void Solve_JFD_UL(parameters *par, JFD_Components JFD, double *b){
	// Solves J_UL * x = b in place (b and x in storage indices), 
	// using the band LU decomposition of K_UL (rows/columns in the ordering n_of_Index, rows equilibrated)
	int n=(*par).ntotal - nPar, k;
	double *c = dvector(0, n-1), time_start = omp_get_wtime();

	for(k=0; k<n; k++) c[JFD.n_of_Index[k]] = b[k]*JFD.row_scale[k];
#ifdef USE_LAPACK
	int info = 0, kl = JFD.m1, ku = JFD.m2, nrhs = 1;
	dgbtrs_("N", &n, &kl, &ku, &nrhs, JFD.AB, &JFD.ldab, JFD.ipiv, c, &n, &info, 1);
	if(info != 0){ fprintf(stderr, "Solve_JFD_UL: dgbtrs failed, info = %d\n", info); exit(1); }
#else
	banbks(JFD.K_UL, n, JFD.m1, JFD.m2, JFD.Kl_UL, JFD.iK_UL, c);
#endif
	for(k=0; k<n; k++) b[k] = c[JFD.n_of_Index[k]];

	free_dvector(c, 0, n-1);
	JFD.timers[2] += omp_get_wtime() - time_start;
	JFD.timers[3] += 1.;
}
// -------------------------------------------------------------------
void PreCond(parameters *par, JFD_Components JFD, double *X, double *b, double *Y, double *res){	// Newton Raphson Method, see pages 1, 2
	int Ntotal = (*par).Ntotal, n=(*par).ntotal - nPar, N = n-1, jF, j;
	double *c_U, *c_L;
	
	c_U=dvector(0, N);
	copy_dvector(c_U, b, 0, n);
	
	Solve_JFD_UL(par, JFD, c_U);
	
	for(j=0; j<n; j++)
	  Y[j] = c_U[j];
	
	
	
	if(nPar>0){
	  
	  c_L=dvector(1, nPar);
	  
	  for(jF=0; jF<nPar; jF++){
	    c_L[jF+1]=b[Ntotal-jF];
	    
	    for(j=0; j<n; j++)
	      c_L[jF+1]-= JFD.J_LL[jF][j]*c_U[j];
	  }
	
	  lubksb(JFD.K_LR, nPar, JFD.indx_LR, c_L, 1);
	
	  for(jF=0; jF<nPar; jF++)	  
	    Y[Ntotal-jF] = c_L[jF+1];
	
	
	  
	  for(j=0; j<n; j++)
	    for(jF=0; jF<nPar; jF++) 
	      Y[j] -= JFD.K_UR[j+1][jF+1]*c_L[jF+1];	  
	
	  free_dvector(c_L, 1, nPar);
	 }
	
	free_dvector(c_U, 0, N);
	
	
	

}
// -------------------------------------------------------------------
void PreCondLU(parameters *par, double **J, int *indx, double *X, double *b, double *Y, double *res)
{	// Newton Raphson Method, see pages 1, 2
	int Ntotal = (*par).Ntotal, ntotal=Ntotal+1;
	
	copy_dvector(Y, b, 0, ntotal); 
	lubksb(J, Ntotal, indx, Y, 0);	
}
// -------------------------------------------------------------------
int newton_error(parameters *par, double *X)
{	// Newton Raphson Method, see pages 1, 2
	int Ntotal = (*par).Ntotal, ntotal=Ntotal+1, iter=-1;
	double *F, norm;
	
	
	

	
	F     = dvector(0, Ntotal);
		
	F_of_X(par, X, F);
// 	PrintVector(par, F, 0, Ntotal);

	norm = norm2(F, ntotal);
	
	

		printf(" Newton Raphson Method: Initial Residual: \t |F| = %e \n", norm);fflush(0);
		printf(" ------------------------------------------------------------------\n");fflush(0);

	free_dvector(F,    0, Ntotal);
	return iter;
}
//-----------------------------------------------------------------------------
// -------------------------------------------------------------------
void Get_Row_Scale_from_JFD(parameters *par, JFD_Components JFD, double *D)
{	// Row scaling of the Newton/BiCGStab system: D_j = JFD.row_scale[j] = 1/max_k|J_FD[j][k]| for the field rows,
	// 1 for the nPar parameter rows
	int Ntotal = (*par).Ntotal, n = (*par).ntotal - nPar, j;
	for(j=0; j<=Ntotal; j++) D[j] = (j < n) ? JFD.row_scale[j] : 1.;
}
// -------------------------------------------------------------------
void Get_Row_Scale(parameters *par, double *X, double *D)
{	// Same D as Get_Row_Scale_from_JFD, from J_FD alone (no RCM ordering, no band LU): for newton_direct
	int n = (*par).ntotal - nPar, N = n-1, NPar = nPar-1, j, k, maxcol = 2*nFields*STENCILSIZE;
	double row_max;
	JFD_Components JFD;

	JFD.maxcol     = maxcol;
	JFD.J_UL       = dmatrix(0, N, 0, maxcol-1);	fill0_dmatrix(JFD.J_UL,       0, n, 0, maxcol);
	JFD.cols_J_UL  = imatrix(0, N, 0, maxcol-1);	fill0_imatrix(JFD.cols_J_UL,  0, n, 0, maxcol);
	JFD.ncols_J_UL = ivector(0, N);					fill0_ivector(JFD.ncols_J_UL, 0, n);
	if(nPar>0){
		JFD.J_UR = dmatrix(0, N, 0, NPar);			fill0_dmatrix(JFD.J_UR, 0, n,    0, nPar);
		JFD.J_LL = dmatrix(0, NPar, 0, N);			fill0_dmatrix(JFD.J_LL, 0, nPar, 0, n);
		JFD.J_LR = dmatrix(0, NPar, 0, NPar);		fill0_dmatrix(JFD.J_LR, 0, nPar, 0, nPar);
	}
	Get_JFD_Matrix(par, X, &JFD);

	for(j=0; j<n; j++){
		row_max = 0.;
		for(k=0; k < JFD.ncols_J_UL[j]; k++) row_max = dmaximum2(row_max, fabs(JFD.J_UL[j][k]));
		D[j] = row_max > 0. ? 1./row_max : 1.;
	}
	for(j=n; j<=(*par).Ntotal; j++) D[j] = 1.;

	free_dmatrix(JFD.J_UL, 0, N, 0, maxcol-1);
	free_imatrix(JFD.cols_J_UL, 0, N, 0, maxcol-1);
	free_ivector(JFD.ncols_J_UL, 0, N);
	if(nPar>0){
		free_dmatrix(JFD.J_UR, 0, N, 0, NPar);
		free_dmatrix(JFD.J_LL, 0, NPar, 0, N);
		free_dmatrix(JFD.J_LR, 0, NPar, 0, NPar);
	}
}
// -------------------------------------------------------------------
double norm2_scaled(double *F, double *D, int n)
{	// |D F| (2-norm); D == NULL: |F|
	int j;
	double sum = 0.;
	if(D == NULL) return norm2(F, n);
	for(j=0; j<n; j++) sum += D[j]*F[j]*D[j]*F[j];
	return sqrt(sum);
}
// -------------------------------------------------------------------
void Residual_Report(parameters *par, double *X, double *D)
{	// Residual of the final solution, unscaled |F| and row-scaled |D F|, split by domain and by grid-point class:
	// interior (field equations) and the four edges x1 = +1 (j1 = 0), x1 = -1 (j1 = N1), x2 = +1 (j2 = 0), x2 = -1 (j2 = N2),
	// whose rows hold the interface, pole or (degenerate) field equations chosen in BoundaryCondition; corners count in both edges.
	int Ntotal = (*par).Ntotal, ntotal = Ntotal+1, iDom, iF, j1, j2, N1, N2, c, Indx;
	double *F = dvector(0, Ntotal), maxF[5], maxDF[5];
	const char *cname[5] = {"interior", "j1=0", "j1=N1", "j2=0", "j2=N2"};

	F_of_X(par, X, F);
	fprintf((*par).fout, " Residual of the solution: |F| = %e, |D F| = %e (max|F| / max|D F| per domain and grid-point class)\n",
		norm2(F, ntotal), norm2_scaled(F, D, ntotal));
	for(iDom=0; iDom<nDom; iDom++){
		N1 = (*par).N1[iDom];	N2 = (*par).N2[iDom];
		for(c=0; c<5; c++) maxF[c] = maxDF[c] = 0.;
		for(j2=0; j2<=N2; j2++){
			for(j1=0; j1<=N1; j1++){
				int in[5] = { j1*j2*(j1-N1)*(j2-N2) != 0, j1 == 0, j1 == N1, j2 == 0, j2 == N2 };
				for(iF=0; iF<nFields; iF++){
					Indx = Index(par, iDom, iF, j1, j2);
					for(c=0; c<5; c++) if(in[c]){
						maxF[c]  = dmaximum2(maxF[c],  fabs(F[Indx]));
						maxDF[c] = dmaximum2(maxDF[c], fabs(D[Indx]*F[Indx]));
					}
				}
			}
		}
		fprintf((*par).fout, "   D%d:", iDom);
		for(c=0; c<5; c++) fprintf((*par).fout, "  %s %8.2e / %8.2e", cname[c], maxF[c], maxDF[c]);
		fprintf((*par).fout, "\n");
	}
	fflush(0);
	free_dvector(F, 0, Ntotal);
}
