#include "Solve_PDE.h"

void set_parameters(parameters *par, int N, int m, double r0_over_M, double a_over_M){
	(*par).TEST_Func_FLAG = 0;	//0: No Test Function; 1: Test Function

	//INPUT PHYSICAL PARAMETERS------------------------------------
	// Orbit orientation (Ref. 7, Sec. III A): the spin a takes both signs and phi is oriented with the particle (Omega_phi > 0).
	// a > 0: prograde orbit; a < 0: retrograde orbit. kappa, Omega_h and phi_*(sigma) carry the sign of a.
	// Mode m of a retrograde orbit corresponds to mode -m in the convention a >= 0 with Omega_phi < 0.
	(*par).rho_min=0.;
	(*par).a_over_M = a_over_M; //Black Hole spin in units of M (signed)
	if( fabs(a_over_M) >= 1. ){
		fprintf(stderr, "Error in set_parameters: |a/M| = %lf must be < 1\n", fabs(a_over_M));
		exit(1);
	}

	// ORBIT_FLAG 0: r0_over_M is the Boyer-Lindquist orbital radius.
	// ORBIT_FLAG 1: r0_over_M is the Schwarzschild radius r_S with the same orbital frequency, M Omega0 = (r_S/M)^(-3/2);
	//               the Kerr radius follows from M Omega0 = 1/((r0/M)^(3/2) + a/M): r0 = (r_S^(3/2) - a)^(2/3) (a signed).
	int ORBIT_FLAG = 0;
	if( ORBIT_FLAG == 1 )
		(*par).r0_over_M = pow( pow(r0_over_M, 1.5) - a_over_M, 2./3. );
	else
		(*par).r0_over_M = r0_over_M; //Particle's orbital radius in units of M
	{
		// ISCO (Bardeen, Press, Teukolsky 1972), signed a: a > 0 prograde, a < 0 retrograde
		double a = a_over_M,
			   Z1 = 1. + cbrt(1. - sqr(a))*( cbrt(1. + a) + cbrt(1. - a) ),
			   Z2 = sqrt( 3.*sqr(a) + sqr(Z1) ),
			   r_isco = 3. + Z2 - copysign( sqrt( (3. - Z1)*(3. + Z1 + 2.*Z2) ), a );
		if( (*par).r0_over_M < r_isco )
			printf("WARNING in set_parameters: r0/M = %lf is below the ISCO r_isco/M = %lf for a/M = %lf (unstable circular orbit)\n", (*par).r0_over_M, r_isco, a);
	}

	(*par).rh_over_M = 1. + sqrt( 1. - sqr((*par).a_over_M) ); //Event Horizon radius in units of M
	(*par).rC_over_M = 1. - sqrt( 1. - sqr((*par).a_over_M)); //Cauchy Horizon radius in units of M
	(*par).kappa = (*par).a_over_M/(*par).rh_over_M; //Black Hole spin in units of rh
	(*par).sigma_hrz = 1.;
	(*par).sigma_Cauchy = 1./sqr((*par).kappa);
	
	(*par).lambda_over_M =(*par).rh_over_M; //Hyperboloidal Length Scale in units of M
	(*par).rho_1 = 0. ; // Radial fixing Gauge
	//	   (*par).rh_over_M/(*par).lambda_over_M * sqr((*par).kappa) // Cauchy fixing Gauge
	(*par).rho_0 = (*par).rh_over_M/(*par).lambda_over_M - (*par).rho_1; //Hyperboloidal Radial Gauge
	if((*par).rho_1 != 0.){
		printf("ATTENTION: CAUCHY FIXING GAUGE NOT FULLY TESTED\n");
		pause();
	}
	
	(*par).spin = -2; //Field's spin weight: this code is for s = -2 (Weyl scalar psi_4); the scalar field is in ScalarKerrCircular_QuadDomain
	(*par).m = m; //Azimutal Mode


	double f0, df0_dr, sigma0, dsigma_dr_0;
	func_sigma_of_r(par, (*par).r0_over_M, &sigma0, &dsigma_dr_0);
	(*par).sigma0 = sigma0;
	func_f(par, (*par).r0_over_M, &f0, &df0_dr);
	(*par).f0 = f0; 
	
		
	// sqrt(f0) = B = sqrt[(1-sigma0)(1-kappa^2 sigma0)], Ref. 7 Eq. (95). With WT_scale = 1, sigma_+ = (1+sigma0)/2 and sigma_- = sigma0 sigma_+ (Eqs. (100), (106))
	(*par).WT_scale = 1.; //Worldtube scale 0 < s <= 1 (Ref. 7, App. B): eta -> s eta, domains 0 and 3 stay attached
	if( !((*par).WT_scale > 0. && (*par).WT_scale <= 1.) ){
		fprintf(stderr, "Error in set_parameters: WT_scale = %lf must be in (0, 1]\n", (*par).WT_scale);
		exit(1);
	}
	(*par).eta = (*par).WT_scale*(1 - sigma0)/(sigma0*sqrt(f0)*(1+sigma0)); //Size of Excition Region in R = eta rh, with R = radius in particle' s frame

	(*par).r_plus_over_M  = (*par).r0_over_M + sqrt(f0)* (*par).eta * (*par).rh_over_M; //Effective Source outter boundary in units of M
	(*par).r_minus_over_M = (*par).r0_over_M - sqrt(f0)* (*par).eta * (*par).rh_over_M; //Effective Source inner boundary in units of M	

	double sigma_minus, dsigma_dr_minus, sigma_plus, dsigma_dr_plus;
	
	func_sigma_of_r(par, (*par).r_plus_over_M, &sigma_minus, &dsigma_dr_minus);
	func_sigma_of_r(par, (*par).r_minus_over_M, &sigma_plus, &dsigma_dr_plus);
	
	(*par).sigma_minus = sigma_minus;
	(*par).sigma_plus =  sigma_plus;

	//RESOLUTION INPUT DATA ------------------------------------
	sprintf((*par).grid_1_PuncSeff, "Gauss"); //Grid 	
	(*par).N1_PuncSeff = 50;

	// along chi_2 the effective source is evaluated on the D2 grid of the solver: grid_2_PuncSeff and N2_PuncSeff
	// are set from D2 below (Puncture_EffectiveSource.c)
	
	
	//INPUT NUMERICAL RESOLUTION------------------------------------
	//-1:Debug Error in function F
	// 0: SVN Decomposition
	// 1: Direct LU Inversion
	// 2: Iterative BiCGStab w/ FinDif Preconditioner
	
	(*par).SOLVER_METHOD = 2;
		
	int N1, N1_ptcl, N2;
	N1=N/2;      //chi_1 of D0, D3: sigma direction
	N1_ptcl=N;   //chi_1 of D1, D2: around the particle (D1 and D2 are glued node by node in j1, so equal)
	N2=N;

	(*par).Dom_scri = 0;
	(*par).Dom_bulk = 1;
	(*par).Dom_ptcl = 2;
	(*par).Dom_hrzn = 3;

	
	(*par).CoordMap_FLAG = 2;
	
	int iDom;
	//------- Set Up Domain 0--------------------------------
	iDom = (*par).Dom_scri;
	//DIRECTION 1
	sprintf((*par).grid_1[iDom], "Lobatto"); //Grid 
	(*par).N1[iDom]   =  N1 ; //Resolution 
	
	(*par).AnMR_x_boundary_1[iDom]= 1.; //AnMR at Left (-1) or Right (1) Boundary
	(*par).AnMR_kappa_1[iDom] = 0.; //AnMR Parameter
	
	//DIRECTION 2
	sprintf((*par).grid_2[iDom], "Lobatto"); //Grid
	(*par).N2[iDom]   =  N2 ; //Resolution 

	(*par).AnMR_x_boundary_2[iDom]= 1.; //AnMR at Left (-1) or Right (1) Boundary
	(*par).AnMR_kappa_2[iDom] = 0.; //AnMR Parameter
	//------------------------------------------------------
	//------- Set Up Domain 1--------------------------------
	iDom = (*par).Dom_bulk;
	//DIRECTION 1
	sprintf((*par).grid_1[iDom], "Lobatto"); //Grid 
	(*par).N1[iDom]   =  N1_ptcl ; //Resolution 

	
	
	(*par).AnMR_x_boundary_1[iDom]= 1.; //AnMR at Left (-1) or Right (1) Boundary
	(*par).AnMR_kappa_1[iDom] = 0.; //AnMR Parameter
	
	//DIRECTION 2
	sprintf((*par).grid_2[iDom], "Lobatto"); //Grid
	(*par).N2[iDom]   =  N2 ; //Resolution 
	
	(*par).AnMR_x_boundary_2[iDom]= 1.; //AnMR at Left (-1) or Right (1) Boundary
	(*par).AnMR_kappa_2[iDom] = 0.; //AnMR Parameter
	//------------------------------------------------------

	//------- Set Up Domain 2--------------------------------
	iDom = (*par).Dom_ptcl;
	//DIRECTION 1
	sprintf((*par).grid_1[iDom], "Lobatto"); //Grid 
	(*par).N1[iDom]   =  N1_ptcl ; //Resolution 
	
	(*par).AnMR_x_boundary_1[iDom]= 1.; //AnMR at Left (-1) or Right (1) Boundary
	(*par).AnMR_kappa_1[iDom] = 0.; //AnMR Parameter
	
	//DIRECTION 2
	sprintf((*par).grid_2[iDom], "Radau_RHS"); //Grid
	(*par).N2[iDom]   =  N2 ; //Resolution 
	sprintf((*par).grid_2_PuncSeff, "%s", (*par).grid_2[iDom]); //effective source along chi_2: on the D2 grid
	(*par).N2_PuncSeff = (*par).N2[iDom];
	
	(*par).AnMR_x_boundary_2[iDom]= 1.; //AnMR at Left (-1) or Right (1) Boundary
	(*par).AnMR_kappa_2[iDom] = 0.; //AnMR Parameter
	//------------------------------------------------------
	//------- Set Up Domain 3--------------------------------
	iDom = (*par).Dom_hrzn;
	//DIRECTION 1
	sprintf((*par).grid_1[iDom], "Lobatto"); //Grid 
	(*par).N1[iDom]   =  N1 ; //Resolution 

	(*par).AnMR_x_boundary_1[iDom]= 1.; //AnMR at Left (-1) or Right (1) Boundary
	(*par).AnMR_kappa_1[iDom] = 0.; //AnMR Parameter
	
	//DIRECTION 2
	sprintf((*par).grid_2[iDom], "Lobatto"); //Grid
	(*par).N2[iDom]   =  N2 ; //Resolution 
	
	(*par).AnMR_x_boundary_2[iDom]= 1.; //AnMR at Left (-1) or Right (1) Boundary
	(*par).AnMR_kappa_2[iDom] = 0.; //AnMR Parameter
	//------------------------------------------------------
			

	//DERIVED PHYSICAL PARAMETERS---------------------------------
	// Circular equatorial geodesic with signed a (prograde formulas; a < 0 gives the retrograde orbit), Ref. 7 Eqs. (89)-(90)
	double r0 = (*par).r0_over_M, a = (*par).a_over_M, sqrt_r0 = sqrt(r0), fac_circ = r0 - 3.0 + 2.0*a/sqrt_r0;
	if( fac_circ <= 0. ){
		fprintf(stderr, "Error in set_parameters: no circular orbit at r0/M = %lf for a/M = %lf (r0 - 3M + 2a sqrt(M/r0) = %lf <= 0)\n", r0, a, fac_circ);
		exit(1);
	}
	// Particle's orbital frequency in units of 1/M (Omega_phi > 0)
	(*par).M_Omega0 = 1.0 / ( pow(r0, 1.5) + a );

	// Specific energy E0 (dimensionless)
	(*par).E0 = ( r0 - 2.0 + a/sqrt_r0 ) / sqrt( r0*fac_circ );

	// Specific angular momentum L0/M (dimensionless, L0 > 0)
	(*par).L0_over_M = ( sqr(r0) - 2.0*a*sqrt_r0 + sqr(a) ) / ( r0*sqrt(fac_circ) );

	//Particle's orbital frequency
	(*par).s =  (-I* (*par).m * (*par).lambda_over_M * (*par).M_Omega0);



	if((*par).TEST_Func_FLAG==0)
		sprintf((*par).SimName, "spin_%d/Re_s_%3.5f_Im_s_%3.5f/M_Omega0_%3.5f/r0_over_M_%3.5f_a_over_M_%2.2f/N_input_%d/eta_%f/m_%d/SVN_N1_%d_N2_%d/", (*par).spin, creal((*par).s),cimag((*par).s), (*par).M_Omega0, (*par).r0_over_M, (*par).a_over_M, (*par).N2_PuncSeff, (*par).eta, (int)(*par).m, N1, N2 );
	else
		sprintf((*par).SimName, "spin_%d/Re_s_%3.5f_Im_s_%3.5f/M_Omega0_%3.5f/r0_over_M_%3.5f_a_over_M_%2.2f/TestFunction/m_%d/SVN_N1_%d_N2_%d/", (*par).spin, creal((*par).s),cimag((*par).s), (*par).M_Omega0, (*par).r0_over_M, (*par).a_over_M,  (int)(*par).m, N1, N2 );

	if((*par).rho_min!=0)
		sprintf((*par).SimName, "spin_%d/Re_s_%3.5f_Im_s_%3.5f/M_Omega0_%3.5f/r0_over_M_%3.5f_a_over_M_%2.2f/rho_min_%f/m_%d/SVN_N1_%d_N2_%d/", (*par).spin, creal((*par).s),cimag((*par).s), (*par).M_Omega0, (*par).r0_over_M, (*par).a_over_M,  (*par).rho_min,(int)(*par).m, N1, N2 );
	



	//DERIVED NUMERICAL PARAMETERS------------------------------
	Get_Index_Arrays(par);
	Construct_grid(par);

	set_Interfaces(par);
	Check_Interfaces(par);

	(*par).n_2D = nFields*(*par).n1n2[nDom];
	(*par).ntotal = nFields*(*par).n1n2[nDom] + nPar;
    (*par).Ntotal = (*par).ntotal-1;


    char data_dir[500], cp_par[500];
    sprintf(data_dir,"data/%s",(*par).SimName);
    create_directory(data_dir);	
	sprintf(cp_par, "cp src/parameters.c data/%s/",(*par).SimName) ;
	int func_out =  system(cp_par);
	if(func_out){ fprintf(stderr, "Error in set_parameters: Unable to copy paraemeter file\n"); exit(1);}

	(*par).i_omp = omp_get_thread_num();
    char fn[500];
    sprintf(fn, "output_thread_%d.txt",(*par).i_omp);
    (*par).fout = fopen(fn, "a");

	return;
}
//-------------------------------------------------------------------------------
void set_Interfaces(parameters *par){
	// Domain connectivity. It must reproduce the interface conditions coded in
	// BoundaryCondition / LinearBoundaryCondition (FieldEqs.c). It is used by the
	// FD preconditioner (Get_gridpoints in newton.c) to find the rows of J_FD that
	// couple grid points across domains.
	int iDom, iEdge;

	for(iDom=0; iDom<nDom; iDom++){
		for(iEdge=0; iEdge<nEdges; iEdge++){
			(*par).Interface_Dom[iDom][iEdge]  = -1;
			(*par).Interface_Edge[iDom][iEdge] = -1;
		}
	}

	//Dom Scri (j1=0) <-> Dom Bulk (j1=N1)
	(*par).Interface_Dom [(*par).Dom_scri][EDGE_1_LHS] = (*par).Dom_bulk;
	(*par).Interface_Edge[(*par).Dom_scri][EDGE_1_LHS] = EDGE_1_RHS;
	(*par).Interface_Dom [(*par).Dom_bulk][EDGE_1_RHS] = (*par).Dom_scri;
	(*par).Interface_Edge[(*par).Dom_bulk][EDGE_1_RHS] = EDGE_1_LHS;

	//Dom Bulk (j1=0) <-> Dom Horizon (j1=N1)
	(*par).Interface_Dom [(*par).Dom_bulk][EDGE_1_LHS] = (*par).Dom_hrzn;
	(*par).Interface_Edge[(*par).Dom_bulk][EDGE_1_LHS] = EDGE_1_RHS;
	(*par).Interface_Dom [(*par).Dom_hrzn][EDGE_1_RHS] = (*par).Dom_bulk;
	(*par).Interface_Edge[(*par).Dom_hrzn][EDGE_1_RHS] = EDGE_1_LHS;

	//Dom Bulk (j2=N2) <-> Dom Particle (j2=0)
	(*par).Interface_Dom [(*par).Dom_bulk][EDGE_2_RHS] = (*par).Dom_ptcl;
	(*par).Interface_Edge[(*par).Dom_bulk][EDGE_2_RHS] = EDGE_2_LHS;
	(*par).Interface_Dom [(*par).Dom_ptcl][EDGE_2_LHS] = (*par).Dom_bulk;
	(*par).Interface_Edge[(*par).Dom_ptcl][EDGE_2_LHS] = EDGE_2_RHS;

	return;
}
//-------------------------------------------------------------------------------
void Check_Interfaces(parameters *par){
	// Interfaces must be symmetric and the tangential grids must coincide on both sides
	int iDom, iEdge, jDom, jEdge, n_tang_i, n_tang_j;

	for(iDom=0; iDom<nDom; iDom++){
		for(iEdge=0; iEdge<nEdges; iEdge++){
			jDom  = (*par).Interface_Dom[iDom][iEdge];
			jEdge = (*par).Interface_Edge[iDom][iEdge];
			if(jDom<0) continue;

			if(jDom>=nDom || jEdge<0 || jEdge>=nEdges || (*par).Interface_Dom[jDom][jEdge]!=iDom || (*par).Interface_Edge[jDom][jEdge]!=iEdge){
				fprintf(stderr, "Error in Check_Interfaces: interface (iDom=%d, iEdge=%d) <-> (jDom=%d, jEdge=%d) is not symmetric\n", iDom, iEdge, jDom, jEdge);
				exit(-1);
			}

			n_tang_i = (iEdge==EDGE_1_LHS || iEdge==EDGE_1_RHS) ? (*par).n2[iDom] : (*par).n1[iDom];
			n_tang_j = (jEdge==EDGE_1_LHS || jEdge==EDGE_1_RHS) ? (*par).n2[jDom] : (*par).n1[jDom];
			if(n_tang_i != n_tang_j){
				fprintf(stderr, "Error in Check_Interfaces: tangential resolutions differ at interface (iDom=%d, iEdge=%d) <-> (jDom=%d, jEdge=%d): %d vs %d\n", iDom, iEdge, jDom, jEdge, n_tang_i, n_tang_j);
				exit(-1);
			}
		}
	}

	return;
}
