#include "Solve_PDE.h"

void set_parameters(parameters *par, int N, int nbar, int m, double r0){
	(*par).TEST_Func_FLAG = 0;	//0: No Test Function; 1: Test Function
	
	//INPUT PHYSICAL PARAMETERS------------------------------------
	

	(*par).r0_over_M = r0; //Orbital radius in units of M
	(*par).rh_over_M = 2; //Horizon radius in units of M
	
	(*par).nbar = nbar; //Puncture order
	(*par).lmax = 60; //Max l modes in the Boundary data for Retarded Field

	double f0, df0_dr, rh_over_r0 = (*par).rh_over_M/(*par).r0_over_M, r0_over_rh = 1/rh_over_r0;
		
	(*par).eta = sqr(r0_over_rh)*sqrt(1.-rh_over_r0)/(1.+ r0_over_rh); //Size of Excition Region in R = eta rh, with R = radius in particle' s frame
		
	func_f( (*par).r0_over_M, &f0, &df0_dr);
	(*par).f0 = f0; 
	(*par).r_plus_over_M  = (*par).r0_over_M + sqrt(f0)* (*par).eta * (*par).rh_over_M; //Effective Source outter boundary in units of M
	(*par).r_minus_over_M = (*par).r0_over_M - sqrt(f0)* (*par).eta * (*par).rh_over_M; //Effective Source inner boundary in units of M	


	(*par).spin = 0; //Field's spin weight
	(*par).q = 1., //Particle's scalar Charge
	
	// (*par).ell = 2; //Angular Mode
	(*par).m = m; //Azimutal Mode

	(*par).lambda_over_M = 4.; //Hyperboloidal Length Scale in units of M
	(*par).rho_0 = 0.5; //Hyperboloidal Radial Gauge
	(*par).rho_1 = 0. ; //Hyperboloidal Radial Gauge

	double sigma0, dsigma_dr_0, sigma_minus, dsigma_dr_minus, sigma_plus, dsigma_dr_plus;
	func_sigma_of_r(par, (*par).r0_over_M, &sigma0, &dsigma_dr_0);
	func_sigma_of_r(par, (*par).r_plus_over_M, &sigma_minus, &dsigma_dr_minus);
	func_sigma_of_r(par, (*par).r_minus_over_M, &sigma_plus, &dsigma_dr_plus);
	(*par).sigma0 = sigma0;
	(*par).sigma_minus = sigma_minus;
	(*par).sigma_plus =  sigma_plus;

	//RESOLUTION INPUT DATA ------------------------------------
	(*par).N1_PuncSeff = 100;
	(*par).N2_PuncSeff = 100;
	(*par).prec = 63.81836;
	//63.81836;
	//159.54590;//63.81836;//31.90918;////31.90918;//15.95459; //Precision in Mathematica Notebook
	
	
	//INPUT NUMERICAL RESOLUTION------------------------------------
	//-1:Debug Error in function F
	// 0: SVN Decomposition
	// 1: Direct LU Inversion
	// 2: Iterative BiCGStab w/ FinDif Preconditioner
	
	(*par).SOLVER_METHOD = 2;
		
	int N1, N2;
	N1=N/2;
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
	(*par).N1[iDom]   =  N1 ; //Resolution 

	
	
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
	(*par).N1[iDom]   =  N1 ; //Resolution 
	
	(*par).AnMR_x_boundary_1[iDom]= 1.; //AnMR at Left (-1) or Right (1) Boundary
	(*par).AnMR_kappa_1[iDom] = 0.; //AnMR Parameter
	
	//DIRECTION 2
	sprintf((*par).grid_2[iDom], "Radau_RHS"); //Grid
	(*par).N2[iDom]   =  N2 ; //Resolution 
	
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
		

	if((*par).TEST_Func_FLAG==0)
		sprintf((*par).SimName, "Coord%d/y1_BC_Solver_%d/r0_over_M_%3.5f/eta_%2.2f/N_input_%d/Prec_%lf/nbarMax_%d/m_%d/N1_%d_N2_%d/", (*par).CoordMap_FLAG,(*par).SOLVER_METHOD, (*par).r0_over_M, (*par).eta,(*par).N2_PuncSeff, (*par).prec, (*par).nbar, (int)(*par).m, N1, N2 );
	else
		sprintf((*par).SimName, "Coord%d/y1_BC_Solver_%d/r0_over_M_%3.5f/eta_%2.2f/TestFunction/m_%d/N1_%d_N2_%d/", (*par).CoordMap_FLAG,(*par).SOLVER_METHOD, (*par).r0_over_M, (*par).eta, (int)(*par).m, N1, N2 );



	//DERIVED PHYSICAL PARAMETERS---------------------------------
	(*par).E0 = f0/sqrt(1-3./(*par).r0_over_M);
	(*par).L0_over_M = sqrt((*par).r0_over_M)/sqrt(1-3./(*par).r0_over_M);
	(*par).M_Omega0 = sqrt(1./(*par).r0_over_M)/(*par).r0_over_M;

	//Particle's orbital frequency
	(*par).s = -I* (*par).m * (*par).lambda_over_M * (*par).M_Omega0;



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
