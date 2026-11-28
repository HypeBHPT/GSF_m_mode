#include "Solve_PDE.h"

int main() 
{
	Check_OS();
	
	printf("\n");fflush(0);
	printf("***2D Hyperboloidal Frequency Domain Self Force (10 Dez 21)  *** \n");fflush(0);
	printf("---------------------------------------------- \n");fflush(0);
	printf("\n");fflush(0);	
	
	
	double start_time, final_time;	
	double r0_over_M = 10, //Orbital radius
		   a_over_M = 0.;  //Black hole spin, signed: a > 0 prograde, a < 0 retrograde orbit (Omega_phi > 0)

	start_time = omp_get_wtime();
	int n_omp = omp_get_max_threads();

	int N = 15; //Order of numerical resolution (assuming same N in all domains and all directions)
	int	m=2; //Azimutal Mode
	
	// int m_min =2 , m_max =2, delta_m=1;	
	// double a_min, a_max, delta_a;
	// int i_a, N_a=10;

	// a_min = 0.; 
	// a_max=1.; 
	// delta_a= (a_max - a_min)/N_a;
	
	// int N_min=10, N_max=32, delta_N=2;
	
	// for(N=N_max; N>=N_min; N-=delta_N){
		
	// 	#pragma omp parallel for 
	// 	for(i_a=0; i_a<=N_a; i_a++){
		parameters par;
	// 	a_over_M = a_min + i_a*delta_a;
			

			// #pragma omp parallel for 
			// for(m=m_min; m<=m_max; m+=delta_m){
						double  *X;
						// //Read Parameters----------------------------------
						
						set_parameters(&par, N, m, r0_over_M, a_over_M);						
						par.fout = stdout;

						
					
						
						//------------------------------------------------- 
						printf("Solving a_over_M = %lf, M_Omega0 = %lf, r0_over_M = %lf, m = %d, N=%d, on thread = %d (%d)\n", par.a_over_M, par.M_Omega0, par.r0_over_M, par.m, N, par.i_omp, n_omp ); 
						fprintf(par.fout, "a_over_M = %lf, m = %d\t Data for N=%d\n", par.a_over_M, m, N);

						
					
						if(par.TEST_Func_FLAG==0){
							get_Puncture_EffectiveSource(&par); // puncture on the D1-D2 interface, effective source on the D2 grid
							if(par.rho_min!=0){                 // annulus D2: ring test of puncture and source, then stop
								Puncture_Ring_Test(&par);
								free_external_data(&par);
								exit(0);
							}
						}
													
						//----------------------------------------------
						

						//Solve individual angular mode-----------------------   
						X  = dvector(0, par.Ntotal);
						get_InitialGuess(&par, X); //initialise solution field
						//------------


						
						double  start_time_solver, final_time_solver;
						start_time_solver = omp_get_wtime(); //Start measuring time (wall clock)	
						int Newton_iter = solve_equations(&par, X);
						
						final_time_solver = omp_get_wtime(); //Stop measuring time (wall clock)					
						fprintf(par.fout, "Time= %3.3e s (Newton Iteration = %d)\n\n", final_time_solver-start_time_solver, Newton_iter);
						// -----------------------------------------------------------------------------------------------	

						//OUTPUT SOLUTION-------------------------------------------------------------------------------	
						output_Solution(&par, X);
						output_SpecCoef(&par, X);	
						if(par.TEST_Func_FLAG==0) Check_Solution_Puncture(&par, X); // interface continuity, field at scri
						if(par.TEST_Func_FLAG==1){
							output_test_function(&par);
							output_test_function_error(&par, X);
						}	
						
						// output_SolutionChebyshevPostProc(&par, X);
						// output_Toy2ndSource(&par, X, N, N_min, N_max, delta_N, m, m_min, m_max);
						// output_FieldParticle(&par, X);
						// output_SolutionDerivatives(&par, X);
						// output_DifferentialOperator(&par, X);
						// output_F_of_X(&par, X);
						
						
						

						
						
						//-----------------------------------------------------------------------------------------------
						
						free_dvector(X, 0, par.Ntotal);	
						free_grid(&par);
						if(par.TEST_Func_FLAG==0) free_external_data(&par);
					
			// }
			// fclose(par.fout);
		// }		
	// }
	final_time = omp_get_wtime();
	printf("number of threads = %d, Total time = %3.5e s\n", n_omp, final_time-start_time);


	return 0; // success (job scripts test the exit status)
}
