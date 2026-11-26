#include "Solve_PDE.h"

func_sigma_derivs_2D Test_Func(parameters *par, double sigma, double y){
  func_sigma_derivs_2D f;
  
  double sig, sig3, sig2, sig4, y2, y3, y4, den, den_2, den_3;
  
  sig   = sigma - (*par).sigma0;
  sig2  = sqr(sig);
  sig3  = sig2*sig;
  sig4  = sqr(sig2);
  y2    = sqr(y);
  y3    = y2*y;
  y4    = sqr(y2);
  den   = sig2 + y2;
  den_2 = sqr(den);
  den_3 = den_2*den;
  
  int nn=3, n=2;

  int d1 =func_delta1((*par).m, (*par).spin), d2 =func_delta2((*par).m, (*par).spin);
  double fac = pow((1.+sqrt(y))*0.5, d1)*pow((1.-sqrt(y))*0.5, d2);
        

  f.d0 = sig; //pow(sig, nn)*pow(y, n);//sig*y;//sig2*y2/den;

  f.dsigma = 1.;//nn*pow(sig, nn-1)*pow(y, n);//y;//2*y4*sig/den_2;
  f.d2sigma = 0;//(nn-1)*nn*pow(sig, nn-2)*pow(y, n);////2*y4*(y2 - 3.*sig2)/den_3;

  f.dy =  0;//pow(sig, nn)*n*pow(y, n-1);//sig;//2*y*sig4/den_2;
  f.d2y = 0;//pow(sig, nn)*n*(n-1)*pow(y, n-2);////2*sig4*(sig2 - 3.*y2)/den_3;

  f.d2sigmay = 0;//nn*pow(sig, nn-1)*n*pow(y, n-1);////8*y3*sig3/den_3;


  return f;
}
// -------------------------------------------------------------------------------
func_sigma_derivs_2D Test_Func2(parameters *par, double sigma, double y){
  func_sigma_derivs_2D f;
  
  double sig, sig3, sig2, sig4, y2, y3, y4, den, den_2, den_3;
  
  sig   = sigma - (*par).sigma0;
  sig2  = sqr(sig);
  sig3  = sig2*sig;
  sig4  = sqr(sig2);
  y2    = sqr(y);
  y3    = y2*y;
  y4    = sqr(y2);
  den   = sig2 + y2;
  den_2 = sqr(den);
  den_3 = den_2*den;
  


  f.d0 = y;//sig2*y2/den; //sig2*y2;

  f.dsigma = 0.;//2*y4*sig/den_2; // 2*sig*y2; //
  f.d2sigma = 0.;//2*y4*(y2 - 3.*sig2)/den_3; // 2*y2; //

  f.dy =1.;//2*y*sig4/den_2; // 2*y*sig2; //
  f.d2y = 0.;//2*sig4*(sig2 - 3.*y2)/den_3;//2*sig2; //

  f.d2sigmay = 0.;//8*y3*sig3/den_3;//4*y*sig; //


  return f;
}
// -------------------------------------------------------------------------------
  void Test_Effective_Source(parameters *par, double sigma, double y, double complex *S0,double complex *S1){
  
    double complex a21,a22,b21,b22,g21,g22,c2,a11,a12,b11,b12,g11,g12,c1;
    double chi_1, chi_2;
    // func_derivs_2D sigma, y;
    func_sigma_derivs_2D f,g;
    
    // // chi_1 = (*par).grid_chi_1[iDom][i1];
    // // chi_2 = (*par).grid_chi_2[iDom][i2];
    // chi_1 = (*par).grid_chi_1_PuncSeff[i1];
    // chi_2 = (*par).grid_chi_2_PuncSeff[i2];
    
    // get_sigma(par, iDom, chi_1, chi_2, &sigma);
    // get_y(par, iDom, chi_1, chi_2, &y);
    
    f = Test_Func(par, sigma, y);
    g = Test_Func2(par, sigma, y);

    func_alphassEven(par, sigma, &a11);
    func_alphasEven(par, sigma, &a12);
    func_alphayyEven(par, y, &b11);
    func_alphayEven(par, y, &b12);
    func_alpha0Even(par, sigma,y, &c1);
    func_cyEven(par,y, &g11);
    func_c0Even(par, y, &g12);
    
    *S0= a11*f.d2sigma + a12*f.dsigma + c1*f.d0 + b11*f.d2y + b12*f.dy + g11*g.dy + g12*g.d0;

    
    func_alphassOdd(par, sigma, &a21);
    func_alphasOdd(par, sigma, &a22);
    func_alphayyOdd(par, y, &b21);
    func_alphayOdd(par, y, &b22);
    func_alpha0Odd(par, sigma,y, &c2);
    func_cyOdd(par, y, &g21);
    func_c0Odd(par, y, &g22);
    
   *S1= a21*g.d2sigma + a22*g.dsigma +b21*g.d2y + b22*g.dy + c2*g.d0 + g21*f.dy + g22*f.d0;
    

    //printf("Test_ES: sigma=%f y=%f %f  %f\n",sigma.d0, y.d0,creal(*S0), creal(*S1));
   // printf("Test_ES: i1=%d,i2=%d, f=%f,f=%f,fyy=%f,fy=%f,f0=%f, gy=%f, g0=%f\n ",i1,i2,creal(f.d2sigma),creal(f.dsigma),creal(f.d2y),creal(f.dy),f.d0,g.dy,g.d0);

    return;
}
//--------------------------------
void output_test_function(parameters *par){
	char fn[200], fn_chi[200], fn_coords[200];
	FILE *fp, *fp_chi, *fp_coords;
	func_sigma_derivs_2D f, g;

	int iDom;
	for(iDom=0; iDom<nDom; iDom++){
    sprintf(fn, "data/%s/TestFunc_dom%d.dat", (*par).SimName, iDom);
    sprintf(fn_chi, "data/%s/TestFunc_chi_dom%d.dat", (*par).SimName, iDom);
    sprintf(fn_coords, "data/%s/Coords_dom%d.dat", (*par).SimName, iDom);
    


    fp = fopen(fn, "w");
    fprintf(fp, "#1: sigma\t 2:y\t 3:Re@func_1\t 4:Im@func_1\t 5:Re@func_2\t 6:Re@func_2\n");
    fp_chi = fopen(fn_chi, "w");
    fprintf(fp_chi, "#1: chi_1\t 2:chi_2\t 3:Re@func_1\t 4:Im@func_1\t 5:Re@func_2\t 6:Re@func_2\n");
    fp_coords = fopen(fn_coords, "w");
    fprintf(fp_coords, "#1: chi_1\t 2:chi_2\t 3:sigma\t 4:y \n");

    

    int j1, j2, j1_max=50, j2_max=50;
    for(j1=0; j1<=j1_max; j1++){
      double chi_1 = -1. + 2.*j1/j1_max ;        

      for(j2=0; j2<=j2_max; j2++){
        double chi_2 = -1. + 2.*j2/j2_max;
        func_derivs_2D sigma, y;
        

        get_sigma( par, iDom, chi_1, chi_2, &sigma);
        get_y( par, iDom, chi_1, chi_2, &y);

        f = Test_Func(par, sigma.d0, y.d0);
        g = Test_Func2(par, sigma.d0, y.d0);

        fprintf(fp,"%3.15e\t %3.15e\t %3.15e\t %3.15e\t %3.15e\t %3.15e\n", sigma.d0, y.d0, creal(f.d0), cimag(f.d0), creal(g.d0), cimag(f.d0) );
        fprintf(fp_chi,"%3.15e\t %3.15e\t %3.15e\t %3.15e\t %3.15e\t %3.15e\n", chi_1, chi_2, creal(f.d0), cimag(f.d0), creal(g.d0), cimag(f.d0) );

        fprintf(fp_coords,"%3.15e\t %3.15e\t %3.15e\t %3.15e\n", chi_1, chi_2, sigma.d0, y.d0 );
        
      }
      fprintf(fp, "\n" );
      fprintf(fp_chi, "\n" );
      fprintf(fp_coords, "\n" );
      

    }
    fclose(fp);
    fclose(fp_chi);
    fclose(fp_coords);
  }
  

  return;
}
//--------------------------------
void output_test_Effective_Source(parameters *par){
	char fn_Even[200], fn_Even_chi[200], fn_Odd[200], fn_Odd_chi[200];
	FILE *fp_Even, *fp_Even_chi, *fp_Odd, *fp_Odd_chi;
	double complex Seff_Even, Seff_Odd;

	int iDom;
	for(iDom=0; iDom<nDom; iDom++){
    sprintf(fn_Even, "data/%s/TestSeff_Even_dom%d.dat", (*par).SimName, iDom);
    sprintf(fn_Even_chi, "data/%s/TestSeff_Even_chi_dom%d.dat", (*par).SimName, iDom);
    sprintf(fn_Odd, "data/%s/TestSeff_Odd_dom%d.dat", (*par).SimName, iDom);
    sprintf(fn_Odd_chi, "data/%s/TestSeff_Odd_chi_dom%d.dat", (*par).SimName, iDom);

    fp_Even = fopen(fn_Even, "w");
    fprintf(fp_Even, "#1: sigma\t 2:y\t 3:Re@TestSeff_Even\t 4:Im@TestSeff_Even \n");
    fp_Even_chi = fopen(fn_Even_chi, "w");
    fprintf(fp_Even_chi, "#1: chi_1\t 2:chi_2\t 3:Re@TestSeff_Even\t 4:Im@TestSeff_Even \n");
    fp_Odd = fopen(fn_Odd, "w");
    fprintf(fp_Odd, "#1: sigma\t 2:y\t 3:Re@TestSeff_Odd\t 4:Im@TestSeff_Odd \n");
    fp_Odd_chi = fopen(fn_Odd_chi, "w");
    fprintf(fp_Odd_chi, "#1: chi_1\t 2:chi_2\t 3:Re@TestSeff_Odd\t 4:Im@TestSeff_Odd \n");

    int j1, j2, j1_max=50, j2_max=50;
	    for(j1=0; j1<=j1_max; j1++){
        double chi_1 = -1. + 2.*j1/j1_max ;
        

        for(j2=0; j2<=j2_max; j2++){
          double chi_2 = -1. + 2.*j2/j2_max;
          func_derivs_2D sigma;
          func_derivs_2D y;

	        get_sigma( par, iDom, chi_1, chi_2, &sigma);
	        get_y( par, iDom, chi_1, chi_2, &y);

          Test_Effective_Source(par, sigma.d0, y.d0, &Seff_Even, &Seff_Odd);

	        fprintf(fp_Even,"%3.15e\t %3.15e\t %3.15e\t %3.15e\n", sigma.d0, y.d0, creal(Seff_Even), cimag(Seff_Even) );
	        fprintf(fp_Even_chi,"%3.15e\t %3.15e\t %3.15e\t %3.15e\n", chi_1, chi_2, creal(Seff_Even), cimag(Seff_Even) );
	        fprintf(fp_Odd,"%3.15e\t %3.15e\t %3.15e\t %3.15e\n", sigma.d0, y.d0, creal(Seff_Odd), cimag(Seff_Odd) );
	        fprintf(fp_Odd_chi,"%3.15e\t %3.15e\t %3.15e\t %3.15e\n", chi_1, chi_2, creal(Seff_Odd), cimag(Seff_Odd) );
	      }
	      fprintf(fp_Even, "\n" );
	      fprintf(fp_Even_chi, "\n" );
	      fprintf(fp_Odd, "\n" );
	      fprintf(fp_Odd_chi, "\n" );

	    }
  }
  fclose(fp_Even);
  fclose(fp_Even_chi);
  fclose(fp_Odd);
  fclose(fp_Odd_chi);

  return;
}
//-------------------------------------------------------------------------------
void output_test_function_error(parameters *par, double *X){
  
  int iDom, iF, j1, j2, j1_max=50, j2_max=50, N1, N2;
  FILE *fp;
  char fn[200];
  double **Sol_Even_real, **Sol_Even_imag, **Sol_Odd_real, **Sol_Odd_imag,
         **c_Even_real, **c_Even_imag, **c_Odd_real, **c_Odd_imag;
  func_sigma_derivs_2D f_even, f_odd;
	
  for(iDom=0; iDom<nDom; iDom++){
    N1=(*par).N1[iDom];
    N2=(*par).N2[iDom];
    Sol_Even_real=dmatrix(0, N1, 0, N2); c_Even_real=dmatrix(0,N1, 0, N2),
    Sol_Even_imag=dmatrix(0, N1, 0, N2); c_Even_imag=dmatrix(0,N1, 0, N2),
    Sol_Odd_real=dmatrix(0, N1, 0, N2); c_Odd_real=dmatrix(0,N1, 0, N2),
    Sol_Odd_imag=dmatrix(0, N1, 0, N2); c_Odd_imag=dmatrix(0,N1, 0, N2);

    for(iF=0; iF<nFields; iF++){
    
      for(j1=0; j1<=N1; j1 ++) {
        for(j2=0; j2<=N2; j2 ++){
          int indx_even_real = Index(par, iDom, 0, j1, j2),
              indx_even_imag = Index(par, iDom, 1, j1, j2),
              indx_odd_real = Index(par, iDom, 2, j1, j2),
              indx_odd_imag = Index(par, iDom, 3, j1, j2);
          
          Sol_Even_real[j1][j2]=X[indx_even_real];
          Sol_Even_imag[j1][j2]=X[indx_even_imag];
          Sol_Odd_real[j1][j2]=X[indx_odd_real];
          Sol_Odd_imag[j1][j2]=X[indx_odd_imag];
        }
      }
      Chebyshev_Coefficients_2D(Sol_Even_real, c_Even_real, N1, (*par).grid_1[iDom], N2, (*par).grid_2[iDom]);
      Chebyshev_Coefficients_2D(Sol_Even_imag, c_Even_imag, N1, (*par).grid_1[iDom], N2, (*par).grid_2[iDom]);
      Chebyshev_Coefficients_2D(Sol_Odd_real, c_Odd_real, N1, (*par).grid_1[iDom], N2, (*par).grid_2[iDom]);
      Chebyshev_Coefficients_2D(Sol_Odd_imag, c_Odd_imag, N1, (*par).grid_1[iDom], N2, (*par).grid_2[iDom]);


    
      sprintf(fn, "data/%s/ErrorSolution_dom_%d_fields_%d.dat",(*par).SimName, iDom, iF);    
      fp=fopen(fn ,"w");
      fprintf(fp, "#1: sigma\t 2:y\t 3:Error Re@Test_Even\t 4:Error Im@Test_Even \t5:Error Re@Test_Odd \t6:Error Im@Test_Odd\n");

      for(j1=0; j1<=j1_max; j1++){
        double chi_1 = -1. + 2.*j1/j1_max ;
        func_derivs_2D sigma;

        for(j2=0; j2<=j2_max; j2++){
          double chi_2 = -1. + 2.*j2/j2_max;
          func_derivs_2D y;

          get_sigma(par, iDom, chi_1, chi_2, &sigma);
          get_y(par, iDom, chi_1, chi_2, &y);
          f_even = Test_Func(par, sigma.d0, y.d0);
          f_odd = Test_Func2(par, sigma.d0, y.d0);

          
          double out_Even_real = Clenshaw_Chebyshev_2D(c_Even_real, N1, N2, chi_1, chi_2),
                  out_Even_imag = Clenshaw_Chebyshev_2D(c_Even_imag, N1, N2, chi_1, chi_2),
                  out_Odd_real = Clenshaw_Chebyshev_2D(c_Odd_real, N1, N2, chi_1, chi_2),
                  out_Odd_imag = Clenshaw_Chebyshev_2D(c_Odd_imag, N1, N2, chi_1, chi_2); 
          double error_Even_real = fabs(creal(f_even.d0) - out_Even_real)+1.e-20,
                 error_Even_imag = fabs(cimag(f_even.d0) - out_Even_imag)+1.e-20,
                 error_Odd_real = fabs(creal(f_odd.d0) - out_Odd_real)+1.e-20,
                 error_Odd_imag = fabs(cimag(f_odd.d0) - out_Odd_imag)+1.e-20;
          fprintf(fp, "%3.15e\t%3.15e\t%3.15e\t%3.15e\t%3.15e\t%3.15e\n", sigma.d0, y.d0, error_Even_real, error_Even_imag, error_Odd_real, error_Odd_imag );
        }
        fprintf(fp, "\n");
      }
      fclose(fp);
    }
    free_dmatrix(Sol_Even_real,0, N1, 0, N2);
    free_dmatrix(Sol_Even_imag,0, N1, 0, N2);
    free_dmatrix(Sol_Odd_real,0, N1, 0, N2);
    free_dmatrix(Sol_Odd_imag,0, N1, 0, N2);
    free_dmatrix(c_Even_real,0, N1, 0, N2);
    free_dmatrix(c_Even_imag,0, N1, 0, N2);
    free_dmatrix(c_Odd_real,0, N1, 0, N2);
    free_dmatrix(c_Odd_imag,0, N1, 0, N2);
    
  }

  for(iF=0; iF<nPar; iF++){
    sprintf(fn, "data/%s/Solution_parameter_%d.dat",(*par).SimName, iF);
    fp = fopen(fn, "w");
    double out = X[(*par).Ntotal-iF];
    fprintf(fp, "%3.15e\t\n", out );
    fclose(fp);
  }

  return;
}
//------------------------
void Check_Derivative(parameters *par, char *fn, int j1, int j2, derivs_2D W, int FLAG){
	
	
	int indx_0 = Index(par, 0, 0, j1, j2);
	int indx_1 = Index(par, 0, 1, j1, j2); 
	
	complex_derivs_2D w;
	get_ComplexField(par, indx_0, indx_1, W , &w);

	double chi_1 = (*par).grid_chi_1[0][j1];
	double chi_2 = (*par).grid_chi_2[0][j2];
	
	func_derivs_2D sigma, y;
	get_sigma(par, 0, chi_1, chi_2, &sigma);
	get_y(par, 0, chi_1, chi_2, &y);

  func_sigma_derivs_2D f = Test_Func(par, sigma.d0, y.d0);
  

	
	complex_sigma_derivs phi;
	get_PhysDerv_from_SpecDerv_complex(par, 0, j1, j2, w, &phi);
	

	double err_fsig = fabs(f.dsigma - creal(phi.dsigma))+1.e-20;
	double err_fsigsig = fabs(f.d2sigma - creal(phi.d2sigma))+1.e-20;
	double err_fy = fabs(f.dy - creal(phi.dy))+1.e-20;
	double err_fyy = fabs(f.d2y - creal(phi.d2y))+1.e-20;
	double err_fsigy = fabs(f.d2sigmay - creal(phi.d2sigmay))+1.e-20;

	FILE *fp;
	fp = FLAG==0? fopen(fn,"w") : fopen(fn,"a");
	fprintf(fp, "%d\t %3.15e\t %3.15e\t %3.15e\t %3.15e\t %3.15e\n", 
		(*par).N1[0],err_fsig,err_fsigsig, err_fy, err_fyy, err_fsigy);
	fclose(fp);
}
