#include "Solve_PDE.h"
void get_B_indexRange(parameters *par, int idom, int *i1_initial, int *i1_final, int *i2_initial, int *i2_final, int *nB_total){
    int N1 = (*par).N1[idom], N2 = (*par).N2[idom];
    if(idom==(*par).Dom_scri){
        *i1_initial = 1; *i1_final = N1;
        *i2_initial = 0; *i2_final = N2;
        
    }
    else if(idom==(*par).Dom_bulk){
        *i1_initial = 0; *i1_final = N1;
        *i2_initial = 0; *i2_final = N2-1;
    }
    else if(idom==(*par).Dom_ptcl){
        *i1_initial = 0; *i1_final = N1;
        *i2_initial = 1; *i2_final = N2;
    }
    else if(idom==(*par).Dom_hrzn){
        *i1_initial = 0; *i1_final = N1-1;
        *i2_initial = 0; *i2_final = N2;
    }
    else{
        printf("Error in get_B_indexRange: Domain ID = %d not recognized\n", idom);
        exit(1);
    }
    *nB_total =  (*i1_final - *i1_initial +1) * (*i2_final - *i2_initial +1)  * nFields;

    return;
}
//-----------------------------------------------------------------------------

void B_times_v(parameters *par, int idom, double *X, double *DX, double *B_v){
    
    int Ntotal = (*par).Ntotal,nTotal = Ntotal+1;
    double *Eq=dvector(0, nFields-1), *EqPar=dvector(0,nPar),
	*ExtraParameters=dvector(0,nPar), *DExtraParameters=dvector(0,nPar);
    derivs_2D W, DW;
    allocate_derivs_2D(&W, nTotal);
	allocate_derivs_2D(&DW, nTotal);
	
	copy_X_to_W(par, X, W);
	copy_X_to_W(par, DX, DW);
	get_ExtraPar_from_X(par, X, ExtraParameters);
	get_ExtraPar_from_X(par, DX, DExtraParameters);
	
	Get_Derivatives(par, W);	
	Get_Derivatives(par, DW);
    
    int iF, i1, i2, N1 = (*par).N1[idom], N2 = (*par).N2[idom], i1_initial, i1_final, i2_initial, i2_final, nB_total;
    get_B_indexRange(par, idom, &i1_initial, &i1_final, &i2_initial, &i2_final, &nB_total);

    int inxd_B = 0;
    for(i1=i1_initial;i1<=i1_final; i1++){
        for(i2=i2_initial;i2<=i2_final; i2++){
            printf("\tComputing B_times_v: Domain %d, i1=%d/%d, i2=%d/%d\r", idom, i1, i1_final, i2, i2_final);

        if(i1*i2*( i1-N1 )*( i2-N2 )!=0 )
            LinearFieldEquations(par, W, DW, ExtraParameters, DExtraParameters, idom, i1, i2, Eq);
        else
            LinearBoundaryCondition(par, W, DW, ExtraParameters, DExtraParameters, idom, i1, i2, Eq);
        
        for(iF=0; iF<nFields; iF++){
	      	B_v[inxd_B]=Eq[iF];
            inxd_B++;
	      }

    }
}   
    free_derivs_2D(&W, nTotal);
	free_derivs_2D(&DW, nTotal);
    free_dvector(Eq, 0, nFields-1);
    free_dvector(ExtraParameters, 0, nPar);
    free_dvector(DExtraParameters, 0, nPar);
    free_dvector(EqPar, 0, nPar);
    return;
}


//-----------------------------------------------------------------------------
void get_B(parameters *par, double *X, double ***B)
{
	int j, l, Ntotal = (*par).Ntotal, ntotal=Ntotal+1;
	double *DX, *B_v;

	DX  = dvector(0, Ntotal);
	B_v = dvector(0, Ntotal);
	
	fill0_dvector(DX,   0, ntotal);
	
    int i1_initial, i1_final, i2_initial, i2_final, nB_total, idom, iF, i1, i2;
    
    
    
    for(idom = 0; idom<nDom; idom++){
        get_B_indexRange(par, idom, &i1_initial, &i1_final, &i2_initial, &i2_final, &nB_total);
        B_v = dvector(0, nB_total-1);
        B[idom] = dmatrix(0, nB_total-1, 0, nB_total-1);
        printf("Domain %d: nB_total = %d\n", idom, nB_total);
        
        j=0;
        for(iF=0; iF<nFields; iF++){
            for(i1=i1_initial;i1<=i1_final; i1++){
                for(i2=i2_initial;i2<=i2_final; i2++){
                    int Indx = Index(par, idom, iF, i1, i2);

                    DX[Indx] = 1.;
                    B_times_v(par, idom, X, DX, B_v);
                    DX[Indx] = 0.;
                }
            }
        }          
        for(l=0; l < nB_total; l++) B[idom][l][j] = B_v[l];          
        j++;
        free_dvector(B_v, 0, nB_total-1);
    }
   
	
	free_dvector(DX,  0, Ntotal);	
	
}