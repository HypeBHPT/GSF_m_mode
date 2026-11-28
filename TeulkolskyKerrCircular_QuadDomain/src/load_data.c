#include "Solve_PDE.h"
// Storage of the puncture and effective source (Even/Odd sectors) in the particle domain, filled by
// get_Puncture_EffectiveSource (Puncture_EffectiveSource.c).
//--------------------------------
void free_external_data(parameters *par){
	int N1g = (*par).N1_PuncSeff, iDom = (*par).Dom_ptcl, N1 = (*par).N1[iDom], N2 = (*par).N2[iDom];
	double **c1[12] = {&(*par).Re_E_cheb_phi_Punc, &(*par).Im_E_cheb_phi_Punc, &(*par).Re_O_cheb_phi_Punc, &(*par).Im_O_cheb_phi_Punc,
					   &(*par).Re_E_cheb_phi_Punc_sigma, &(*par).Im_E_cheb_phi_Punc_sigma, &(*par).Re_O_cheb_phi_Punc_sigma, &(*par).Im_O_cheb_phi_Punc_sigma,
					   &(*par).Re_E_cheb_phi_Punc_y, &(*par).Im_E_cheb_phi_Punc_y, &(*par).Re_O_cheb_phi_Punc_y, &(*par).Im_O_cheb_phi_Punc_y};
	double ***g[4] = {&(*par).Re_E_Seff_grid, &(*par).Im_E_Seff_grid, &(*par).Re_O_Seff_grid, &(*par).Im_O_Seff_grid};
	for(int k=0; k<12; k++) free_dvector(*c1[k], 0, N1g);
	for(int k=0; k<4; k++) free_dmatrix(*g[k], 0, N1, 0, N2);
	return;
}

//--------------------------------
void free_puncture_domain(parameters *par){
		
	free_dmatrix( (*par).Re_E_cheb_PuncField, 0, (*par).N1_LoadSeff, 0, (*par).N2_LoadSeff);
	free_dmatrix( (*par).Im_E_cheb_PuncField, 0, (*par).N1_LoadSeff, 0, (*par).N2_LoadSeff);
	free_dmatrix( (*par).Re_O_cheb_PuncField, 0, (*par).N1_LoadSeff, 0, (*par).N2_LoadSeff);
	free_dmatrix( (*par).Im_O_cheb_PuncField, 0, (*par).N1_LoadSeff, 0, (*par).N2_LoadSeff);
	return;
}