#include "Solve_PDE.h"
// Storage of the puncture and effective source (Even/Odd sectors) in the particle domain, see header.
// Their computation for s = -2 is not implemented yet.
//--------------------------------
void free_external_data(parameters *par){
	
	free_dvector( (*par).Re_E_cheb_phi_Punc, 0, (*par).N1_LoadPunc);
	free_dvector( (*par).Im_E_cheb_phi_Punc, 0, (*par).N1_LoadPunc);
	free_dvector( (*par).Re_O_cheb_phi_Punc, 0, (*par).N1_LoadPunc);
	free_dvector( (*par).Im_O_cheb_phi_Punc, 0, (*par).N1_LoadPunc);

	free_dvector( (*par).Re_E_cheb_phi_Punc_sigma, 0, (*par).N1_LoadPunc);
	free_dvector( (*par).Im_E_cheb_phi_Punc_sigma, 0, (*par).N1_LoadPunc);
	free_dvector( (*par).Re_O_cheb_phi_Punc_sigma, 0, (*par).N1_LoadPunc);
	free_dvector( (*par).Im_O_cheb_phi_Punc_sigma, 0, (*par).N1_LoadPunc);

	free_dvector( (*par).Re_E_cheb_phi_Punc_y, 0, (*par).N1_LoadPunc);
	free_dvector( (*par).Im_E_cheb_phi_Punc_y, 0, (*par).N1_LoadPunc);
	free_dvector( (*par).Re_O_cheb_phi_Punc_y, 0, (*par).N1_LoadPunc);
	free_dvector( (*par).Im_O_cheb_phi_Punc_y, 0, (*par).N1_LoadPunc);

	free_dmatrix( (*par).Re_E_cheb_Seff, 0, (*par).N1_LoadSeff, 0, (*par).N2_LoadSeff);
	free_dmatrix( (*par).Im_E_cheb_Seff, 0, (*par).N1_LoadSeff, 0, (*par).N2_LoadSeff);
	free_dmatrix( (*par).Re_O_cheb_Seff, 0, (*par).N1_LoadSeff, 0, (*par).N2_LoadSeff);
	free_dmatrix( (*par).Im_O_cheb_Seff, 0, (*par).N1_LoadSeff, 0, (*par).N2_LoadSeff);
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