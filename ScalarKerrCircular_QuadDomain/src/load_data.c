#include "Solve_PDE.h"
// Storage of the puncture (at the particle-domain boundary and, for rho_min > 0, in the domain) and of the
// effective source, filled by get_Puncture_EffectiveSource (SelfForce_Functions.c)
//--------------------------------
void free_external_data(parameters *par){
	
	free_dvector( (*par).Re_cheb_phi_Punc, 0, (*par).N1_PuncSeff);
	free_dvector( (*par).Im_cheb_phi_Punc, 0, (*par).N1_PuncSeff);

	free_dvector( (*par).Re_cheb_phi_Punc_sigma, 0, (*par).N1_PuncSeff);
	free_dvector( (*par).Im_cheb_phi_Punc_sigma, 0, (*par).N1_PuncSeff);

	free_dvector( (*par).Re_cheb_phi_Punc_y, 0, (*par).N1_PuncSeff);
	free_dvector( (*par).Im_cheb_phi_Punc_y, 0, (*par).N1_PuncSeff);

	free_dmatrix( (*par).Re_cheb_Seff, 0, (*par).N1_PuncSeff, 0, (*par).N2_PuncSeff);
	free_dmatrix( (*par).Im_cheb_Seff, 0, (*par).N1_PuncSeff, 0, (*par).N2_PuncSeff);
	return;
}

//--------------------------------
void free_puncture_domain(parameters *par){
		
	free_dmatrix( (*par).Re_cheb_PuncField, 0, (*par).N1_PuncSeff, 0, (*par).N2_PuncSeff);
	free_dmatrix( (*par).Im_cheb_PuncField, 0, (*par).N1_PuncSeff, 0, (*par).N2_PuncSeff);
	return;
}