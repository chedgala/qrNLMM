#define R_NO_REMAP
#define STRICT_R_HEADERS
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

extern SEXP C_qrnlmm_eval_bc(SEXP s_x, SEXP s_fixed, SEXP s_random, SEXP s_covar,
                             SEXP s_nc, SEXP s_ops, SEXP s_args, SEXP s_consts);

extern SEXP C_qrnlmm_mhbi(SEXP s_M, SEXP s_y1, SEXP s_x1, SEXP s_cov1, SEXP s_nc,
                          SEXP s_bi, SEXP s_bibi, SEXP s_beta, SEXP s_invD,
                          SEXP s_sigmae, SEXP s_p,
                          SEXP s_ops, SEXP s_args, SEXP s_consts);

extern SEXP C_qrnlmm_saem_iter(SEXP s_y, SEXP s_x, SEXP s_covar, SEXP s_nc,
                               SEXP s_grad_all, SEXP s_starts, SEXP s_nj,
                               SEXP s_beta, SEXP s_sigmae,
                               SEXP s_D, SEXP s_invD, SEXP s_MKronD,
                               SEXP s_p, SEXP s_L, SEXP s_n_ind,
                               SEXP s_m_rw, SEXP s_gamma, SEXP s_adapt,
                               SEXP s_bc, SEXP s_gbc,
                               SEXP s_chains, SEXP s_scales,
                               SEXP s_SAEM_bi, SEXP s_SAEM_bb,
                               SEXP s_SAEM_VGi, SEXP s_SAEM_sig,
                               SEXP s_SAEM_Hbeta);

extern SEXP C_qrnlmm_logvero_is(SEXP s_y, SEXP s_x, SEXP s_covar, SEXP s_nc,
                                SEXP s_starts, SEXP s_nj,
                                SEXP s_beta, SEXP s_sigmae,
                                SEXP s_D, SEXP s_invD,
                                SEXP s_bi, SEXP s_bibi,
                                SEXP s_p, SEXP s_MIS, SEXP s_df_t,
                                SEXP s_bc);

static const R_CallMethodDef CallEntries[] = {
    {"C_qrnlmm_eval_bc",    (DL_FUNC) &C_qrnlmm_eval_bc,     8},
    {"C_qrnlmm_mhbi",       (DL_FUNC) &C_qrnlmm_mhbi,       14},
    {"C_qrnlmm_saem_iter",  (DL_FUNC) &C_qrnlmm_saem_iter,  27},
    {"C_qrnlmm_logvero_is", (DL_FUNC) &C_qrnlmm_logvero_is, 16},
    {NULL, NULL, 0}
};

void R_init_qrNLMM(DllInfo *dll) {
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
}
