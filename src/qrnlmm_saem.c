#define R_NO_REMAP
#define STRICT_R_HEADERS
#include <math.h>
#include <stddef.h>
#include <string.h>
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define BC_STACK_CAP 256

/* Opcode constants (must match R/bytecode.R) */
enum {
    OP_CONST     = 1,
    OP_X         = 2,
    OP_FIXED     = 3,
    OP_RANDOM    = 4,
    OP_COVAR     = 5,
    OP_ADD       = 10,
    OP_SUB       = 11,
    OP_MUL       = 12,
    OP_DIV       = 13,
    OP_POW       = 14,
    OP_NEG       = 15,
    OP_EXP       = 20,
    OP_LOG       = 21,
    OP_LOG_BASE  = 22,
    OP_SINH      = 23,
    OP_COSH      = 24,
    OP_SQRT      = 25,
    OP_PNORM     = 26,
    OP_DNORM     = 27,
    OP_ASIN      = 28,
    OP_ACOS      = 29,
    OP_ATAN      = 30,
    OP_LGAMMA    = 31,
    OP_DIGAMMA   = 32,
    OP_TRIGAMMA  = 33,
    OP_PSIGAMMA1 = 34,
    OP_PSIGAMMA2 = 35,
    OP_SIN       = 36,
    OP_COS       = 37,
    OP_TAN       = 38,
    OP_GAMMA     = 39
};

static int eval_bc_vec(const double *x, int n_obs,
                       const double *fixed, int d,
                       const double *random, int q,
                       const double *covar, int cov_off, int cov_stride, int nc,
                       const int *ops, const int *args, int n_ops,
                       const double *consts, int n_consts,
                       double *mu_out) {
    double stack[BC_STACK_CAP];
    for (int k = 0; k < n_obs; k++) {
        int sp = 0;
        double xk = x[k];

        for (int pc = 0; pc < n_ops; pc++) {
            int op = ops[pc];
            int arg = args[pc];

            switch (op) {
            case OP_CONST:
                if (sp >= BC_STACK_CAP || arg < 0 || arg >= n_consts) return 0;
                stack[sp++] = consts[arg];
                break;
            case OP_X:
                if (sp >= BC_STACK_CAP) return 0;
                stack[sp++] = xk;
                break;
            case OP_FIXED:
                if (sp >= BC_STACK_CAP || arg < 0 || arg >= d) return 0;
                stack[sp++] = fixed[arg];
                break;
            case OP_RANDOM:
                if (sp >= BC_STACK_CAP || arg < 0 || arg >= q) return 0;
                stack[sp++] = random[arg];
                break;
            case OP_COVAR:
                if (sp >= BC_STACK_CAP || arg < 0 || arg >= nc) return 0;
                stack[sp++] = covar[(size_t)cov_off + (size_t)k + (size_t)arg * (size_t)cov_stride];
                break;
            case OP_ADD:
                if (sp < 2) return 0;
                stack[sp - 2] += stack[sp - 1]; sp--;
                break;
            case OP_SUB:
                if (sp < 2) return 0;
                stack[sp - 2] -= stack[sp - 1]; sp--;
                break;
            case OP_MUL:
                if (sp < 2) return 0;
                stack[sp - 2] *= stack[sp - 1]; sp--;
                break;
            case OP_DIV:
                if (sp < 2) return 0;
                stack[sp - 2] /= stack[sp - 1]; sp--;
                break;
            case OP_POW:
                if (sp < 2) return 0;
                stack[sp - 2] = R_pow(stack[sp - 2], stack[sp - 1]); sp--;
                break;
            case OP_NEG:
                if (sp < 1) return 0;
                stack[sp - 1] = -stack[sp - 1];
                break;
            case OP_EXP:
                if (sp < 1) return 0;
                stack[sp - 1] = exp(stack[sp - 1]);
                break;
            case OP_LOG:
                if (sp < 1) return 0;
                stack[sp - 1] = log(stack[sp - 1]);
                break;
            case OP_LOG_BASE:
                if (sp < 2) return 0;
                stack[sp - 2] = log(stack[sp - 2]) / log(stack[sp - 1]); sp--;
                break;
            case OP_SINH:
                if (sp < 1) return 0;
                stack[sp - 1] = sinh(stack[sp - 1]);
                break;
            case OP_COSH:
                if (sp < 1) return 0;
                stack[sp - 1] = cosh(stack[sp - 1]);
                break;
            case OP_SQRT:
                if (sp < 1) return 0;
                stack[sp - 1] = sqrt(stack[sp - 1]);
                break;
            case OP_PNORM:
                if (sp < 1) return 0;
                stack[sp - 1] = Rf_pnorm5(stack[sp - 1], 0.0, 1.0, 1, 0);
                break;
            case OP_DNORM:
                if (sp < 1) return 0;
                stack[sp - 1] = Rf_dnorm4(stack[sp - 1], 0.0, 1.0, 0);
                break;
            case OP_ASIN:
                if (sp < 1) return 0;
                stack[sp - 1] = asin(stack[sp - 1]);
                break;
            case OP_ACOS:
                if (sp < 1) return 0;
                stack[sp - 1] = acos(stack[sp - 1]);
                break;
            case OP_ATAN:
                if (sp < 1) return 0;
                stack[sp - 1] = atan(stack[sp - 1]);
                break;
            case OP_LGAMMA:
                if (sp < 1) return 0;
                stack[sp - 1] = Rf_lgammafn(stack[sp - 1]);
                break;
            case OP_DIGAMMA:
                if (sp < 1) return 0;
                stack[sp - 1] = Rf_digamma(stack[sp - 1]);
                break;
            case OP_TRIGAMMA:
                if (sp < 1) return 0;
                stack[sp - 1] = Rf_trigamma(stack[sp - 1]);
                break;
            case OP_PSIGAMMA1:
                if (sp < 1) return 0;
                stack[sp - 1] = Rf_psigamma(stack[sp - 1], 0.0);
                break;
            case OP_PSIGAMMA2:
                if (sp < 2) return 0;
                stack[sp - 2] = Rf_psigamma(stack[sp - 2], stack[sp - 1]); sp--;
                break;
            case OP_SIN:
                if (sp < 1) return 0;
                stack[sp - 1] = sin(stack[sp - 1]);
                break;
            case OP_COS:
                if (sp < 1) return 0;
                stack[sp - 1] = cos(stack[sp - 1]);
                break;
            case OP_TAN:
                if (sp < 1) return 0;
                stack[sp - 1] = tan(stack[sp - 1]);
                break;
            case OP_GAMMA:
                if (sp < 1) return 0;
                stack[sp - 1] = Rf_gammafn(stack[sp - 1]);
                break;
            default:
                return 0;
            }
        }

        if (sp != 1 || !R_FINITE(stack[0])) return 0;
        mu_out[k] = stack[0];
    }
    return 1;
}

static void chol_upper_psd(const double *V_in, double *R_out, double *A_work,
                           int q, double jitter) {
    for (int j = 0; j < q; j++) {
        for (int i = 0; i <= j; i++) {
            double v = 0.5 * (V_in[i + (size_t)j * q] + V_in[j + (size_t)i * q]);
            A_work[i + (size_t)j * q] = v;
            A_work[j + (size_t)i * q] = v;
        }
    }
    if (q == 1) {
        double v = A_work[0];
        if (!R_FINITE(v) || v < jitter) v = jitter;
        R_out[0] = sqrt(v);
        return;
    }
    for (int trial = 0; trial < 14; trial++) {
        int ok = 1;
        double lam = (trial == 0) ? 0.0 : jitter * pow(10.0, (double)(trial - 1));
        memset(R_out, 0, (size_t)q * q * sizeof(double));
        for (int i = 0; i < q && ok; i++) {
            double s = A_work[i + (size_t)i * q] + lam;
            for (int k = 0; k < i; k++) {
                double rki = R_out[k + (size_t)i * q];
                s -= rki * rki;
            }
            if (!R_FINITE(s) || s <= 0.0) { ok = 0; break; }
            double rii = sqrt(s);
            R_out[i + (size_t)i * q] = rii;
            double inv_rii = 1.0 / rii;
            for (int j = i + 1; j < q; j++) {
                double sj = A_work[i + (size_t)j * q];
                for (int k = 0; k < i; k++) {
                    sj -= R_out[k + (size_t)i * q] * R_out[k + (size_t)j * q];
                }
                R_out[i + (size_t)j * q] = sj * inv_rii;
            }
        }
        if (ok) return;
    }
    memset(R_out, 0, (size_t)q * q * sizeof(double));
    for (int i = 0; i < q; i++) {
        double dval = A_work[i + (size_t)i * q];
        if (!R_FINITE(dval) || dval < jitter) dval = jitter;
        R_out[i + (size_t)i * q] = sqrt(dval);
    }
}

static double prior_quad(const double *b, const double *invD, int q) {
    double s = 0.0;
    for (int c = 0; c < q; c++) {
        double ib = 0.0;
        for (int r = 0; r < q; r++) ib += invD[r + (size_t)c * q] * b[r];
        s += b[c] * ib;
    }
    return -0.5 * s;
}

static double ll_ald_nl(const double *b, const double *y1, const double *x1,
                        const double *covar, int cov_off, int cov_stride, int nc,
                        const double *beta, int d, int nj_j, int q,
                        double inv_sig, double p, double p_m1,
                        const int *ops, const int *args, int n_ops,
                        const double *consts, int n_consts,
                        double *mu_work) {
    if (!eval_bc_vec(x1, nj_j, beta, d, b, q, covar, cov_off, cov_stride, nc,
                     ops, args, n_ops, consts, n_consts, mu_work)) {
        return R_NegInf;
    }
    double ll = 0.0;
    for (int k = 0; k < nj_j; k++) {
        double rv = (y1[k] - mu_work[k]) * inv_sig;
        ll -= (rv < 0.0) ? (p_m1 * rv) : (p * rv);
    }
    return ll;
}

SEXP C_qrnlmm_eval_bc(SEXP s_x, SEXP s_fixed, SEXP s_random, SEXP s_covar,
                      SEXP s_nc, SEXP s_ops, SEXP s_args, SEXP s_consts) {
    int n_obs = Rf_length(s_x);
    int d = Rf_length(s_fixed);
    int q = Rf_length(s_random);
    int nc = INTEGER(s_nc)[0];
    int n_ops = Rf_length(s_ops);
    int n_consts = Rf_length(s_consts);

    if (Rf_length(s_args) != n_ops) Rf_error("'ops' and 'args' must have the same length.");
    if (nc > 0 && Rf_length(s_covar) < n_obs * nc) Rf_error("'covar' length too small.");

    SEXP s_out = Rf_protect(Rf_allocVector(REALSXP, n_obs));
    int ok = eval_bc_vec(REAL(s_x), n_obs, REAL(s_fixed), d, REAL(s_random), q,
                         REAL(s_covar), 0, n_obs, nc,
                         INTEGER(s_ops), INTEGER(s_args), n_ops,
                         REAL(s_consts), n_consts, REAL(s_out));
    if (!ok) {
        for (int k = 0; k < n_obs; k++) REAL(s_out)[k] = NA_REAL;
    }
    Rf_unprotect(1);
    return s_out;
}

/*
 * Valid Metropolis-Hastings sampler (records rejections) for MHbi2/MHbi3/predict.
 */
SEXP C_qrnlmm_mhbi(SEXP s_M, SEXP s_y1, SEXP s_x1, SEXP s_cov1, SEXP s_nc,
                   SEXP s_bi, SEXP s_bibi, SEXP s_beta, SEXP s_invD,
                   SEXP s_sigmae, SEXP s_p,
                   SEXP s_ops, SEXP s_args, SEXP s_consts) {
    int M = INTEGER(s_M)[0];
    int nj_j = Rf_length(s_y1);
    int d = Rf_length(s_beta);
    int q = Rf_length(s_bi);
    int nc = INTEGER(s_nc)[0];
    int n_ops = Rf_length(s_ops);
    int n_consts = Rf_length(s_consts);

    if (M < 1 || nj_j < 1 || d < 1 || q < 1 || Rf_length(s_x1) != nj_j) {
        Rf_error("Invalid dimensions in C_qrnlmm_mhbi.");
    }
    if (Rf_length(s_bibi) != q * q || Rf_length(s_invD) != q * q) {
        Rf_error("Dimension mismatch in 'bibi' or 'invD'.");
    }
    if (nc > 0 && Rf_length(s_cov1) < nj_j * nc) Rf_error("Dimension mismatch in 'cov1'.");
    if (Rf_length(s_args) != n_ops) Rf_error("'ops' and 'args' must have the same length.");

    const double *y1 = REAL(s_y1), *x1 = REAL(s_x1), *cov1 = REAL(s_cov1);
    const double *E_bi = REAL(s_bi), *bibi = REAL(s_bibi);
    const double *beta = REAL(s_beta), *invD = REAL(s_invD);
    const int *ops = INTEGER(s_ops), *args = INTEGER(s_args);
    const double *consts = REAL(s_consts);
    double inv_sig = 1.0 / REAL(s_sigmae)[0];
    double p = REAL(s_p)[0], p_m1 = p - 1.0;
    double step_mult = 2.38 / sqrt((double)q);
    int burnin = (M < 50) ? M : 50;

    SEXP s_out = Rf_protect(Rf_allocMatrix(REALSXP, q, M));
    double *out_gen = REAL(s_out);

    size_t qq = (size_t)q * q;
    double *V_work  = (double *) R_alloc(qq, sizeof(double));
    double *L_work  = (double *) R_alloc(qq, sizeof(double));
    double *A_work  = (double *) R_alloc(qq, sizeof(double));
    double *cur     = (double *) R_alloc((size_t)q, sizeof(double));
    double *cand    = (double *) R_alloc((size_t)q, sizeof(double));
    double *z_rnd   = (double *) R_alloc((size_t)q, sizeof(double));
    double *mu_work = (double *) R_alloc((size_t)nj_j, sizeof(double));

    for (int j = 0; j < q; j++) {
        for (int i = 0; i < q; i++) V_work[i + (size_t)j * q] = bibi[i + (size_t)j * q] - E_bi[i] * E_bi[j];
    }
    chol_upper_psd(V_work, L_work, A_work, q, 1e-8);
    memcpy(cur, E_bi, (size_t)q * sizeof(double));

    GetRNGstate();
    double lt_cur = ll_ald_nl(cur, y1, x1, cov1, 0, nj_j, nc, beta, d, nj_j, q,
                              inv_sig, p, p_m1, ops, args, n_ops, consts, n_consts, mu_work) +
                    prior_quad(cur, invD, q);

    for (int st = 0; st < burnin + M; st++) {
        for (int i = 0; i < q; i++) z_rnd[i] = norm_rand();
        for (int c = 0; c < q; c++) {
            double v = 0.0;
            for (int i = 0; i <= c; i++) v += z_rnd[i] * L_work[i + (size_t)c * q];
            cand[c] = cur[c] + step_mult * v;
        }
        double lt_cand = ll_ald_nl(cand, y1, x1, cov1, 0, nj_j, nc, beta, d, nj_j, q,
                                   inv_sig, p, p_m1, ops, args, n_ops, consts, n_consts, mu_work) +
                         prior_quad(cand, invD, q);
        double log_alpha = lt_cand - lt_cur;
        if (R_FINITE(lt_cand) && (log_alpha >= 0.0 || log(unif_rand()) < log_alpha)) {
            memcpy(cur, cand, (size_t)q * sizeof(double));
            lt_cur = lt_cand;
        }
        if (st >= burnin) {
            int col = st - burnin;
            for (int r = 0; r < q; r++) out_gen[r + (size_t)col * q] = cur[r];
        }
    }
    PutRNGstate();

    Rf_unprotect(1);
    return s_out;
}

/*
 * Valid SAEM-MCMC iteration for QRNLMM in a single .Call:
 *   - L parallel persistent warm-start chains per subject
 *   - n_ind independence MH steps from prior N(0, D) + m_rw adaptive RW steps
 *   - Evaluates exact gradient bytecode at EACH MCMC draw b_i^(m) when s_gbc != NULL
 *   - Fixes the spurious factor of 2 in GG1 (exact score inv_sig_tp2 * g * (dui*res - vp))
 */
SEXP C_qrnlmm_saem_iter(SEXP s_y, SEXP s_x, SEXP s_covar, SEXP s_nc,
                        SEXP s_grad_all, SEXP s_starts, SEXP s_nj,
                        SEXP s_beta, SEXP s_sigmae,
                        SEXP s_D, SEXP s_invD, SEXP s_MKronD,
                        SEXP s_p, SEXP s_L, SEXP s_n_ind,
                        SEXP s_m_rw, SEXP s_gamma, SEXP s_adapt,
                        SEXP s_bc, SEXP s_gbc,
                        SEXP s_chains, SEXP s_scales,
                        SEXP s_SAEM_bi, SEXP s_SAEM_bb,
                        SEXP s_SAEM_VGi, SEXP s_SAEM_sig,
                        SEXP s_SAEM_Hbeta) {
    int N = Rf_length(s_y);
    int n = Rf_length(s_nj);
    int d = Rf_length(s_beta);
    int q = Rf_nrows(s_SAEM_bi);
    int nc = INTEGER(s_nc)[0];
    int ndiag = (q * (1 + q)) / 2;
    int npar = d + 1 + ndiag;
    int L = INTEGER(s_L)[0];
    int n_ind = INTEGER(s_n_ind)[0];
    int m_rw = INTEGER(s_m_rw)[0];
    int adapt = INTEGER(s_adapt)[0];
    int M_tot = L * m_rw;

    if (n < 1 || N < 1 || d < 1 || q < 1 || L < 1 || m_rw < 1 || n_ind < 0) {
        Rf_error("Invalid dimensions in C_qrnlmm_saem_iter.");
    }
    if (Rf_length(s_x) != N || Rf_length(s_starts) != n) Rf_error("Dimension mismatch in 'x' or 'starts'.");
    if (nc > 0 && Rf_length(s_covar) < N * nc) Rf_error("Dimension mismatch in 'covar'.");
    if (Rf_length(s_D) != q * q || Rf_length(s_invD) != q * q) Rf_error("Dimension mismatch in 'D' or 'invD'.");
    if (Rf_nrows(s_MKronD) != ndiag || Rf_ncols(s_MKronD) != q * q) Rf_error("Dimension mismatch in 'MKronD'.");
    if (Rf_length(s_chains) != q * L * n || Rf_length(s_scales) != n) Rf_error("Dimension mismatch in 'chains' or 'scales'.");

    /* Unpack model bytecode */
    const int *bc_ops = INTEGER(VECTOR_ELT(s_bc, 0));
    const int *bc_args = INTEGER(VECTOR_ELT(s_bc, 1));
    const double *bc_consts = REAL(VECTOR_ELT(s_bc, 2));
    int bc_n_ops = Rf_length(VECTOR_ELT(s_bc, 0));
    int bc_n_consts = Rf_length(VECTOR_ELT(s_bc, 2));

    /* Optional draw-level gradient bytecode */
    int use_gbc = (s_gbc != R_NilValue);
    const int *g_ops = NULL, *g_args = NULL, *g_op_st = NULL, *g_cn_st = NULL;
    const double *g_consts = NULL;
    const double *grad_all = NULL;
    if (use_gbc) {
        g_ops = INTEGER(VECTOR_ELT(s_gbc, 0));
        g_args = INTEGER(VECTOR_ELT(s_gbc, 1));
        g_consts = REAL(VECTOR_ELT(s_gbc, 2));
        g_op_st = INTEGER(VECTOR_ELT(s_gbc, 3));
        g_cn_st = INTEGER(VECTOR_ELT(s_gbc, 4));
    } else {
        if (Rf_nrows(s_grad_all) != N || Rf_ncols(s_grad_all) != d) {
            Rf_error("Dimension mismatch in 'grad_all'.");
        }
        grad_all = REAL(s_grad_all);
    }

    const double *y = REAL(s_y), *x = REAL(s_x), *covar = REAL(s_covar);
    const int *starts = INTEGER(s_starts), *nj = INTEGER(s_nj);
    const double *beta = REAL(s_beta), *D = REAL(s_D), *invD = REAL(s_invD), *MKronD = REAL(s_MKronD);
    const double *in_chains = REAL(s_chains), *in_scales = REAL(s_scales);
    const double *in_bi = REAL(s_SAEM_bi), *in_bb = REAL(s_SAEM_bb), *in_VGi = REAL(s_SAEM_VGi);
    const double *in_sig = REAL(s_SAEM_sig), *in_Hbeta = REAL(s_SAEM_Hbeta);

    double sigmae = REAL(s_sigmae)[0];
    double p = REAL(s_p)[0];
    double gamma_k = REAL(s_gamma)[0];
    double one_m_g = 1.0 - gamma_k;

    double p_m1 = p - 1.0;
    double inv_sig = 1.0 / sigmae;
    double vp = (1.0 - 2.0 * p) / (p * (1.0 - p));
    double tp2 = 2.0 / (p * (1.0 - p));
    double tp4_4 = (tp2 * tp2) / 4.0;
    double psi = tp2 / (4.0 * sigmae);
    double inv_psi = 1.0 / psi;
    double inv_sig_tp2 = 1.0 / (sigmae * tp2);
    double inv_2tp2_sig2 = 1.0 / (2.0 * tp2 * sigmae * sigmae);
    double inv_M = 1.0 / (double)M_tot;
    double rw_opt = 2.38 / sqrt((double)q);

    int max_nj = 0;
    for (int j = 0; j < n; j++) {
        if (nj[j] < 1 || starts[j] < 0 || starts[j] + nj[j] > N) {
            Rf_error("Invalid subject slice bounds in 'starts'/'nj'.");
        }
        if (nj[j] > max_nj) max_nj = nj[j];
    }

    size_t qq = (size_t)q * q;
    size_t dd = (size_t)d * d;

    SEXP s_out_chains = Rf_protect(Rf_allocVector(REALSXP, (R_xlen_t)q * L * n));
    SEXP s_out_scales = Rf_protect(Rf_allocVector(REALSXP, n));
    SEXP s_out_bi     = Rf_protect(Rf_allocMatrix(REALSXP, q, n));
    SEXP s_out_bb     = Rf_protect(Rf_allocVector(REALSXP, (R_xlen_t)qq * n));
    SEXP s_bb_dim     = Rf_protect(Rf_allocVector(INTSXP, 3));
    INTEGER(s_bb_dim)[0] = q; INTEGER(s_bb_dim)[1] = q; INTEGER(s_bb_dim)[2] = n;
    Rf_setAttrib(s_out_bb, R_DimSymbol, s_bb_dim);
    SEXP s_out_VGi    = Rf_protect(Rf_allocMatrix(REALSXP, npar, n));
    SEXP s_out_sig    = Rf_protect(Rf_allocVector(REALSXP, n));
    SEXP s_out_Hbeta  = Rf_protect(Rf_allocVector(REALSXP, (R_xlen_t)dd * n));
    SEXP s_hb_dim     = Rf_protect(Rf_allocVector(INTSXP, 3));
    INTEGER(s_hb_dim)[0] = d; INTEGER(s_hb_dim)[1] = d; INTEGER(s_hb_dim)[2] = n;
    Rf_setAttrib(s_out_Hbeta, R_DimSymbol, s_hb_dim);
    SEXP s_out_sumsig = Rf_protect(Rf_allocVector(REALSXP, 1));
    SEXP s_out_sumD   = Rf_protect(Rf_allocMatrix(REALSXP, q, q));
    SEXP s_out_sumb1  = Rf_protect(Rf_allocVector(REALSXP, d));
    SEXP s_out_sumb2  = Rf_protect(Rf_allocMatrix(REALSXP, d, d));

    double *out_chains = REAL(s_out_chains), *out_scales = REAL(s_out_scales);
    double *out_bi = REAL(s_out_bi), *out_bb = REAL(s_out_bb), *out_VGi = REAL(s_out_VGi);
    double *out_sig = REAL(s_out_sig), *out_Hbeta = REAL(s_out_Hbeta);
    double *out_sumD = REAL(s_out_sumD), *out_sumb1 = REAL(s_out_sumb1), *out_sumb2 = REAL(s_out_sumb2);

    memset(out_sumD, 0, qq * sizeof(double));
    memset(out_sumb1, 0, (size_t)d * sizeof(double));
    memset(out_sumb2, 0, dd * sizeof(double));

    double *mu_work   = (double *) R_alloc((size_t)max_nj, sizeof(double));
    double *grad_m    = (double *) R_alloc((size_t)max_nj * d, sizeof(double));
    double *E_bi      = (double *) R_alloc((size_t)q, sizeof(double));
    double *E_bb      = (double *) R_alloc(qq, sizeof(double));
    double *diff_bb   = (double *) R_alloc(qq, sizeof(double));
    double *E_dui     = (double *) R_alloc((size_t)max_nj, sizeof(double));
    double *E_dui_res = (double *) R_alloc((size_t)max_nj, sizeof(double));
    double *E_VGi     = (double *) R_alloc((size_t)npar, sizeof(double));
    double *E_Hbeta   = (double *) R_alloc(dd, sizeof(double));
    double *L_D       = (double *) R_alloc(qq, sizeof(double));
    double *L_V       = (double *) R_alloc(qq, sizeof(double));
    double *V_work    = (double *) R_alloc(qq, sizeof(double));
    double *A_work    = (double *) R_alloc(qq, sizeof(double));
    double *cur       = (double *) R_alloc((size_t)q, sizeof(double));
    double *cand      = (double *) R_alloc((size_t)q, sizeof(double));
    double *z_rnd     = (double *) R_alloc((size_t)q, sizeof(double));

    chol_upper_psd(D, L_D, A_work, q, 1e-10);
    double sumsig = 0.0;

    GetRNGstate();

    for (int j = 0; j < n; j++) {
        int off = starts[j];
        int nj_j = nj[j];

        const double *y1 = y + off;
        const double *x1 = x + off;
        const double *bi_old = in_bi + (size_t)j * q;
        const double *bb_old = in_bb + (size_t)j * qq;
        const double *vg_old = in_VGi + (size_t)j * npar;
        const double *hb_old = in_Hbeta + (size_t)j * dd;

        for (int c = 0; c < q; c++) {
            for (int r = 0; r < q; r++) {
                V_work[r + (size_t)c * q] = bb_old[r + (size_t)c * q] - bi_old[r] * bi_old[c];
            }
        }
        chol_upper_psd(V_work, L_V, A_work, q, 1e-8);
        double scale_j = in_scales[j];
        double step_mult = scale_j * rw_opt;

        memset(E_bi, 0, (size_t)q * sizeof(double));
        memset(E_bb, 0, qq * sizeof(double));
        memset(E_VGi, 0, (size_t)npar * sizeof(double));
        memset(E_Hbeta, 0, dd * sizeof(double));
        memset(E_dui, 0, (size_t)nj_j * sizeof(double));
        memset(E_dui_res, 0, (size_t)nj_j * sizeof(double));
        double E_sig = 0.0;
        int rw_acc = 0;

        for (int l = 0; l < L; l++) {
            size_t ch_off = ((size_t)j * L + l) * q;
            memcpy(cur, in_chains + ch_off, (size_t)q * sizeof(double));
            double ll_cur = ll_ald_nl(cur, y1, x1, covar, off, N, nc, beta, d, nj_j, q,
                                      inv_sig, p, p_m1, bc_ops, bc_args, bc_n_ops, bc_consts, bc_n_consts, mu_work);
            double lp_cur = prior_quad(cur, invD, q);

            /* Independence MH steps from prior N(0, D) */
            for (int st = 0; st < n_ind; st++) {
                for (int i = 0; i < q; i++) z_rnd[i] = norm_rand();
                for (int c = 0; c < q; c++) {
                    double v = 0.0;
                    for (int i = 0; i <= c; i++) v += z_rnd[i] * L_D[i + (size_t)c * q];
                    cand[c] = v;
                }
                double ll_cand = ll_ald_nl(cand, y1, x1, covar, off, N, nc, beta, d, nj_j, q,
                                           inv_sig, p, p_m1, bc_ops, bc_args, bc_n_ops, bc_consts, bc_n_consts, mu_work);
                double log_alpha = ll_cand - ll_cur;
                if (R_FINITE(ll_cand) && (log_alpha >= 0.0 || log(unif_rand()) < log_alpha)) {
                    memcpy(cur, cand, (size_t)q * sizeof(double));
                    ll_cur = ll_cand;
                    lp_cur = prior_quad(cur, invD, q);
                }
            }

            /* Random-walk MH steps (always record cur, including rejections) */
            double lt_cur = ll_cur + lp_cur;
            for (int st = 0; st < m_rw; st++) {
                for (int i = 0; i < q; i++) z_rnd[i] = norm_rand();
                for (int c = 0; c < q; c++) {
                    double v = 0.0;
                    for (int i = 0; i <= c; i++) v += z_rnd[i] * L_V[i + (size_t)c * q];
                    cand[c] = cur[c] + step_mult * v;
                }
                double lt_cand = ll_ald_nl(cand, y1, x1, covar, off, N, nc, beta, d, nj_j, q,
                                           inv_sig, p, p_m1, bc_ops, bc_args, bc_n_ops, bc_consts, bc_n_consts, mu_work) +
                                 prior_quad(cand, invD, q);
                double log_alpha = lt_cand - lt_cur;
                if (R_FINITE(lt_cand) && (log_alpha >= 0.0 || log(unif_rand()) < log_alpha)) {
                    memcpy(cur, cand, (size_t)q * sizeof(double));
                    lt_cur = lt_cand;
                    rw_acc++;
                }

                for (int r = 0; r < q; r++) {
                    double cr = cur[r];
                    E_bi[r] += cr;
                    for (int c = 0; c < q; c++) E_bb[c + (size_t)r * q] += cur[c] * cr;
                }
                if (!eval_bc_vec(x1, nj_j, beta, d, cur, q, covar, off, N, nc,
                                 bc_ops, bc_args, bc_n_ops, bc_consts, bc_n_consts, mu_work)) {
                    for (int k = 0; k < nj_j; k++) mu_work[k] = y1[k];
                }

                int grad_ok = 0;
                if (use_gbc) {
                    grad_ok = 1;
                    for (int r = 0; r < d; r++) {
                        int os = g_op_st[r], on = g_op_st[r + 1] - os;
                        int cs = g_cn_st[r], cn = g_cn_st[r + 1] - cs;
                        if (!eval_bc_vec(x1, nj_j, beta, d, cur, q, covar, off, N, nc,
                                         g_ops + os, g_args + os, on, g_consts + cs, cn,
                                         grad_m + (size_t)r * nj_j)) {
                            grad_ok = 0;
                            break;
                        }
                    }
                }

                for (int k = 0; k < nj_j; k++) {
                    double res = y1[k] - mu_work[k];
                    double chi = res * res * inv_sig_tp2;
                    if (chi < 1e-8) chi = 1e-8;
                    double ui = sqrt(chi * inv_psi) + inv_psi;
                    double dui = sqrt(psi / chi);
                    double dui_res = dui * res;
                    E_dui[k] += dui;
                    E_dui_res[k] += dui_res;
                    E_sig += dui * (res * res) - 2.0 * vp * res + tp4_4 * ui;

                    if (grad_ok) {
                        double dr = dui_res - vp;
                        for (int r = 0; r < d; r++) {
                            double grk = grad_m[k + (size_t)r * nj_j];
                            E_VGi[r] += grk * dr;
                            for (int c = 0; c < d; c++) {
                                E_Hbeta[r + (size_t)c * d] -= inv_sig_tp2 * grk * grad_m[k + (size_t)c * nj_j] * dui;
                            }
                        }
                    }
                }
            }
            memcpy(out_chains + ch_off, cur, (size_t)q * sizeof(double));
        }

        if (adapt) {
            double acc_rate = (double)rw_acc / (double)M_tot;
            double new_s = scale_j * exp(0.15 * (acc_rate - 0.30));
            if (new_s < 0.05) new_s = 0.05;
            if (new_s > 5.0) new_s = 5.0;
            out_scales[j] = new_s;
        } else {
            out_scales[j] = scale_j;
        }

        for (int r = 0; r < q; r++) E_bi[r] *= inv_M;
        for (size_t u = 0; u < qq; u++) { E_bb[u] *= inv_M; diff_bb[u] = E_bb[u] - D[u]; }
        for (int k = 0; k < nj_j; k++) { E_dui[k] *= inv_M; E_dui_res[k] *= inv_M; }
        E_sig *= inv_M;

        if (use_gbc) {
            for (int r = 0; r < d; r++) E_VGi[r] = inv_sig_tp2 * E_VGi[r] * inv_M;
            for (size_t u = 0; u < dd; u++) E_Hbeta[u] *= inv_M;
        } else {
            for (int r = 0; r < d; r++) {
                const double *gr = grad_all + (size_t)r * N + off;
                double g1 = 0.0;
                for (int k = 0; k < nj_j; k++) g1 += gr[k] * (E_dui_res[k] - vp);
                E_VGi[r] = inv_sig_tp2 * g1;
                for (int c = 0; c < d; c++) {
                    const double *gc = grad_all + (size_t)c * N + off;
                    double h = 0.0;
                    for (int k = 0; k < nj_j; k++) h += gr[k] * gc[k] * E_dui[k];
                    E_Hbeta[r + (size_t)c * d] = -inv_sig_tp2 * h;
                }
            }
        }
        E_VGi[d] = -1.5 * (double)nj_j / sigmae + inv_2tp2_sig2 * E_sig;
        for (int s = 0; s < ndiag; s++) {
            double acc = 0.0;
            for (size_t u = 0; u < qq; u++) acc += MKronD[s + u * (size_t)ndiag] * diff_bb[u];
            E_VGi[d + 1 + s] = acc;
        }

        double *bi_new = out_bi + (size_t)j * q;
        double *bb_new = out_bb + (size_t)j * qq;
        double *vg_new = out_VGi + (size_t)j * npar;
        double *hb_new = out_Hbeta + (size_t)j * dd;

        for (int r = 0; r < q; r++) bi_new[r] = one_m_g * bi_old[r] + gamma_k * E_bi[r];
        for (size_t u = 0; u < qq; u++) {
            double val = one_m_g * bb_old[u] + gamma_k * E_bb[u];
            bb_new[u] = val; out_sumD[u] += val;
        }
        double sig_j = one_m_g * in_sig[j] + gamma_k * E_sig;
        out_sig[j] = sig_j; sumsig += sig_j;
        for (int s = 0; s < npar; s++) {
            double val = one_m_g * vg_old[s] + gamma_k * E_VGi[s];
            vg_new[s] = val;
            if (s < d) out_sumb1[s] += val;
        }
        for (size_t u = 0; u < dd; u++) {
            double val = one_m_g * hb_old[u] + gamma_k * E_Hbeta[u];
            hb_new[u] = val; out_sumb2[u] += val;
        }
    }

    PutRNGstate();
    REAL(s_out_sumsig)[0] = sumsig;

    const char *names[] = {
        "chains", "scales", "bi", "bb", "VGi", "sig", "Hbeta",
        "sumsig", "sumD", "sumb1", "sumb2", ""
    };
    SEXP s_res = Rf_protect(Rf_mkNamed(VECSXP, names));
    SET_VECTOR_ELT(s_res, 0, s_out_chains);
    SET_VECTOR_ELT(s_res, 1, s_out_scales);
    SET_VECTOR_ELT(s_res, 2, s_out_bi);
    SET_VECTOR_ELT(s_res, 3, s_out_bb);
    SET_VECTOR_ELT(s_res, 4, s_out_VGi);
    SET_VECTOR_ELT(s_res, 5, s_out_sig);
    SET_VECTOR_ELT(s_res, 6, s_out_Hbeta);
    SET_VECTOR_ELT(s_res, 7, s_out_sumsig);
    SET_VECTOR_ELT(s_res, 8, s_out_sumD);
    SET_VECTOR_ELT(s_res, 9, s_out_sumb1);
    SET_VECTOR_ELT(s_res, 10, s_out_sumb2);

    Rf_unprotect(14);
    return s_res;
}

/*
 * Fast C99 marginal log-likelihood via importance sampling with
 * heavy-tailed multivariate Student-t proposal (df_t > 2, default 5)
 * evaluating compiled model bytecode directly in C99.
 * Expects bi as (q x n) and bibi as (q x q x n).
 */
SEXP C_qrnlmm_logvero_is(SEXP s_y, SEXP s_x, SEXP s_covar, SEXP s_nc,
                         SEXP s_starts, SEXP s_nj,
                         SEXP s_beta, SEXP s_sigmae,
                         SEXP s_D, SEXP s_invD,
                         SEXP s_bi, SEXP s_bibi,
                         SEXP s_p, SEXP s_MIS, SEXP s_df_t,
                         SEXP s_bc) {
    int N = Rf_length(s_y);
    int n = Rf_length(s_nj);
    int d = Rf_length(s_beta);
    int q = Rf_nrows(s_bi);
    int nc = INTEGER(s_nc)[0];
    int MIS = INTEGER(s_MIS)[0];
    double df_t = REAL(s_df_t)[0];
    double p = REAL(s_p)[0];
    double sigmae = REAL(s_sigmae)[0];

    if (n < 1 || N < 1 || d < 1 || q < 1 || MIS < 1) {
        Rf_error("Invalid dimensions in C_qrnlmm_logvero_is.");
    }
    if (Rf_length(s_bi) != q * n || Rf_length(s_bibi) != q * q * n) {
        Rf_error("Dimension mismatch in 'bi' or 'bibi'.");
    }

    const int *bc_ops = INTEGER(VECTOR_ELT(s_bc, 0));
    const int *bc_args = INTEGER(VECTOR_ELT(s_bc, 1));
    const double *bc_consts = REAL(VECTOR_ELT(s_bc, 2));
    int bc_n_ops = Rf_length(VECTOR_ELT(s_bc, 0));
    int bc_n_consts = Rf_length(VECTOR_ELT(s_bc, 2));

    const double *y = REAL(s_y), *x = REAL(s_x), *covar = REAL(s_covar);
    const int *starts = INTEGER(s_starts), *nj = INTEGER(s_nj);
    const double *beta = REAL(s_beta), *D = REAL(s_D), *invD = REAL(s_invD);
    const double *bi_all = REAL(s_bi), *bb_all = REAL(s_bibi);

    int max_nj = 0;
    for (int j = 0; j < n; j++) {
        if (nj[j] < 1 || starts[j] < 0 || starts[j] + nj[j] > N) {
            Rf_error("Invalid subject slice bounds in C_qrnlmm_logvero_is.");
        }
        if (nj[j] > max_nj) max_nj = nj[j];
    }

    size_t qq = (size_t)q * q;
    double inv_sig = 1.0 / sigmae;
    double p_m1 = p - 1.0;
    double log_c = log(p * (1.0 - p) / sigmae);
    double log_norm_c = -0.5 * (double)q * log(2.0 * M_PI);
    int use_t = (df_t > 2.0);
    double scale_t = use_t ? sqrt((df_t - 2.0) / df_t) : 1.0;
    double log_t_c = use_t
        ? (Rf_lgammafn(0.5 * (df_t + (double)q)) - Rf_lgammafn(0.5 * df_t) -
           0.5 * (double)q * log(df_t * M_PI))
        : log_norm_c;

    double *mu_work = (double *) R_alloc((size_t)max_nj, sizeof(double));
    double *V_work  = (double *) R_alloc(qq, sizeof(double));
    double *L_work  = (double *) R_alloc(qq, sizeof(double));
    double *A_work  = (double *) R_alloc(qq, sizeof(double));
    double *L_D     = (double *) R_alloc(qq, sizeof(double));
    double *z_rnd   = (double *) R_alloc((size_t)q, sizeof(double));
    double *b_draw  = (double *) R_alloc((size_t)q, sizeof(double));
    double *lw      = (double *) R_alloc((size_t)MIS, sizeof(double));

    chol_upper_psd(D, L_D, A_work, q, 1e-10);
    double sum_log_LD = 0.0;
    for (int r = 0; r < q; r++) sum_log_LD += log(L_D[r + (size_t)r * q]);

    double logvero = 0.0;

    GetRNGstate();
    for (int j = 0; j < n; j++) {
        int off = starts[j];
        int nj_j = nj[j];
        const double *y1 = y + off, *x1 = x + off;
        const double *E_bi = bi_all + (size_t)j * q;
        const double *bibi = bb_all + (size_t)j * qq;

        for (int c = 0; c < q; c++) {
            for (int r = 0; r < q; r++) V_work[r + (size_t)c * q] = bibi[r + (size_t)c * q] - E_bi[r] * E_bi[c];
        }
        chol_upper_psd(V_work, L_work, A_work, q, 1e-10);
        double sum_log_LS = 0.0;
        for (int r = 0; r < q; r++) {
            for (int i = 0; i <= r; i++) L_work[i + (size_t)r * q] *= scale_t;
            sum_log_LS += log(L_work[r + (size_t)r * q]);
        }

        double max_lw = R_NegInf;
        for (int m = 0; m < MIS; m++) {
            double z2 = 0.0;
            for (int i = 0; i < q; i++) {
                double zi = norm_rand();
                z_rnd[i] = zi;
                z2 += zi * zi;
            }
            double w = 1.0, inv_sq_w = 1.0, log_prop;
            if (use_t) {
                w = Rf_rchisq(df_t);
                if (w < 1e-12) w = 1e-12;
                inv_sq_w = sqrt(df_t / w);
                log_prop = log_t_c - sum_log_LS - 0.5 * (df_t + (double)q) * log1p(z2 / w);
            } else {
                log_prop = log_norm_c - sum_log_LS - 0.5 * z2;
            }
            for (int c = 0; c < q; c++) {
                double v = 0.0;
                for (int i = 0; i <= c; i++) v += z_rnd[i] * L_work[i + (size_t)c * q];
                b_draw[c] = E_bi[c] + v * inv_sq_w;
            }

            double log_den = (double)nj_j * log_c +
                             ll_ald_nl(b_draw, y1, x1, covar, off, N, nc, beta, d, nj_j, q,
                                       inv_sig, p, p_m1, bc_ops, bc_args, bc_n_ops, bc_consts, bc_n_consts, mu_work);
            double log_prior = log_norm_c - sum_log_LD + prior_quad(b_draw, invD, q);
            double lwm = log_den + log_prior - log_prop;
            lw[m] = lwm;
            if (lwm > max_lw) max_lw = lwm;
        }

        if (!R_FINITE(max_lw)) {
            logvero += R_NegInf;
            continue;
        }
        double s_exp = 0.0;
        for (int m = 0; m < MIS; m++) s_exp += exp(lw[m] - max_lw);
        logvero += max_lw + log(s_exp / (double)MIS);
    }
    PutRNGstate();

    return Rf_ScalarReal(logvero);
}
