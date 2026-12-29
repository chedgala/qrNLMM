#define R_NO_REMAP
#define STRICT_R_HEADERS
#include <math.h>
#include <stddef.h>
#include <string.h>
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>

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

/*
 * Evaluate compiled RPN bytecode for n_obs observations.
 * Returns 1 if all mu_out[0..n_obs-1] are finite, 0 otherwise (or on bytecode error).
 * Covariate matrix is column-major with leading dimension cov_stride and row offset cov_off.
 */
static int eval_bc_vec(const double *x, int n_obs,
                       const double *fixed, int d,
                       const double *random, int q,
                       const double *covar, int cov_off, int cov_stride, int nc,
                       const int *ops, const int *args, int n_ops,
                       const double *consts, int n_consts,
                       double *mu_out) {
    double stack[BC_STACK_CAP];
    int k, pc;

    for (k = 0; k < n_obs; k++) {
        int sp = 0;
        double xk = x[k];

        for (pc = 0; pc < n_ops; pc++) {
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
                stack[sp - 2] = stack[sp - 2] + stack[sp - 1];
                sp--;
                break;
            case OP_SUB:
                if (sp < 2) return 0;
                stack[sp - 2] = stack[sp - 2] - stack[sp - 1];
                sp--;
                break;
            case OP_MUL:
                if (sp < 2) return 0;
                stack[sp - 2] = stack[sp - 2] * stack[sp - 1];
                sp--;
                break;
            case OP_DIV:
                if (sp < 2) return 0;
                stack[sp - 2] = stack[sp - 2] / stack[sp - 1];
                sp--;
                break;
            case OP_POW:
                if (sp < 2) return 0;
                stack[sp - 2] = R_pow(stack[sp - 2], stack[sp - 1]);
                sp--;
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
                stack[sp - 2] = log(stack[sp - 2]) / log(stack[sp - 1]);
                sp--;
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
                stack[sp - 2] = Rf_psigamma(stack[sp - 2], stack[sp - 1]);
                sp--;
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

/*
 * Upper-triangular Cholesky factorization R^T R = sym(V_in) + lambda * I
 * with escalating diagonal jitter fallback for PSD / near-singular matrices.
 */
static void chol_upper_psd(const double *V_in, double *R_out, double *A_work,
                           int q, double jitter) {
    int i, j, k, trial;
    double lam;

    for (j = 0; j < q; j++) {
        for (i = 0; i <= j; i++) {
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

    for (trial = 0; trial < 14; trial++) {
        int ok = 1;
        lam = (trial == 0) ? 0.0 : jitter * pow(10.0, (double)(trial - 1));
        memset(R_out, 0, (size_t)q * (size_t)q * sizeof(double));

        for (i = 0; i < q && ok; i++) {
            double s = A_work[i + (size_t)i * q] + lam;
            for (k = 0; k < i; k++) {
                double rki = R_out[k + (size_t)i * q];
                s -= rki * rki;
            }
            if (!R_FINITE(s) || s <= 0.0) {
                ok = 0;
                break;
            }
            double rii = sqrt(s);
            R_out[i + (size_t)i * q] = rii;
            double inv_rii = 1.0 / rii;
            for (j = i + 1; j < q; j++) {
                double sj = A_work[i + (size_t)j * q];
                for (k = 0; k < i; k++) {
                    sj -= R_out[k + (size_t)i * q] * R_out[k + (size_t)j * q];
                }
                R_out[i + (size_t)j * q] = sj * inv_rii;
            }
        }
        if (ok) return;
    }

    memset(R_out, 0, (size_t)q * (size_t)q * sizeof(double));
    for (i = 0; i < q; i++) {
        double dval = A_work[i + (size_t)i * q];
        if (!R_FINITE(dval) || dval < jitter) dval = jitter;
        R_out[i + (size_t)i * q] = sqrt(dval);
    }
}

static double mh_log_target_nl(const double *b, const double *y1, const double *x1,
                               const double *covar, int cov_off, int cov_stride, int nc,
                               const double *beta, int d, int nj_j, int q,
                               const double *invD, double inv_sig, double p, double p_m1,
                               const int *ops, const int *args, int n_ops,
                               const double *consts, int n_consts,
                               double *mu_work) {
    if (!eval_bc_vec(x1, nj_j, beta, d, b, q, covar, cov_off, cov_stride, nc,
                     ops, args, n_ops, consts, n_consts, mu_work)) {
        return R_NegInf;
    }

    double ll_ald = 0.0;
    double ll_prior = 0.0;
    int k, r, c;

    for (k = 0; k < nj_j; k++) {
        double rv = (y1[k] - mu_work[k]) * inv_sig;
        ll_ald -= (rv < 0.0) ? (p_m1 * rv) : (p * rv);
    }

    for (c = 0; c < q; c++) {
        double ib = 0.0;
        for (r = 0; r < q; r++) {
            ib += invD[r + (size_t)c * q] * b[r];
        }
        ll_prior += b[c] * ib;
    }

    double val = ll_ald - 0.5 * ll_prior;
    return R_FINITE(val) ? val : R_NegInf;
}

static void mh_draw_nl_subject(int M, int nj_j, int d, int q, int nc,
                               const double *y1, const double *x1,
                               const double *covar, int cov_off, int cov_stride,
                               const double *E_bi, const double *bibi,
                               const double *beta, const double *invD,
                               double inv_sig, double p, double p_m1,
                               const int *ops, const int *args, int n_ops,
                               const double *consts, int n_consts,
                               double *out_gen,
                               double *V_work, double *L_work, double *A_work,
                               double *cur, double *cand, double *z_rnd,
                               double *mu_work) {
    int i, j, r;
    int accepted = 0;
    int attempts = 0;
    int max_attempts = 500 * M;
    if (max_attempts < 10000) max_attempts = 10000;

    for (j = 0; j < q; j++) {
        for (i = 0; i < q; i++) {
            V_work[i + (size_t)j * q] = bibi[i + (size_t)j * q] - E_bi[i] * E_bi[j];
        }
    }
    chol_upper_psd(V_work, L_work, A_work, q, 1e-10);

    for (i = 0; i < q; i++) {
        z_rnd[i] = norm_rand();
    }
    for (j = 0; j < q; j++) {
        double step = 0.0;
        for (i = 0; i <= j; i++) {
            step += z_rnd[i] * L_work[i + (size_t)j * q];
        }
        cur[j] = E_bi[j] + step;
    }

    double log_cur = mh_log_target_nl(cur, y1, x1, covar, cov_off, cov_stride, nc,
                                      beta, d, nj_j, q, invD, inv_sig, p, p_m1,
                                      ops, args, n_ops, consts, n_consts, mu_work);

    while (accepted < M && attempts < max_attempts) {
        attempts++;
        for (i = 0; i < q; i++) {
            z_rnd[i] = norm_rand();
        }
        for (j = 0; j < q; j++) {
            double step = 0.0;
            for (i = 0; i <= j; i++) {
                step += z_rnd[i] * L_work[i + (size_t)j * q];
            }
            cand[j] = cur[j] + step;
        }

        double log_cand = mh_log_target_nl(cand, y1, x1, covar, cov_off, cov_stride, nc,
                                           beta, d, nj_j, q, invD, inv_sig, p, p_m1,
                                           ops, args, n_ops, consts, n_consts, mu_work);
        double log_alpha = log_cand - log_cur;
        int accept;

        if (ISNAN(log_alpha)) {
            accept = (unif_rand() < 0.0001);
        } else if (log_alpha >= 0.0) {
            accept = 1;
        } else {
            accept = (log(unif_rand()) < log_alpha);
        }

        if (accept) {
            memcpy(cur, cand, (size_t)q * sizeof(double));
            log_cur = log_cand;
            for (r = 0; r < q; r++) {
                out_gen[r + (size_t)accepted * q] = cur[r];
            }
            accepted++;
        }
    }

    while (accepted < M) {
        for (r = 0; r < q; r++) {
            out_gen[r + (size_t)accepted * q] = cur[r];
        }
        accepted++;
    }
}

/*
 * Direct bytecode evaluator for tests and logveroIS().
 */
SEXP C_qrnlmm_eval_bc(SEXP s_x, SEXP s_fixed, SEXP s_random, SEXP s_covar,
                      SEXP s_nc, SEXP s_ops, SEXP s_args, SEXP s_consts) {
    if (!Rf_isReal(s_x) || !Rf_isReal(s_fixed) || !Rf_isReal(s_random) ||
        !Rf_isReal(s_covar) || !Rf_isReal(s_consts)) {
        Rf_error("Numeric arguments must be double.");
    }
    if (!Rf_isInteger(s_nc) || !Rf_isInteger(s_ops) || !Rf_isInteger(s_args)) {
        Rf_error("'nc', 'ops', and 'args' must be integer.");
    }

    int n_obs = Rf_length(s_x);
    int d = Rf_length(s_fixed);
    int q = Rf_length(s_random);
    int nc = INTEGER(s_nc)[0];
    int n_ops = Rf_length(s_ops);
    int n_consts = Rf_length(s_consts);

    if (Rf_length(s_args) != n_ops) Rf_error("'ops' and 'args' must have the same length.");
    if (nc > 0 && Rf_length(s_covar) < n_obs * nc) Rf_error("'covar' length too small.");

    SEXP s_out = Rf_protect(Rf_allocVector(REALSXP, n_obs));
    int ok = eval_bc_vec(REAL(s_x), n_obs,
                         REAL(s_fixed), d,
                         REAL(s_random), q,
                         REAL(s_covar), 0, n_obs, nc,
                         INTEGER(s_ops), INTEGER(s_args), n_ops,
                         REAL(s_consts), n_consts,
                         REAL(s_out));
    if (!ok) {
        for (int k = 0; k < n_obs; k++) REAL(s_out)[k] = NA_REAL;
    }
    Rf_unprotect(1);
    return s_out;
}

/*
 * Direct .Call entry point for MHbi2() / MHbi3() / predict.QRNLMM().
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
    if (nc > 0 && Rf_length(s_cov1) < nj_j * nc) {
        Rf_error("Dimension mismatch in 'cov1'.");
    }
    if (Rf_length(s_args) != n_ops) {
        Rf_error("'ops' and 'args' must have the same length.");
    }

    double sigmae = REAL(s_sigmae)[0];
    double p = REAL(s_p)[0];
    double inv_sig = 1.0 / sigmae;
    double p_m1 = p - 1.0;

    SEXP s_out = Rf_protect(Rf_allocMatrix(REALSXP, q, M));

    double *V_work  = (double *) R_alloc((size_t)q * q, sizeof(double));
    double *L_work  = (double *) R_alloc((size_t)q * q, sizeof(double));
    double *A_work  = (double *) R_alloc((size_t)q * q, sizeof(double));
    double *cur     = (double *) R_alloc((size_t)q, sizeof(double));
    double *cand    = (double *) R_alloc((size_t)q, sizeof(double));
    double *z_rnd   = (double *) R_alloc((size_t)q, sizeof(double));
    double *mu_work = (double *) R_alloc((size_t)nj_j, sizeof(double));

    GetRNGstate();
    mh_draw_nl_subject(M, nj_j, d, q, nc,
                       REAL(s_y1), REAL(s_x1),
                       REAL(s_cov1), 0, nj_j,
                       REAL(s_bi), REAL(s_bibi),
                       REAL(s_beta), REAL(s_invD),
                       inv_sig, p, p_m1,
                       INTEGER(s_ops), INTEGER(s_args), n_ops,
                       REAL(s_consts), n_consts,
                       REAL(s_out),
                       V_work, L_work, A_work, cur, cand, z_rnd, mu_work);
    PutRNGstate();

    Rf_unprotect(1);
    return s_out;
}

/*
 * Full SAEM E-step + stochastic update + M-step accumulation across all n subjects
 * for QRNLMM in a single .Call per SAEM iteration (zero R callbacks inside MH/E-step).
 *
 * Flat state layouts (input SEXPs are read-only; fresh outputs are allocated):
 *   SAEM_bi:    q x n
 *   SAEM_bb:    q x q x n
 *   SAEM_VGi:   npar x n
 *   SAEM_sig:   n
 *   SAEM_Hbeta: d x d x n
 */
SEXP C_qrnlmm_saem_iter(SEXP s_y, SEXP s_x, SEXP s_covar, SEXP s_nc,
                        SEXP s_grad_all, SEXP s_starts, SEXP s_nj,
                        SEXP s_beta, SEXP s_sigmae,
                        SEXP s_D, SEXP s_invD, SEXP s_MKronD,
                        SEXP s_p, SEXP s_M, SEXP s_gamma,
                        SEXP s_ops, SEXP s_args, SEXP s_consts,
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
    int M = INTEGER(s_M)[0];
    int n_ops = Rf_length(s_ops);
    int n_consts = Rf_length(s_consts);

    if (n < 1 || N < 1 || d < 1 || q < 1 || M < 1) {
        Rf_error("Invalid dimensions in C_qrnlmm_saem_iter.");
    }
    if (Rf_length(s_x) != N || Rf_length(s_starts) != n) {
        Rf_error("Dimension mismatch in 'x' or 'starts'.");
    }
    if (Rf_nrows(s_grad_all) != N || Rf_ncols(s_grad_all) != d) {
        Rf_error("Dimension mismatch in 'grad_all'.");
    }
    if (nc > 0 && Rf_length(s_covar) < N * nc) {
        Rf_error("Dimension mismatch in 'covar'.");
    }
    if (Rf_length(s_D) != q * q || Rf_length(s_invD) != q * q) {
        Rf_error("Dimension mismatch in 'D' or 'invD'.");
    }
    if (Rf_nrows(s_MKronD) != ndiag || Rf_ncols(s_MKronD) != q * q) {
        Rf_error("Dimension mismatch in 'MKronD'.");
    }
    if (Rf_length(s_args) != n_ops) {
        Rf_error("'ops' and 'args' must have the same length.");
    }

    const double *y = REAL(s_y);
    const double *x = REAL(s_x);
    const double *covar = REAL(s_covar);
    const double *grad_all = REAL(s_grad_all);
    const int *starts = INTEGER(s_starts);
    const int *nj = INTEGER(s_nj);
    const double *beta = REAL(s_beta);
    const double *D = REAL(s_D);
    const double *invD = REAL(s_invD);
    const double *MKronD = REAL(s_MKronD);
    const int *ops = INTEGER(s_ops);
    const int *args = INTEGER(s_args);
    const double *consts = REAL(s_consts);

    const double *in_bi    = REAL(s_SAEM_bi);
    const double *in_bb    = REAL(s_SAEM_bb);
    const double *in_VGi   = REAL(s_SAEM_VGi);
    const double *in_sig   = REAL(s_SAEM_sig);
    const double *in_Hbeta = REAL(s_SAEM_Hbeta);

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
    double inv_M = 1.0 / (double)M;

    int j, max_nj = 0;
    for (j = 0; j < n; j++) {
        if (nj[j] < 1 || starts[j] < 0 || starts[j] + nj[j] > N) {
            Rf_error("Invalid subject slice bounds in 'starts'/'nj'.");
        }
        if (nj[j] > max_nj) max_nj = nj[j];
    }

    size_t qq = (size_t)q * q;
    size_t dd = (size_t)d * d;

    SEXP s_out_bi     = Rf_protect(Rf_allocMatrix(REALSXP, q, n));
    SEXP s_out_bb     = Rf_protect(Rf_allocVector(REALSXP, (R_xlen_t)qq * n));
    SEXP s_bb_dim     = Rf_protect(Rf_allocVector(INTSXP, 3));
    INTEGER(s_bb_dim)[0] = q;
    INTEGER(s_bb_dim)[1] = q;
    INTEGER(s_bb_dim)[2] = n;
    Rf_setAttrib(s_out_bb, R_DimSymbol, s_bb_dim);

    SEXP s_out_VGi    = Rf_protect(Rf_allocMatrix(REALSXP, npar, n));
    SEXP s_out_sig    = Rf_protect(Rf_allocVector(REALSXP, n));
    SEXP s_out_Hbeta  = Rf_protect(Rf_allocVector(REALSXP, (R_xlen_t)dd * n));
    SEXP s_hb_dim     = Rf_protect(Rf_allocVector(INTSXP, 3));
    INTEGER(s_hb_dim)[0] = d;
    INTEGER(s_hb_dim)[1] = d;
    INTEGER(s_hb_dim)[2] = n;
    Rf_setAttrib(s_out_Hbeta, R_DimSymbol, s_hb_dim);

    SEXP s_out_sumsig = Rf_protect(Rf_allocVector(REALSXP, 1));
    SEXP s_out_sumD   = Rf_protect(Rf_allocMatrix(REALSXP, q, q));
    SEXP s_out_sumb1  = Rf_protect(Rf_allocVector(REALSXP, d));
    SEXP s_out_sumb2  = Rf_protect(Rf_allocMatrix(REALSXP, d, d));

    double *out_bi    = REAL(s_out_bi);
    double *out_bb    = REAL(s_out_bb);
    double *out_VGi   = REAL(s_out_VGi);
    double *out_sig   = REAL(s_out_sig);
    double *out_Hbeta = REAL(s_out_Hbeta);
    double *out_sumD  = REAL(s_out_sumD);
    double *out_sumb1 = REAL(s_out_sumb1);
    double *out_sumb2 = REAL(s_out_sumb2);

    memset(out_sumD,  0, qq * sizeof(double));
    memset(out_sumb1, 0, (size_t)d * sizeof(double));
    memset(out_sumb2, 0, dd * sizeof(double));
    double sumsig = 0.0;

    /* Single upfront scratch allocation sized to max_nj */
    double *bmetro    = (double *) R_alloc((size_t)q * M, sizeof(double));
    double *mu_work   = (double *) R_alloc((size_t)max_nj, sizeof(double));
    double *E_bi      = (double *) R_alloc((size_t)q, sizeof(double));
    double *E_bb      = (double *) R_alloc(qq, sizeof(double));
    double *diff_bb   = (double *) R_alloc(qq, sizeof(double));
    double *E_dui     = (double *) R_alloc((size_t)max_nj, sizeof(double));
    double *E_dui_res = (double *) R_alloc((size_t)max_nj, sizeof(double));
    double *E_VGi     = (double *) R_alloc((size_t)npar, sizeof(double));
    double *E_Hbeta   = (double *) R_alloc(dd, sizeof(double));
    double *V_work    = (double *) R_alloc(qq, sizeof(double));
    double *L_work    = (double *) R_alloc(qq, sizeof(double));
    double *A_work    = (double *) R_alloc(qq, sizeof(double));
    double *cur       = (double *) R_alloc((size_t)q, sizeof(double));
    double *cand      = (double *) R_alloc((size_t)q, sizeof(double));
    double *z_rnd     = (double *) R_alloc((size_t)q, sizeof(double));

    GetRNGstate();

    for (j = 0; j < n; j++) {
        int off = starts[j];
        int nj_j = nj[j];
        int k, r, c, m, s;

        const double *y1 = y + off;
        const double *x1 = x + off;
        const double *bi_old = in_bi + (size_t)j * q;
        const double *bb_old = in_bb + (size_t)j * qq;
        const double *vg_old = in_VGi + (size_t)j * npar;
        const double *hb_old = in_Hbeta + (size_t)j * dd;

        double *bi_new = out_bi + (size_t)j * q;
        double *bb_new = out_bb + (size_t)j * qq;
        double *vg_new = out_VGi + (size_t)j * npar;
        double *hb_new = out_Hbeta + (size_t)j * dd;

        /* Sample M draws from b_i | y_i purely in C */
        mh_draw_nl_subject(M, nj_j, d, q, nc,
                           y1, x1, covar, off, N,
                           bi_old, bb_old, beta, invD,
                           inv_sig, p, p_m1,
                           ops, args, n_ops, consts, n_consts,
                           bmetro,
                           V_work, L_work, A_work, cur, cand, z_rnd, mu_work);

        memset(E_bi, 0, (size_t)q * sizeof(double));
        memset(E_bb, 0, qq * sizeof(double));
        memset(E_dui, 0, (size_t)nj_j * sizeof(double));
        memset(E_dui_res, 0, (size_t)nj_j * sizeof(double));
        double E_sig = 0.0;

        /* Single fused loop over M draws x nj_j observations */
        for (m = 0; m < M; m++) {
            const double *bm = bmetro + (size_t)m * q;
            for (r = 0; r < q; r++) {
                double br = bm[r];
                E_bi[r] += br;
                for (c = 0; c < q; c++) {
                    E_bb[c + (size_t)r * q] += bm[c] * br;
                }
            }

            if (!eval_bc_vec(x1, nj_j, beta, d, bm, q, covar, off, N, nc,
                             ops, args, n_ops, consts, n_consts, mu_work)) {
                for (k = 0; k < nj_j; k++) mu_work[k] = y1[k];
            }

            for (k = 0; k < nj_j; k++) {
                double res = y1[k] - mu_work[k];
                double chi = res * res * inv_sig_tp2;
                if (chi < 1e-8) chi = 1e-8;
                double ui = sqrt(chi * inv_psi) + inv_psi;
                double dui = sqrt(psi / chi);
                E_dui[k] += dui;
                E_dui_res[k] += dui * res;
                E_sig += dui * (res * res) - 2.0 * vp * res + tp4_4 * ui;
            }
        }

        for (r = 0; r < q; r++) E_bi[r] *= inv_M;
        for (size_t u = 0; u < qq; u++) {
            E_bb[u] *= inv_M;
            diff_bb[u] = E_bb[u] - D[u];
        }
        for (k = 0; k < nj_j; k++) {
            E_dui[k] *= inv_M;
            E_dui_res[k] *= inv_M;
        }
        E_sig *= inv_M;

        /* Score vector E_VGi and Hessian E_Hbeta using full N x d grad_all stride */
        for (r = 0; r < d; r++) {
            const double *gr = grad_all + (size_t)r * N + off;
            double g1 = 0.0;
            for (k = 0; k < nj_j; k++) {
                g1 += gr[k] * (E_dui_res[k] - vp);
            }
            E_VGi[r] = 2.0 * inv_sig_tp2 * g1;

            for (c = 0; c < d; c++) {
                const double *gc = grad_all + (size_t)c * N + off;
                double h = 0.0;
                for (k = 0; k < nj_j; k++) {
                    h += gr[k] * gc[k] * E_dui[k];
                }
                E_Hbeta[r + (size_t)c * d] = -inv_sig_tp2 * h;
            }
        }
        E_VGi[d] = -1.5 * (double)nj_j / sigmae + inv_2tp2_sig2 * E_sig;
        for (s = 0; s < ndiag; s++) {
            double acc = 0.0;
            for (size_t u = 0; u < qq; u++) {
                acc += MKronD[s + u * (size_t)ndiag] * diff_bb[u];
            }
            E_VGi[d + 1 + s] = acc;
        }

        /* Stochastic approximation updates & M-step accumulators */
        for (r = 0; r < q; r++) {
            bi_new[r] = one_m_g * bi_old[r] + gamma_k * E_bi[r];
        }
        for (size_t u = 0; u < qq; u++) {
            double val = one_m_g * bb_old[u] + gamma_k * E_bb[u];
            bb_new[u] = val;
            out_sumD[u] += val;
        }
        double sig_j = one_m_g * in_sig[j] + gamma_k * E_sig;
        out_sig[j] = sig_j;
        sumsig += sig_j;

        for (s = 0; s < npar; s++) {
            double val = one_m_g * vg_old[s] + gamma_k * E_VGi[s];
            vg_new[s] = val;
            if (s < d) out_sumb1[s] += val;
        }
        for (size_t u = 0; u < dd; u++) {
            double val = one_m_g * hb_old[u] + gamma_k * E_Hbeta[u];
            hb_new[u] = val;
            out_sumb2[u] += val;
        }
    }

    PutRNGstate();
    REAL(s_out_sumsig)[0] = sumsig;

    const char *names[] = {
        "bi", "bb", "VGi", "sig", "Hbeta", "sumsig", "sumD", "sumb1", "sumb2", ""
    };
    SEXP s_res = Rf_protect(Rf_mkNamed(VECSXP, names));
    SET_VECTOR_ELT(s_res, 0, s_out_bi);
    SET_VECTOR_ELT(s_res, 1, s_out_bb);
    SET_VECTOR_ELT(s_res, 2, s_out_VGi);
    SET_VECTOR_ELT(s_res, 3, s_out_sig);
    SET_VECTOR_ELT(s_res, 4, s_out_Hbeta);
    SET_VECTOR_ELT(s_res, 5, s_out_sumsig);
    SET_VECTOR_ELT(s_res, 6, s_out_sumD);
    SET_VECTOR_ELT(s_res, 7, s_out_sumb1);
    SET_VECTOR_ELT(s_res, 8, s_out_sumb2);

    Rf_unprotect(12);
    return s_res;
}
