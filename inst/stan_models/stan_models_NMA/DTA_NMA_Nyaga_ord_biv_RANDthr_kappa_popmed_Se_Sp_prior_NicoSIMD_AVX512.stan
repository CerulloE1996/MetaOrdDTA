// NicoSIMD_AVX512 version of DTA_NMA_Nyaga_ord_biv_RANDthr_kappa_popmed_Se_Sp_prior.stan written by NicoStan (source model md5 5ac700c4fc390fccb6bba38d84219942; NicoSIMD declarations md5 e66ff8ff811e3e63c41449d24ec30a8b; writer implementation md5 6bb75965331afdf55944ee465bfac0dc)
// NicoSIMD functions used: exp, log, log1m, log1p_exp, log1m_exp, inv_logit, log_inv_logit, Phi, inv_Phi, tanh, logit, log1m_inv_logit, expm1, normal_rng, normal, lgamma, beta, dirichlet, lkj_corr_cholesky, log_diff_exp, std_normal_log_qf, std_normal_lcdf, student_t, log_sum_exp


functions {
    real bmvp_simd_lanes();
    real nico_exp(real x);
    real nico_log(real x);
    real nico_log1m(real x);
    real nico_log1p_exp(real x);
    real nico_log1m_exp(real x);
    real nico_inv_logit(real x);
    real nico_log_inv_logit(real x);
    real nico_Phi(real x);
    real nico_inv_Phi(real x);
    real nico_tanh(real x);
    real nico_logit(real x);
    real nico_log1m_inv_logit(real x);
    real nico_expm1(real x);
    vector nico_exp(vector x);
    vector nico_log(vector x);
    vector nico_log1m(vector x);
    vector nico_log1p_exp(vector x);
    vector nico_log1m_exp(vector x);
    vector nico_inv_logit(vector x);
    vector nico_log_inv_logit(vector x);
    vector nico_Phi(vector x);
    vector nico_inv_Phi(vector x);
    vector nico_tanh(vector x);
    vector nico_logit(vector x);
    vector nico_log1m_inv_logit(vector x);
    vector nico_expm1(vector x);
    row_vector nico_exp(row_vector x);
    row_vector nico_log(row_vector x);
    row_vector nico_log1m(row_vector x);
    row_vector nico_log1p_exp(row_vector x);
    row_vector nico_log1m_exp(row_vector x);
    row_vector nico_inv_logit(row_vector x);
    row_vector nico_log_inv_logit(row_vector x);
    row_vector nico_Phi(row_vector x);
    row_vector nico_inv_Phi(row_vector x);
    row_vector nico_tanh(row_vector x);
    row_vector nico_logit(row_vector x);
    row_vector nico_log1m_inv_logit(row_vector x);
    row_vector nico_expm1(row_vector x);
    matrix nico_exp(matrix x);
    matrix nico_log(matrix x);
    matrix nico_log1m(matrix x);
    matrix nico_log1p_exp(matrix x);
    matrix nico_log1m_exp(matrix x);
    matrix nico_inv_logit(matrix x);
    matrix nico_log_inv_logit(matrix x);
    matrix nico_Phi(matrix x);
    matrix nico_inv_Phi(matrix x);
    matrix nico_tanh(matrix x);
    matrix nico_logit(matrix x);
    matrix nico_log1m_inv_logit(matrix x);
    matrix nico_expm1(matrix x);
    real nico_normal_rng(real mu, real sigma);
    array[] real nico_normal_rng(vector mu, real sigma);
    array[] real nico_normal_rng(real mu, vector sigma);
    array[] real nico_normal_rng(vector mu, vector sigma);
    array[] real nico_normal_rng(row_vector mu, real sigma);
    array[] real nico_normal_rng(array[] real mu, real sigma);
    real nico_normal_lpdf(vector y, vector mu, vector sigma);
    real nico_normal_lpdf(vector y, vector mu, real sigma);
    real nico_normal_lpdf(vector y, real mu, vector sigma);
    real nico_normal_lpdf(vector y, real mu, real sigma);
    real nico_normal_lpdf(row_vector y, row_vector mu, row_vector sigma);
    real nico_normal_lpdf(array[] real y, vector mu, vector sigma);
    real nico_normal_lpdf(array[] real y, vector mu, real sigma);
    real nico_normal_lpdf(array[] real y, real mu, vector sigma);
    real nico_normal_lpdf(array[] real y, real mu, real sigma);
    real nico_normal_lpdf(real y, real mu, real sigma);
    real nico_lgamma(real x);
    vector nico_lgamma(vector x);
    real nico_beta_lpdf(real y, data real alpha, data real beta);
    real nico_beta_lpdf(vector y, vector alpha, vector beta);
    real nico_dirichlet_lpdf(vector theta, vector alpha);
    real nico_lkj_corr_cholesky_lpdf(matrix L, data real eta);
    real nico_log_diff_exp(real x, real y);
    vector nico_log_diff_exp(vector x, vector y);
    real nico_std_normal_log_qf(real x);
    vector nico_std_normal_log_qf(vector x);
    real nico_std_normal_lcdf(real x);
    real nico_student_t_lpdf(vector y, real nu, vector mu, vector sigma);
    real nico_student_t_lpdf(vector y, real nu, vector mu, real sigma);
    real nico_student_t_lpdf(vector y, real nu, real mu, vector sigma);
    real nico_student_t_lpdf(vector y, real nu, real mu, real sigma);
    real nico_student_t_lpdf(array[] real y, real nu, vector mu, vector sigma);
    real nico_student_t_lpdf(array[] real y, real nu, vector mu, real sigma);
    real nico_student_t_lpdf(array[] real y, real nu, real mu, vector sigma);
    real nico_student_t_lpdf(array[] real y, real nu, real mu, real sigma);
    real nico_student_t_lpdf(real y, real nu, real mu, real sigma);
    real nico_log_sum_exp(vector x);
    real nico_log_sum_exp(row_vector x);
    real nico_log_sum_exp(matrix x);
    real nico_log_sum_exp(array[] real x);
    real nico_log_sum_exp(real a, real b);
    vector nico_log_sum_exp(vector a, vector b);
    vector nico_log_sum_exp(real a, vector b);
    vector nico_log_sum_exp(vector a, real b);
        ////
        //// Include files to compile the necessary custom (user-defined) Stan functions:
        ////
        #include "Stan_fns_basic_NicoSIMD_AVX.stan"
        #include "Stan_fns_corr_NicoSIMD_AVX.stan"
        #include "Stan_fns_ordinal_NicoSIMD_AVX.stan"
        #include "Stan_fns_log_lik_NicoSIMD_AVX.stan"
        #include "Stan_fns_ragged_NicoSIMD_AVX.stan"
        #include "Stan_fns_NMA_NicoSIMD_AVX.stan"
        #include "Stan_fns_model_fit_NicoSIMD_AVX.stan"
        #include "Stan_fns_Jacobian_NicoSIMD_AVX.stan"
        #include "Stan_fns_simplex_NicoSIMD_AVX.stan"
        #include "Stan_fns_NMA_bivariate_NicoSIMD_AVX.stan"

        //// ---- Exact normalized Set-0 marginal log-density at chosen cutoffs via 24-node Laplace-centered Gauss-Hermite:
        real log_Set0_marginal_at_chosen_cutoffs(vector x_chosen,
                                                 vector alpha_of_the_segments,
                                                 real v0,
                                                 int use_probit_link) {
              int m = num_elements(x_chosen);
              if (m == 0) return 0.0;
              for (j in 1:m) {
                    if (is_inf(x_chosen[j]) || is_nan(x_chosen[j])) reject("log_Set0_marginal_at_chosen_cutoffs: x_chosen is not finite");
                    if (j > 1 && !(x_chosen[j] > x_chosen[j - 1])) reject("log_Set0_marginal_at_chosen_cutoffs: x_chosen is not strictly increasing");
              }
              //// (probit with every segment weight 1: the integrand is Gaussian in b, so the marginal is closed-form)
              if (use_probit_link == 1 && min(alpha_of_the_segments) == 1.0 && max(alpha_of_the_segments) == 1.0) {
                    real inv_denom = 1.0 / (1.0 + m * v0);
                    real c_of_the_shift = v0 * inv_denom;
                    real sum_of_x = sum(x_chosen);
                    return nico_lgamma(m + 1.0) - m * 0.91893853320467274178 + 0.5 * nico_log(inv_denom)
                           - 0.5 * (dot_self(x_chosen) - c_of_the_shift * square(sum_of_x));
              }
              vector[24] gh_t = [
                  -8.50780351919527433e+00, -7.43789066602167104e+00, -6.54167500509862876e+00, -5.73274717525120181e+00,
                  -4.97804137463911367e+00, -4.26038360501990354e+00, -3.56930676407355918e+00, -2.89772864322331181e+00,
                  -2.24046785169175244e+00, -1.59348042981641846e+00, -9.53421922932108146e-01, -3.17370096629455034e-01,
                   3.17370096629453258e-01,  9.53421922932111698e-01,  1.59348042981641846e+00,  2.24046785169175156e+00,
                   2.89772864322331269e+00,  3.56930676407356007e+00,  4.26038360501990709e+00,  4.97804137463911989e+00,
                   5.73274717525120003e+00,  6.54167500509863320e+00,  7.43789066602166216e+00,  8.50780351919525657e+00 ]';
              vector[24] gh_lw = [
                  -3.69042806607304854e+01, -2.86212344883108756e+01, -2.24843031451895179e+01, -1.76020197436324572e+01,
                  -1.36185797828409356e+01, -1.03468101270751411e+01, -7.67407824125704963e+00, -5.52732585071174043e+00,
                  -3.85723446710271611e+00, -2.63012623460007200e+00, -1.82350086207048112e+00, -1.42349743041213506e+00,
                  -1.42349743041215793e+00, -1.82350086207048467e+00, -2.63012623460007866e+00, -3.85723446710268059e+00,
                  -5.52732585071170757e+00, -7.67407824125703453e+00, -1.03468101270751269e+01, -1.36185797828409267e+01,
                  -1.76020197436324182e+01, -2.24843031451895001e+01, -2.86212344883107441e+01, -3.69042806607303291e+01 ]';
              real sum_seg = sum(alpha_of_the_segments);
              real lg_const = nico_lgamma(sum_seg) - sum(nico_lgamma(alpha_of_the_segments));
              real inv_v0 = 1.0 / v0;
              real b_star = 0.0;
              {
                    real cum_w = 0.0;
                    for (j in 1:m) {
                          cum_w += alpha_of_the_segments[j];
                          real p_m = cum_w / sum_seg;
                          real q_m = (use_probit_link == 1) ? nico_inv_Phi(p_m) : nico_logit(p_m);
                          b_star += (q_m - x_chosen[j]);
                    }
                    b_star /= m;
              }
              real sig_star = 1.0;
              for (it in 1:11) {
                    vector[m] z = x_chosen + b_star;
                    vector[m] lF;
                    vector[m] lS;
                    vector[m] lf;
                    if (use_probit_link == 1) {
                          for (j in 1:m) {
                                lF[j] = nico_std_normal_lcdf(z[j] |);
                                lS[j] = nico_std_normal_lcdf(-z[j] |);
                                lf[j] = -0.5 * square(z[j]) - 0.91893853320467274178;
                          }
                    } else {
                          lF = nico_log_inv_logit(z);
                          lS = nico_log1m_inv_logit(z);
                          lf = lF + lS;
                    }
                    vector[m + 1] log_q;
                    log_q[1] = lF[1];
                    log_q[m + 1] = lS[m];
                    for (j in 2:m) {
                          log_q[j] = (z[j - 1] >= 0.0) ? nico_log_diff_exp(lS[j - 1], lS[j]) : nico_log_diff_exp(lF[j], lF[j - 1]);
                    }
                    vector[m] r_own = nico_exp(lf - log_q[1:m]);
                    vector[m] r_nxt = nico_exp(lf - log_q[2:(m + 1)]);
                    real sum_dg = 0.0;
                    real sum_d2 = -inv_v0;
                    for (j in 1:m) {
                          real df_j = (use_probit_link == 1) ? (-z[j]) : (nico_exp(lS[j]) - nico_exp(lF[j]));
                          sum_dg += (alpha_of_the_segments[j] - 1.0) * r_own[j] - (alpha_of_the_segments[j + 1] - 1.0) * r_nxt[j] + df_j;
                          sum_d2 -= (use_probit_link == 1) ? 1.0 : (2.0 * nico_exp(lf[j]));
                    }
                    if (alpha_of_the_segments[1] != 1.0) {
                          real df1 = (use_probit_link == 1) ? (-z[1]) : (nico_exp(lS[1]) - nico_exp(lF[1]));
                          sum_d2 += (alpha_of_the_segments[1] - 1.0) * (df1 * r_own[1] - square(r_own[1]));
                    }
                    if (alpha_of_the_segments[m + 1] != 1.0) {
                          real dfm = (use_probit_link == 1) ? (-z[m]) : (nico_exp(lS[m]) - nico_exp(lF[m]));
                          sum_d2 += (alpha_of_the_segments[m + 1] - 1.0) * (-dfm * r_nxt[m] - square(r_nxt[m]));
                    }
                    for (i in 2:m) {
                          if (alpha_of_the_segments[i] != 1.0) {
                                real df_hi = (use_probit_link == 1) ? (-z[i]) : (nico_exp(lS[i]) - nico_exp(lF[i]));
                                real df_lo = (use_probit_link == 1) ? (-z[i - 1]) : (nico_exp(lS[i - 1]) - nico_exp(lF[i - 1]));
                                real ui = r_own[i] - r_nxt[i - 1];
                                sum_d2 += (alpha_of_the_segments[i] - 1.0) * (df_hi * r_own[i] - df_lo * r_nxt[i - 1] - square(ui));
                          }
                    }
                    if (it == 11) {
                          sig_star = inv_sqrt(-sum_d2);
                    } else {
                          real dg_db = -b_star * inv_v0 + sum_dg;
                          real step = -dg_db / sum_d2;
                          if (step >  2.0) step =  2.0;
                          if (step < -2.0) step = -2.0;
                          b_star += step;
                    }
              }
              vector[24] lw_terms;
              for (i in 1:24) {
                    real b_i = b_star + sig_star * gh_t[i];
                    vector[m] z = x_chosen + b_i;
                    vector[m] lF;
                    vector[m] lS;
                    vector[m] lf;
                    if (use_probit_link == 1) {
                          for (j in 1:m) {
                                lF[j] = nico_std_normal_lcdf(z[j] |);
                                lS[j] = nico_std_normal_lcdf(-z[j] |);
                                lf[j] = -0.5 * square(z[j]) - 0.91893853320467274178;
                          }
                    } else {
                          lF = nico_log_inv_logit(z);
                          lS = nico_log1m_inv_logit(z);
                          lf = lF + lS;
                    }
                    vector[m + 1] log_q;
                    log_q[1] = lF[1];
                    log_q[m + 1] = lS[m];
                    for (j in 2:m) {
                          log_q[j] = (z[j - 1] >= 0.0) ? nico_log_diff_exp(lS[j - 1], lS[j]) : nico_log_diff_exp(lF[j], lF[j - 1]);
                    }
                    real val_i = -0.5 * square(b_i) * inv_v0 + lg_const + sum(lf);
                    for (s_i in 1:(m + 1)) {
                          if (alpha_of_the_segments[s_i] != 1.0) {
                                val_i += (alpha_of_the_segments[s_i] - 1.0) * log_q[s_i];
                          }
                    }
                    lw_terms[i] = gh_lw[i] + val_i + 0.5 * square(gh_t[i]);
              }
              return -0.5 * nico_log(v0) + nico_log(sig_star) + nico_log_sum_exp(lw_terms);
        }
}


data {
      
          int<lower=1> n_studies;
          int<lower=1> n_index_tests;
          ////
          array[n_index_tests] int<lower=1> n_studies_per_test;
          ////
          array[n_index_tests] int<lower=1> n_thr;
          array[n_index_tests] int<lower=2> n_cat;
          int<lower=1> n_thr_max; // corresponding to the test with the most thresholds/cutpoints. 
          int<lower=2> n_cat_max; // corresponding to the test with the most thresholds/cutpoints. 
          ////
          array[n_index_tests, n_studies] int n_obs_cutpoints; //// OBSERVED cutpoints for test t in study s
          ////
          array[n_studies, n_index_tests] int<lower=0, upper=1> indicator_index_test_in_study; // Binary ind. if test t is in study s
          ////
          //// ---- Data:
          ////
          array[n_index_tests, 2, n_studies, n_thr_max + 1] int x;
          array[n_index_tests, 2, n_studies, n_thr_max + 1] int cutpoint_index;;
          ////
          //// ---- Covariates:
          ////
          array[n_index_tests] int n_covariates_nd;
          array[n_index_tests] int n_covariates_d;
          array[n_index_tests] matrix[n_studies, max(n_covariates_nd)] X_nd;
          array[n_index_tests] matrix[n_studies, max(n_covariates_d)]  X_d;
          array[n_index_tests] vector[max(n_covariates_nd)] baseline_case_nd;  
          array[n_index_tests] vector[max(n_covariates_d)]  baseline_case_d;   
          ////
          //// ---- Priors for beta:
          ////
          array[n_index_tests] matrix[2, max(max(n_covariates_nd), max(n_covariates_d))] prior_beta_mu_mean;
          array[n_index_tests] matrix<lower=0.0>[2, max(max(n_covariates_nd), max(n_covariates_d))] prior_beta_mu_SD;
          matrix<lower=0.0>[n_index_tests, 2] prior_beta_tau_SD;
          vector<lower=0.0>[2] prior_beta_sigma_SD; //// "sigma's (Nyaga et al. notation) are shared between tests.
          ////
          //// Priors (and possible restrictions) for between-study correlations:
          ////
          real<lower=-1.0, upper=+1.0> beta_corr_lb;
          real<lower=beta_corr_lb, upper=+1.0>  beta_corr_ub;
          real<lower=0.0>  prior_beta_corr_LKJ;
          ////
          //// ---- Induced-Dirichlet priors:
          ////
          array[2] matrix[n_index_tests, n_cat_max] prior_dirichlet_phi;
          array[2] vector[n_index_tests] prior_kappa_mean;
          array[2] vector<lower=0.0>[n_index_tests] prior_kappa_SD;
          array[2] vector[n_index_tests] prior_kappa_df;
          real<lower=0.0> kappa_lb;
          real<lower=kappa_lb>  kappa_ub;
          ////
          //// ---- Priors directly on Sp (c = 1) and Se (c = 2) at chosen cutoffs, per test:
          //// ---- (hyperparameters on the scale P = Sp for c = 1 and P = 1 - Se for c = 2)
          ////
          int<lower=0, upper=1> use_Se_Sp_prior;     //// 0 = original cutpoint prior
          int<lower=1, upper=4> Se_Sp_prior_type;    //// 1 = Dirichlet, 2-3 = Betas, 4 = link-scale Normal
          int<lower=0, upper=n_thr_max> n_chosen_cutoffs_max;
          array[n_index_tests, 2] int<lower=0, upper=n_chosen_cutoffs_max> n_chosen_cutoffs;
          array[n_index_tests, 2, n_chosen_cutoffs_max] int<lower=1, upper=n_thr_max> chosen_cutoffs;
          array[n_index_tests, 2] vector<lower=0.0>[n_chosen_cutoffs_max + 1] prior_Se_Sp_dirichlet_A;
          array[n_index_tests, 2] matrix<lower=0.0>[n_chosen_cutoffs_max, 2] prior_Se_Sp_beta;
          //// Mean and SD of link(Sp), link(Se)
          array[n_index_tests, 2] matrix[n_chosen_cutoffs_max, 2] prior_Se_Sp_link_mean_SD;
          ////
          //// ---- Other:
          ////
          int<lower=0, upper=1> softplus;
          int<lower=0, upper=1> log_lik_indicator; //// 1 = compute log_lik_study; 0 = skip it
          real C_raw_lower;
          real C_raw_upper;
          ////
          int use_probit_link;
          ////
          int hetero_sigma;
          int compound_symmetry;
          ////
          array[n_studies] int<lower=0, upper=1> K_fold_CV_indicator;
}


transformed data {
          ////
          //// ---- Under the Se / Sp prior the set 0 prior of (summary cutpoints, intercept) of each test is kept and what
          ////      it implies for C_mu - Xbeta_baseline is divided out (model block). Both are written for the probit link
          ////      and for prior_dirichlet_phi = (1, ..., 1) only:
          ////
          if (use_Se_Sp_prior == 1) {
                if (use_probit_link != 1) reject("the Se / Sp prior of this model needs the probit link");
                for (t in 1:n_index_tests) {
                      for (c in 1:2) {
                            for (j in 1:n_cat[t]) {
                                  if (prior_dirichlet_phi[c][t, j] != 1.0) {
                                        reject("the Se / Sp prior of this model needs prior_dirichlet_phi = (1, ..., 1): t = ", t,
                                               ", c = ", c);
                                  }
                            }
                      }
                }
          }
          ////
          int n_covariates_max = max(max(n_covariates_nd), max(n_covariates_d));
          ////
          array[n_index_tests, 2, n_studies, n_thr_max] int x_2;
          array[n_index_tests, 2, n_studies] int N_total;
          array[n_index_tests, 2, n_studies, n_thr_max] int n;
          //// ---- Initialize with -1 (missing indicator):
          for (t in 1:n_index_tests) {
              for (c in 1:2) {
                for (s in 1:n_studies) {
                    N_total[t, c, s] = -1;
                    for (k in 1:n_thr_max) {
                      x_2[t, c, s, k]  = -1;
                      n[t, c, s, k]    = -1;
                    }
                }
              }
          }
          ////
          for (t in 1:n_index_tests) {
                for (s in 1:n_studies) {
                          for (c in 1:2) {
                              N_total[t, c, s] = x[t, c, s, 1];
                              for (k in 1:n_thr[t]) {
                                 x_2[t, c, s, k] = x[t, c, s, k + 1];
                              }
                          }
                          for (c in 1:2) {
                               n[t, c][s, 1] = N_total[t, c, s];
                               for (k in 2:n_obs_cutpoints[t, s]) {
                                          n[t, c, s, k] = x_2[t, c, s, k - 1];
                               }
                          }
                }
          }
          ////
          int n_total_C_per_class_if_fixed = sum(n_thr); // total # of fixed-effect cutpoints
          ////
          //// ---- Calculate indices:
          ////
          array[n_index_tests] int start_index = calculate_start_indices(n_thr, n_index_tests);
          array[n_index_tests] int end_index   = calculate_end_indices(n_thr, n_index_tests, start_index);
          ////
          int n_test_pairs = n_index_tests * (n_index_tests - 1) / 2;
          ////
          int n_total_study_thresh = 0;
          for (t in 1:n_index_tests) {
              n_total_study_thresh += n_studies_per_test[t] * n_thr[t];
          }
          ////
          int n_total_obs = 0;
          for (t in 1:n_index_tests) {
            for (s in 1:n_studies) {
              if (indicator_index_test_in_study[s, t] == 1) {
                  n_total_obs += 1;
              }
            }
          }
          ////
          int n_total_C_if_random = 0;
          for (t in 1:n_index_tests) {
            n_total_C_if_random += n_thr[t]*n_studies_per_test[t];
          }
          ////
          //// ---- Sums of prior_dirichlet_phi over the segments between chosen cutoffs, per test:
          ////
          array[n_index_tests, 2] vector[n_chosen_cutoffs_max + 1] alpha_of_the_segments;
          for (t in 1:n_index_tests) {
              for (c in 1:2) {
                    alpha_of_the_segments[t, c] = rep_vector(0.0, n_chosen_cutoffs_max + 1);
                    int k_previous = 0;
                    for (j in 1:n_chosen_cutoffs[t, c]) {
                         int k = chosen_cutoffs[t, c, j];
                         if (k <= k_previous) reject("chosen_cutoffs must rise: t = ", t, ", c = ", c);
                         if (k > n_thr[t]) reject("chosen_cutoffs above n_thr[t]: t = ", t, ", c = ", c);
                         if (use_Se_Sp_prior == 1 && Se_Sp_prior_type == 4 &&
                             prior_Se_Sp_link_mean_SD[t, c][j, 2] <= 0.0) {
                              reject("The link-scale prior SD must be positive: t = ", t, ", c = ", c,
                                     ", j = ", j);
                         }
                         alpha_of_the_segments[t, c][j] = sum(prior_dirichlet_phi[c][t, (k_previous + 1):k]);
                         k_previous = k;
                    }
                    alpha_of_the_segments[t, c][n_chosen_cutoffs[t, c] + 1] =
                         sum(prior_dirichlet_phi[c][t, (k_previous + 1):(n_thr[t] + 1)]);
              }
          }
          ////
          //// ---- n_studies_per_test[t] must be the number of studies with test t:
          ////
          for (t in 1:n_index_tests) {
                if (sum(indicator_index_test_in_study[, t]) != n_studies_per_test[t]) {
                      reject("n_studies_per_test[", t, "] is not the number of studies with test ", t);
                }
          }
          ////
          //// ---- The reported cutpoints of each test in each study, test after test, study after study (C_raw_vec
          ////      and C_vec hold only these):
          ////
          array[n_index_tests, n_studies] int n_reported_cutpoints;
          for (t in 1:n_index_tests) {
                for (s in 1:n_studies) {
                      n_reported_cutpoints[t, s] = 0;
                      if (indicator_index_test_in_study[s, t] == 1) {
                            for (cut_i in 1:n_obs_cutpoints[t, s]) {
                                 if (cutpoint_index[t, 1, s, cut_i + 1] != cutpoint_index[t, 2, s, cut_i + 1]) {
                                      reject("cutpoint_index must be the same for both classes: t = ", t, ", s = ", s);
                                 }
                                 if (cutpoint_index[t, 1, s, cut_i + 1] != -1) n_reported_cutpoints[t, s] += 1;
                            }
                      }
                }
          }
          int n_C = sum(to_array_1d(n_reported_cutpoints));  //// the reported cutpoints of all tests and studies
          int n_study_tests_with_a_cutpoint = 0;
          for (t in 1:n_index_tests) {
                for (s in 1:n_studies) {
                      if (n_reported_cutpoints[t, s] > 0) n_study_tests_with_a_cutpoint += 1;
                }
          }
          array[n_index_tests, n_studies] int first_C_of_each_study;
          array[n_index_tests, n_studies] int first_segment_of_each_study;
          array[n_index_tests, n_studies, n_thr_max] int position_of_each_C;  //// 0 when cut_i is not reported
          array[n_C - n_study_tests_with_a_cutpoint] int position_of_each_increment;
          array[2] vector[n_C] C_raw_lower_of_each_C;
          array[2] vector[n_C] C_raw_upper_of_each_C;
          array[n_C + n_total_obs] int upper_index_of_each_segment;  //// a segment = the categories k_(j - 1) + 1 to k_j
          array[n_C + n_total_obs] int lower_index_of_each_segment;
          {
                //// (each one-cutpoint step lies between these, as each element of the full C_raw_vec did; a gap of g
                ////  cutpoints is g such steps)
                real step_lower = (softplus == 1) ? nico_log1p_exp(C_raw_lower) : nico_exp(C_raw_lower);
                real step_upper = (softplus == 1) ? nico_log1p_exp(C_raw_upper) : nico_exp(C_raw_upper);
                int p = 0;
                int q = 0;
                int i = 0;
                for (t in 1:n_index_tests) {
                      for (s in 1:n_studies) {
                            first_C_of_each_study[t, s] = p + 1;
                            first_segment_of_each_study[t, s] = q + 1;
                            for (cut_i in 1:n_thr_max) position_of_each_C[t, s, cut_i] = 0;
                            if (indicator_index_test_in_study[s, t] == 1) {
                                  int k_previous = 0;
                                  for (cut_i in 1:n_obs_cutpoints[t, s]) {
                                       int k = cutpoint_index[t, 1, s, cut_i + 1];
                                       if (k != -1) {
                                            if (k <= k_previous) reject("cutpoint_index must rise: t = ", t, ", s = ", s);
                                            p += 1;
                                            q += 1;
                                            position_of_each_C[t, s, cut_i] = p;
                                            upper_index_of_each_segment[q] = k + 1;
                                            lower_index_of_each_segment[q] = k_previous + 1;
                                            if (k_previous == 0) {
                                                 C_raw_lower_of_each_C[1][p] = C_raw_lower + (k - 1) * step_lower;
                                                 C_raw_upper_of_each_C[1][p] = C_raw_upper + (k - 1) * step_upper;
                                            } else {
                                                 i += 1;
                                                 position_of_each_increment[i] = p;
                                                 C_raw_lower_of_each_C[1][p] = (softplus == 1) ?
                                                                               nico_log(nico_expm1((k - k_previous) * step_lower)) :
                                                                               C_raw_lower + nico_log(k - k_previous);
                                                 C_raw_upper_of_each_C[1][p] = (softplus == 1) ?
                                                                               nico_log(nico_expm1((k - k_previous) * step_upper)) :
                                                                               C_raw_upper + nico_log(k - k_previous);
                                            }
                                            k_previous = k;
                                       }
                                  }
                                  q += 1;
                                  upper_index_of_each_segment[q] = n_cat[t] + 1;
                                  lower_index_of_each_segment[q] = k_previous + 1;
                            }
                      }
                }
                C_raw_lower_of_each_C[2] = C_raw_lower_of_each_C[1];
                C_raw_upper_of_each_C[2] = C_raw_upper_of_each_C[1];
          }
          ////
          //// ---- Every observed cutpoint of a study in the likelihood (with the test, and counted in the
          ////      cross-validation) must have its index:
          ////
          for (t in 1:n_index_tests) {
                for (c in 1:2) {
                      for (s in 1:n_studies) {
                            if ((indicator_index_test_in_study[s, t] == 1) && (K_fold_CV_indicator[s] == 1)) {
                                  for (cut_i in 1:n_obs_cutpoints[t, s]) {
                                        if (cutpoint_index[t, c, s, cut_i + 1] < 1) {
                                              reject("a reported cutpoint without its index: ",
                                                     "test ", t, ", class ", c, ", study ", s,
                                                     ", reported cutpoint ", cut_i);
                                        }
                                  }
                            }
                      }
                }
          }
}


parameters {
          matrix[2, n_studies] beta_eta_z;
          array[2] vector[n_total_obs] beta_delta_z_vec; //// Standard normal RVs for test-specific effects
          ////
          array[n_index_tests] matrix[2, n_covariates_max] beta_mu;
          ////
          //// ---- "NMA" params:
          ////
          vector<lower=0.0>[2] beta_sigma;  //// Var component - Between-study SD (Nyaga's σ)
          matrix<lower=0.0>[n_index_tests, 2] beta_tau_raw;
          ////
          real<lower=beta_corr_lb, upper=beta_corr_ub> beta_corr;  //// between-study corr (possibly restricted)
          ////
          //// ---- Cutpoints and Induced-Dirichlet params:
          //// 
          // array[2] vector<lower=-7.5, upper=2.5>[n_total_study_thresh] C_raw_vec;  //// RAW LOG-DIFFS
          array[2] vector<lower=C_raw_lower_of_each_C, upper=C_raw_upper_of_each_C>[n_C] C_raw_vec;  //// RAW LOG-DIFFS of the reported cutpoints only
          array[2] vector<lower=-5.0, upper=5.0>[n_total_C_per_class_if_fixed] raw_dirichlet_phi_vec; // props/probs
          // array[2] vector<lower=0.0, upper=10.0>[n_index_tests] log_kappa; 
          array[2] vector<lower=kappa_lb, upper=kappa_ub>[n_index_tests] kappa;
} 


transformed parameters {
          array[2] vector[n_index_tests] log_kappa;
          for (c in 1:2) {
             log_kappa[c] = nico_log(kappa[c]);
          }
          ////
          matrix<lower=0.0>[n_index_tests, 2] beta_tau;
          if (compound_symmetry) {
              for (t in 1:n_index_tests) {
                int test_1_idx = 1;
                for (c in 1:2) {
                  beta_tau[t, c] = beta_tau_raw[test_1_idx, c];
                }
              }
          } else {
              beta_tau = beta_tau_raw;
          }
          ////
          array[2] matrix[n_index_tests, n_cat_max] dirichlet_phi; // props/probs
          array[2] matrix[n_index_tests, n_cat_max] alpha;
          real log_det_J_simplex = 0.0;
          ////
          for (t in 1:n_index_tests) {
              for (c in 1:2) {
                    vector[n_thr[t]] raw_vec_simplex_t = get_test_values(
                                                         raw_dirichlet_phi_vec[c], start_index, end_index, t);
                    vector[n_cat[t] + 1] out = stickbreaking_logistic_simplex_constrain_inc_J(raw_vec_simplex_t);
                    ////
                    log_det_J_simplex += out[1];
                    ////
                    dirichlet_phi[c][t, 1:n_cat[t]] = to_row_vector(out[2:(n_cat[t] + 1)]);
                    ////
                    alpha[c][t, 1:n_cat[t]] = 0.01 + dirichlet_phi[c][t, 1:n_cat[t]] * kappa[c][t];
              }
          }
          ////
          //// ---- Construct study-specific cutpoints:
          ////
          array[2] vector[n_C] C_vec;  //// the reported cutpoints of each test in each study only, as construct_C on each
          real log_det_J_cutpoints = 0.0;
          for (c in 1:2) {
                vector[n_C - n_study_tests_with_a_cutpoint] increments_of_the_cutpoints =
                      (softplus == 1) ? nico_log1p_exp(C_raw_vec[c][position_of_each_increment]) :
                                        nico_exp(C_raw_vec[c][position_of_each_increment]);
                C_vec[c] = C_raw_vec[c];
                for (i in 1:(n_C - n_study_tests_with_a_cutpoint)) {
                      int p = position_of_each_increment[i];
                      C_vec[c][p] = C_vec[c][p - 1] + increments_of_the_cutpoints[i];
                }
                //// (a study's first reported cutpoint is C_raw_vec itself; each later one adds an exp() or softplus step)
                log_det_J_cutpoints += (softplus == 1) ? sum(nico_log_inv_logit(C_raw_vec[c][position_of_each_increment])) :
                                                         sum(C_raw_vec[c][position_of_each_increment]);
          }
          ////
          //// ---- Construct simple 2x2 (bivariate) between-study corr matrices:
          ////
          cholesky_factor_corr[2] beta_L_Omega = make_bivariate_L_Omega(beta_corr);
          cholesky_factor_cov[2]  beta_L_Sigma = diag_pre_multiply(beta_sigma, beta_L_Omega);
          ////
          //// ---- "NMA" params:
          ////
          array[n_index_tests] matrix[n_studies, 2] Xbeta = init_array_of_matrices(n_studies, 2, n_index_tests, 0.0); // NOT local
          ////
          {
              {
                int counter = 0;
                 for (s in 1:n_studies) {
                     vector[2] beta_eta = beta_L_Sigma * beta_eta_z[1:2, s];
                     for (t in 1:n_index_tests) { 
                      if (indicator_index_test_in_study[s, t] == 1) {
                          counter += 1;
                          vector[2] beta_delta;
                          vector[2] beta_random;
                          for (c in 1:2) {
                              beta_delta[c] = beta_tau[t, c] * beta_delta_z_vec[c][counter];
                          }
                          ////
                          beta_random = beta_delta + beta_eta;
                          ////
                          Xbeta[t][s, 1] = X_nd[t][s, 1:n_covariates_nd[t]] * to_vector(beta_mu[t][1, 1:n_covariates_nd[t]]) + 
                                           beta_random[1];
                          Xbeta[t][s, 2] = X_d[t][s, 1:n_covariates_d[t]]   * to_vector(beta_mu[t][2, 1:n_covariates_d[t]])  + 
                                           beta_random[2];
                      }
                  }
                }
              }
          }
}


model {
          ////
          //// ---- Priors:
          ////
          for (t in 1:n_index_tests) {
              beta_mu[t][1, 1:n_covariates_nd[t]] ~ nico_normal(
                                                    prior_beta_mu_mean[t][1, 1:n_covariates_nd[t]], 
                                                    prior_beta_mu_SD[t][1, 1:n_covariates_nd[t]]);  
              beta_mu[t][2, 1:n_covariates_d[t]]  ~ nico_normal(
                                                    prior_beta_mu_mean[t][2, 1:n_covariates_d[t]],  
                                                    prior_beta_mu_SD[t][2, 1:n_covariates_d[t]]);
          }
          ////
          to_vector(beta_tau_raw) ~ nico_normal(0.0, to_vector(prior_beta_tau_SD));
          beta_L_Omega ~ nico_lkj_corr_cholesky(prior_beta_corr_LKJ);
          ////
          for (c in 1:2) {
              beta_sigma[c] ~ nico_normal(0.0, prior_beta_sigma_SD[c]);
          }
          ////
          //// ---- Priors for Induced-Dirichlet params for each test:
          ////
          for (t in 1:n_index_tests) {
              for (c in 1:2) {
                 log_kappa[c][t] ~ nico_student_t(prior_kappa_df[c][t], prior_kappa_mean[c][t], prior_kappa_SD[c][t]);
                 target += -log_kappa[c][t];
                 // kappa[c][t] ~ normal(0.0, 1000);
                 ////
                 vector[n_cat[t]] alpha_vec = to_vector(alpha[c][t, 1:n_cat[t]]);
                 //// (the anchor point: the baseline case of test t at the prior means)
                 real anchor_ct = (c == 1) ? dot_product(baseline_case_nd[t][1:n_covariates_nd[t]],
                                                         to_vector(prior_beta_mu_mean[t][1, 1:n_covariates_nd[t]])) :
                                             dot_product(baseline_case_d[t][1:n_covariates_d[t]],
                                                         to_vector(prior_beta_mu_mean[t][2, 1:n_covariates_d[t]]));
                 ////
                 if (use_Se_Sp_prior == 1 && n_chosen_cutoffs[t, c] > 0) {

                      matrix[n_chosen_cutoffs[t, c], 2] prior_beta_of_this_class = prior_Se_Sp_beta[t, c][1:n_chosen_cutoffs[t, c], ];
                      matrix[n_chosen_cutoffs[t, c], 2] prior_link_mean_SD_of_this_class = prior_Se_Sp_link_mean_SD[t, c][1:n_chosen_cutoffs[t, c], ];
                      ////
                      if (c == 2) {
                           prior_link_mean_SD_of_this_class[, 1] = - prior_link_mean_SD_of_this_class[, 1];
                           if (Se_Sp_prior_type == 2) {
                                prior_beta_of_this_class = append_col(prior_beta_of_this_class[, 2],
                                                                      prior_beta_of_this_class[, 1]);
                           }
                      }
                      real Xbeta_baseline = (c == 1) ?
                           dot_product(baseline_case_nd[t][1:n_covariates_nd[t]],
                                       to_vector(beta_mu[t][1, 1:n_covariates_nd[t]])) :
                           dot_product(baseline_case_d[t][1:n_covariates_d[t]],
                                       to_vector(beta_mu[t][2, 1:n_covariates_d[t]]));
                      ////
                      //// (the shapes of the Beta of each cutpoint from alpha itself: sum(alpha) = kappa + 0.01 * n_cat)
                      ////
                      real alpha_0 = sum(alpha_vec);
                      vector[n_thr[t]] P_of_alpha = cumulative_sum(alpha_vec[1:n_thr[t]]) / alpha_0;
                      vector[n_thr[t]] P_upper_of_alpha = reverse(cumulative_sum(reverse(alpha_vec[2:n_cat[t]]))) / alpha_0;
                      int m_c = n_chosen_cutoffs[t, c];
                      array[m_c] int cuts_c = chosen_cutoffs[t, c, 1:m_c];
                      vector[m_c + 1] alpha_seg_c = alpha_of_the_segments[t, c][1:(m_c + 1)];
                      vector[m_c] popmed_chosen;
                      vector[m_c] log_J_chosen;
                      real log_kappa_over_alpha0 = nico_log(kappa[c][t] / alpha_0);
                      for (j in 1:m_c) {
                           int k = cuts_c[j];
                           vector[2] median_and_log_J = dirichlet_cutpoint_median_and_log_J( P_of_alpha[k],
                                                                                             P_upper_of_alpha[k],
                                                                                             alpha_0,
                                                                                             use_probit_link);
                           popmed_chosen[j] = median_and_log_J[1];
                           log_J_chosen[j]  = median_and_log_J[2] + log_kappa_over_alpha0;
                      }
                      vector[m_c] x_chosen = popmed_chosen + (anchor_ct - Xbeta_baseline);
                      real v0 = (c == 1) ?
                                dot_self(baseline_case_nd[t][1:n_covariates_nd[t]] .*
                                         to_vector(prior_beta_mu_SD[t][1, 1:n_covariates_nd[t]])) :
                                dot_self(baseline_case_d[t][1:n_covariates_d[t]]  .*
                                         to_vector(prior_beta_mu_SD[t][2, 1:n_covariates_d[t]]));
                      ////
                      //// ---- Dirichlet of dirichlet_phi (each weight of 1 left out, as 0 x log(phi)):
                      ////
                      for (k in 1:n_cat[t]) {
                           if (prior_dirichlet_phi[c][t, k] != 1.0) {
                                target += (prior_dirichlet_phi[c][t, k] - 1.0) * nico_log(dirichlet_phi[c][t, k]);
                           }
                      }
                      ////
                      //// ---- Minus the Dirichlet of the segment sums of dirichlet_phi between the chosen cutoffs (each sum
                      ////      taken over its own categories):
                      ////
                      {
                           int k_previous = 0;
                           for (j in 1:(m_c + 1)) {
                                int k = (j <= m_c) ? cuts_c[j] : n_cat[t];
                                if (alpha_seg_c[j] != 1.0) {
                                     target += - (alpha_seg_c[j] - 1.0) * nico_log(sum(dirichlet_phi[c][t, (k_previous + 1):k]));
                                }
                                k_previous = k;
                           }
                      }
                      ////
                      //// ---- Jacobian of each population-median cutpoint at the chosen cutoffs, and the induced Dirichlet
                      ////      (weights alpha_seg_c) of those medians, every category probability on the log scale:
                      ////
                      target += sum(log_J_chosen);
                      target += induced_dirichlet_given_C_on_the_log_scale_lupdf(popmed_chosen | alpha_seg_c, use_probit_link);
                      ////
                      //// ---- Minus the marginal under Set-0 of x_chosen = C_mu - Xbeta_baseline at the chosen cutoffs:
                      ////
                      target += - log_Set0_marginal_at_chosen_cutoffs(x_chosen, alpha_seg_c, v0, use_probit_link);
                      ////
                      //// ---- Se / Sp prior of x_chosen, on the log scale (types 3 and 4: Normal on the link scale):
                      ////
                      if (Se_Sp_prior_type == 1) {
                           target += induced_dirichlet_given_C_on_the_log_scale_lupdf(x_chosen | prior_Se_Sp_dirichlet_A[t, c][1:(m_c + 1)],
                                                                                      use_probit_link);
                      } else if (Se_Sp_prior_type == 2) {
                           vector[m_c] log_F_of_x_chosen;
                           vector[m_c] log_S_of_x_chosen;
                           if (use_probit_link == 1) {
                                for (j in 1:m_c) {
                                     log_F_of_x_chosen[j] = nico_std_normal_lcdf(x_chosen[j] |);
                                     log_S_of_x_chosen[j] = nico_std_normal_lcdf(-x_chosen[j] |);
                                }
                                target += -0.5 * dot_self(x_chosen);
                           } else {
                                log_F_of_x_chosen = nico_log_inv_logit(x_chosen);
                                log_S_of_x_chosen = nico_log_inv_logit(-x_chosen);
                                target += sum(log_F_of_x_chosen + log_S_of_x_chosen);
                           }
                           target += dot_product(prior_beta_of_this_class[, 1] - 1.0, log_F_of_x_chosen) +
                                     dot_product(prior_beta_of_this_class[, 2] - 1.0, log_S_of_x_chosen);
                      } else {
                           target += -0.5 * dot_self((x_chosen - prior_link_mean_SD_of_this_class[, 1]) ./
                                                     prior_link_mean_SD_of_this_class[, 2]);
                      }

                 } else {

                      dirichlet_phi[c][t, 1:n_cat[t]] ~ dirichlet(prior_dirichlet_phi[c][t, 1:n_cat[t]]); // ID prior

                 }
                 ////
                 //// ---- Induced-dirichlet between study ** model ** (NOT a prior model here but part of the actual
                 //// ---- likelihood since random-effect cutpoints!):
                 ////
                 vector[n_cat[t] + 1] cumulative_alpha = append_row(0.0, cumulative_sum(alpha_vec));
                 ////
                 for (s in 1:n_studies) {
                   if (indicator_index_test_in_study[s, t] == 1 && n_reported_cutpoints[t, s] > 0) {
                         //// (the reported cutpoints only: the alpha of each segment between them is the sum of
                         ////  alpha_vec over its categories, the same distribution with the other cutpoints integrated out)
                         int p_1 = first_C_of_each_study[t, s];
                         int p_2 = p_1 + n_reported_cutpoints[t, s] - 1;
                         int q_1 = first_segment_of_each_study[t, s];
                         int q_2 = q_1 + n_reported_cutpoints[t, s];
                         ////
                         vector[n_reported_cutpoints[t, s]] C_shifted = C_vec[c][p_1:p_2] - anchor_ct;
                         vector[n_reported_cutpoints[t, s] + 1] alpha_of_each_segment =
                               cumulative_alpha[upper_index_of_each_segment[q_1:q_2]] -
                               cumulative_alpha[lower_index_of_each_segment[q_1:q_2]];
                         ////
                         //// (the category probabilities of C_shifted on the log scale)
                         target += induced_dirichlet_given_C_on_the_log_scale_lupdf(C_shifted | alpha_of_each_segment,
                                                                                    use_probit_link);
                   }
                 }
              }
          }
          ////
          //// ---- Likelihood / Observational Model:
          ////
          target += nico_normal_lupdf(to_vector(beta_eta_z) | 0, 1);
          ////
          for (c in 1:2) {
            target += nico_normal_lupdf(to_vector(beta_delta_z_vec[c]) | 0, 1); // part of between-study model, NOT prior
          }
          // ////
          // for (t in 1:n_index_tests) {
          //    for (c in 1:2) {
          //          int study_idx = 0;
          //          for (s in 1:n_studies) {
          //             if (indicator_index_test_in_study[s, t] == 1) {
          //                  study_idx += 1;
          //                  vector[n_thr[t]] C_raw_vec_test_t = get_test_t_study_s_segment_values(
          //                                                      C_raw_vec[c], t, study_idx, n_thr, n_studies_per_test);
          //                  target += raw_C_to_C_log_det_J_lp(C_raw_vec_test_t, softplus);
          //             }
          //          }
          //    }
          // }
          ////
          target += log_det_J_simplex + log_det_J_cutpoints;
          // for (t in 1:n_index_tests) {
          //     for (c in 1:2) {
          //           vector[n_thr[t]] raw_vec_simplex_t = get_test_values(
          //                                                raw_dirichlet_phi_vec[c], start_index, end_index, t);
          //           target += stickbreaking_logistic_simplex_constrain_lp(raw_vec_simplex_t);
          //     }
          // }
          ////
          //// ---- Log-likelihood:
          ////
          for (t in 1:n_index_tests) {
                array[2] matrix[n_studies, n_thr[t]] latent_surv_t = map_latent_surv_to_the_reported_C(
                                                                     C_vec, n_thr[t], Xbeta[t], n_studies,
                                                                     n_obs_cutpoints[t, ], position_of_each_C[t]);
                ////
                target += compute_NMA_log_lik_binomial_fact_lp(
                          latent_surv_t, use_probit_link, n_thr[t], n_studies, 
                          x_2[t, ], n[t, ], N_total[t, ], n_obs_cutpoints[t, ], 
                          indicator_index_test_in_study[, t],
                          K_fold_CV_indicator);
          }
}


generated quantities {
    real simd_lanes = bmvp_simd_lanes();
          ////
          //// ---- Compute between-study variance-covariance matrices:
          ////
          corr_matrix[2] beta_Omega = multiply_lower_tri_self_transpose(beta_L_Omega);
          matrix[2, 2] beta_Sigma = multiply_lower_tri_self_transpose(beta_L_Sigma);
          ////
          //// ---- SD's for each category probability in a Dirichlet is √(α_k(α_0-α_k)/(α_0^2(α_0+1))) - where α_0 is the sum of all alphas:
          ////
          array[2] matrix[n_index_tests, n_cat_max] dir_cat_SDs_sigma;
          for (t in 1:n_index_tests) {
              for (c in 1:2) {
                  real alpha_0 = sum(alpha[c][t, 1:n_cat[t]]);
                  dir_cat_SDs_sigma[c][t, 1:n_cat[t]] = sqrt((alpha[c][t, 1:n_cat[t]] .* (alpha_0 - alpha[c][t, 1:n_cat[t]]) ) /
                                                                  (square(alpha_0) * (alpha_0 + 1.0)));
              }
          }
          ////
          //// ---- Calculate summary cutpoints:
          ////
          array[2] matrix[n_index_tests, n_thr_max] C_mu;
          for (t in 1:n_index_tests) {
              for (c in 1:2) {
                  //// (the shapes of the Beta of each cutpoint from alpha itself: sum(alpha) = kappa + 0.01 * n_cat)
                  real alpha_0 = sum(alpha[c][t, 1:n_cat[t]]);
                  vector[n_thr[t]] P = cumulative_sum(to_vector(alpha[c][t, 1:n_thr[t]])) / alpha_0;
                  vector[n_thr[t]] P_upper = reverse(cumulative_sum(reverse(to_vector(alpha[c][t, 2:n_cat[t]]))))
                                             / alpha_0;
                  for (k in 1:n_thr[t]) {
                      //// (anchored at the baseline case of test t at the prior means)
                      C_mu[c][t, k] = ((c == 1) ? dot_product(baseline_case_nd[t][1:n_covariates_nd[t]],
                                                              to_vector(prior_beta_mu_mean[t][1, 1:n_covariates_nd[t]])) :
                                                  dot_product(baseline_case_d[t][1:n_covariates_d[t]],
                                                              to_vector(prior_beta_mu_mean[t][2, 1:n_covariates_d[t]]))) +
                                      dirichlet_cutpoint_median_and_log_J(P[k], P_upper[k], alpha_0, use_probit_link)[1];
                  }
              }
          }
          ////
          //// ---- Calculate summary accuracy for each test - "baseline" covariate values:
          ////
          array[n_index_tests] real Xbeta_baseline_nd;
          array[n_index_tests] real Xbeta_baseline_d;
          ////
          for (t in 1:n_index_tests) {
              Xbeta_baseline_nd[t] = dot_product(baseline_case_nd[t][1:n_covariates_nd[t]], to_vector(beta_mu[t][1, 1:n_covariates_nd[t]]));
              Xbeta_baseline_d[t]  = dot_product(baseline_case_d[t][1:n_covariates_d[t]], to_vector(beta_mu[t][2, 1:n_covariates_d[t]]));
          }
          ////
          //// ---- Calculate baseline Se/Sp for each test:
          ////
          array[n_index_tests] vector[n_thr_max] Fp_baseline;
          array[n_index_tests] vector[n_thr_max] Sp_baseline;
          array[n_index_tests] vector[n_thr_max] Se_baseline;
          ////
          for (t in 1:n_index_tests) {
              //// ---- Initialize with -1 for unused thresholds
              Fp_baseline[t] = rep_vector(-1.0, n_thr_max);
              Sp_baseline[t] = rep_vector(-1.0, n_thr_max);
              Se_baseline[t] = rep_vector(-1.0, n_thr_max);
              //// ---- Calculate for actual thresholds
              for (k in 1:n_thr[t]) {
                  Fp_baseline[t][k] = (use_probit_link == 1) ?
                                      safe_Phi(-(C_mu[1][t, k] - Xbeta_baseline_nd[t])) : 
                                      nico_inv_logit(-(C_mu[1][t, k] - Xbeta_baseline_nd[t]));
                  Sp_baseline[t][k] = 1.0 - Fp_baseline[t][k];
                  Se_baseline[t][k] = (use_probit_link == 1) ?
                                      safe_Phi(-(C_mu[2][t, k] - Xbeta_baseline_d[t])) : 
                                      nico_inv_logit(-(C_mu[2][t, k] - Xbeta_baseline_d[t]));
              }
          }
          ////
          //// ---- Calculate predictive accuracy:
          ////
          array[2] matrix[n_index_tests, n_thr_max] C_pred;
          array[2] matrix[n_index_tests, n_thr_max] estimated_SD_C;
          ////
          for (t in 1:n_index_tests) {
              for (c in 1:2) {
                for (k in 1:n_thr[t]) {
                    real sigma_C_k;
                    real SD_prob_scale = dir_cat_SDs_sigma[c][t, k];
                    if (use_probit_link == 1) {
                        real mean_C_cutpoint_scale = C_mu[c][t, k];
                        sigma_C_k = SD_approx_ID_ord_prob_to_C_probit(mean_C_cutpoint_scale, SD_prob_scale);
                    } else {
                        real mean_prob_scale = dirichlet_phi[c][t, k];
                        sigma_C_k = SD_approx_ID_ord_prob_to_C_logit(mean_prob_scale, SD_prob_scale);
                    }
                    estimated_SD_C[c][t, k] = sigma_C_k;
                    if (!is_nan(sigma_C_k)) {
                       C_pred[c][t, k] = C_mu[c][t, k] + nico_normal_rng(0, sigma_C_k);
                    }
                }
              }
          }
          ////
          //// ---- Calculate predictive accuracy for each test (NMA structure):
          ////
          array[n_index_tests] vector[n_thr_max] Fp_baseline_pred;
          array[n_index_tests] vector[n_thr_max] Sp_baseline_pred;
          array[n_index_tests] vector[n_thr_max] Se_baseline_pred;
          //// ---- Draw shared study-level effects
          vector[2] beta_eta_pred = multi_normal_cholesky_rng(rep_vector(0.0, 2), beta_L_Sigma);
          ////
          for (t in 1:n_index_tests) {
              //// ---- Initialize with -1 for unused thresholds
              Fp_baseline_pred[t] = rep_vector(-1.0, n_thr_max);
              Sp_baseline_pred[t] = rep_vector(-1.0, n_thr_max);
              Se_baseline_pred[t] = rep_vector(-1.0, n_thr_max);
              //// ---- Draw test-specific deviations
              real beta_delta_pred_nd = nico_normal_rng(0.0, beta_tau[t, 1]);
              real beta_delta_pred_d  = nico_normal_rng(0.0, beta_tau[t, 2]);
              //// ---- Combine to get predictive values
              real Xbeta_baseline_pred_nd = Xbeta_baseline_nd[t] + beta_eta_pred[1] + beta_delta_pred_nd;
              real Xbeta_baseline_pred_d  = Xbeta_baseline_d[t]  + beta_eta_pred[2] + beta_delta_pred_d;
              //// ---- Calculate predictive Se/Sp using predictive cutpoints
              for (k in 1:n_thr[t]) {
                  Fp_baseline_pred[t][k] = (use_probit_link == 1) ?
                                           safe_Phi(-(C_pred[1][t, k] - Xbeta_baseline_pred_nd)) :
                                           nico_inv_logit(-(C_pred[1][t, k] - Xbeta_baseline_pred_nd));
                  Sp_baseline_pred[t][k] = 1.0 - Fp_baseline_pred[t][k];
                  Se_baseline_pred[t][k] = (use_probit_link == 1) ?
                                           safe_Phi(-(C_pred[2][t, k] - Xbeta_baseline_pred_d)) :
                                           nico_inv_logit(-(C_pred[2][t, k] - Xbeta_baseline_pred_d));
              }
          }
          ////
          //// ---- Log-lik + study-specific accuracy computation (FLATTENED):
          ////
          vector[n_total_study_thresh] sp_flat = rep_vector(-1.0, n_total_study_thresh); // global
          vector[n_total_study_thresh] se_flat = rep_vector(-1.0, n_total_study_thresh); // global
          ////
          array[n_index_tests] vector[n_studies] deviance_nd;
          array[n_index_tests] vector[n_studies] deviance_d;
          array[n_index_tests] vector[n_studies] deviance;
          ////
          //// ---- Initialize arrays:
          ////
          for (t in 1:n_index_tests) {
              deviance_nd[t] = rep_vector(0.0, n_studies);
              deviance_d[t]  = rep_vector(0.0, n_studies);
              deviance[t]    = rep_vector(0.0, n_studies);
          }
          ////
          //// ---- Compute accuracy measures and log-likelihood for each test
          ////
          vector[n_studies] log_lik_study = rep_vector(0.0, n_studies); 
          if (log_lik_indicator == 1) {
               int flat_idx = 0;
               for (t in 1:n_index_tests) {
                    array[2] matrix[n_studies, n_thr[t]] latent_surv_t = map_latent_surv_to_the_reported_C(
                                                                         C_vec, n_thr[t], Xbeta[t], n_studies,
                                                                         n_obs_cutpoints[t, ], position_of_each_C[t]);
                    ////
                    array[n_studies] int dummy_CV_indicator;
                    for (s in 1:n_studies) {
                        dummy_CV_indicator[s] = 1;
                    }
                    array[3, 2] matrix[n_studies, n_thr[t]] outs = compute_NMA_log_lik_binomial_fact_data(
                                                                   latent_surv_t, use_probit_link, n_thr[t], n_studies,
                                                                   x_2[t, ], n[t, ], N_total[t, ], n_obs_cutpoints[t, ],
                                                                   indicator_index_test_in_study[, t],
                                                                   dummy_CV_indicator);
                    ////
                    //// ---- Sum log-lik across thresholds and disease status within each study
                    ////
                    for (s in 1:n_studies) {
                      if (indicator_index_test_in_study[s, t] == 1) {
                        // Sum across all thresholds for this study and test
                        for (k in 1:n_obs_cutpoints[t, s]) {
                          // Both disease states
                          log_lik_study[s] += outs[1][1][s, k];  // Non-diseased
                          log_lik_study[s] += outs[1][2][s, k];  // Diseased
                        }
                      }
                    }
                    ////
                    //// ---- Extract results:
                    ////
                    array[2] matrix[n_studies, n_thr[t]] cond_prob = outs[2];
                    array[2] matrix[n_studies, n_thr[t]] surv_prob = outs[3];
                    ////
                    for (s in 1:n_studies) {
                         if (indicator_index_test_in_study[s, t] == 1) {
                              for (k in 1:n_thr[t]) {
                                  flat_idx += 1;
                                  ////
                                  sp_flat[flat_idx] = 1.0 - surv_prob[1][s, k];
                                  se_flat[flat_idx] = surv_prob[2][s, k];
                              }
                        }
                    }
                    ////
                    //// ---- Model fit (deviance):
                    ////
                    if (n_thr[t] <= n_thr_max) {  // Safety check
                        array[4] matrix[n_studies, n_thr[t]] outs_model_fit = compute_deviance(
                                                                              cond_prob, n_thr[t], n_studies,
                                                                              x_2[t, ], n[t, ], n_obs_cutpoints[t, ]);
                        ////
                        matrix[n_studies, n_thr[t]] x_hat_nd = outs_model_fit[1];
                        matrix[n_studies, n_thr[t]] dev_nd   = outs_model_fit[2];
                        matrix[n_studies, n_thr[t]] x_hat_d  = outs_model_fit[3];
                        matrix[n_studies, n_thr[t]] dev_d    = outs_model_fit[4];
                        ////
                        for (s in 1:n_studies) {
                            if (indicator_index_test_in_study[s, t] == 1) {
                                for (k in 1:n_obs_cutpoints[t, s]) {
                                    deviance_nd[t][s] += dev_nd[s, k];
                                    deviance_d[t][s]  += dev_d[s, k];
                                }
                                deviance[t][s] = deviance_nd[t][s] + deviance_d[t][s];  
                            }
                        }
                    }
              }
          }
          ////
          //// ---- Between-study heterogeneity metrics for NMA: --------------------------------------------------------
          ////
          //// Total variance for each test (Nyaga et al. formulation)
          array[n_index_tests] vector[2] total_SD_beta;
          ////
          for (t in 1:n_index_tests) {
            for (c in 1:2) {
              total_SD_beta[t][c] = sqrt(square(beta_sigma[c]) + square(beta_tau[t, c]));
            }
          }
          ////
          //// Proportion of variance explained by test-specific component
          array[n_index_tests] vector[2] prop_test_SD_beta;
          ////
          for (t in 1:n_index_tests) {
              prop_test_SD_beta[t][1] = beta_tau[t, 1] / total_SD_beta[t][1];
              prop_test_SD_beta[t][2] = beta_tau[t, 2] / total_SD_beta[t][2];
          }
          array[n_index_tests] vector[2] total_SD_inc_C;
          // for (t in 1:n_index_tests) {
          //   for (c in 1:2) {
          //      real median_C_SD = median(estimated_SD_C[c][t, 1:n_thr[t]]);
          //      total_SD_inc_C[t][c] = sqrt(square(total_SD_beta[t][c]) + square(median_C_SD));
          //   }
          // }
          for (t in 1:n_index_tests) {
              for (c in 1:2) {
                    //// Create filtered vector without NaNs
                    int n_valid = 0;
                    vector[n_thr[t]] filtered_SD_C;
                    ////
                    //// Count valid (non-NaN) values
                    for (k in 1:n_thr[t]) {
                      if (!is_nan(estimated_SD_C[c][t, k])) {
                        n_valid += 1;
                      }
                    }
                    //// Fill filtered vector with valid values
                    if (n_valid > 0) {
                      vector[n_valid] valid_SD_C;
                      int idx = 1;
                      for (k in 1:n_thr[t]) {
                        if (!is_nan(estimated_SD_C[c][t, k])) {
                          valid_SD_C[idx] = estimated_SD_C[c][t, k];
                          idx += 1;
                        }
                      }
                      real median_C_SD = median(valid_SD_C);
                      total_SD_inc_C[t][c] = sqrt(square(total_SD_beta[t][c]) + square(median_C_SD));
                    } else {
                      //// Handle case where all values are NaN
                      total_SD_inc_C[t][c] = total_SD_beta[t][c]; // or set to NaN or some default
                    }
              }
          }
          ////
          matrix[n_index_tests, n_index_tests] rho12;
          array[2] matrix[n_index_tests, n_index_tests] rho;
          {
             array[3, 2] matrix[n_index_tests, n_index_tests] outs = compute_Nyaga_NMA_summaries(
                                                                     n_index_tests, beta_tau, beta_Sigma, beta_Omega);
             rho12 = outs[3, 1];
             rho = outs[2, ];
          }
          ////
          //// ---- AUC: -------------------------------------------------------------------------------------------------
          ////
          vector[n_index_tests] AUC;
          ////
          for (t in 1:n_index_tests) {
            real missing_value_marker = -1.0;
            AUC[t] = compute_AUC(
                     Se_baseline[t], Sp_baseline[t], n_thr[t], missing_value_marker);
          }
          ////
          //// ---- Predictive AUC (accounting for uncertainty) ----
          ////
          vector[n_index_tests] AUC_pred;
          ////
          for (t in 1:n_index_tests) {
            real missing_value_marker = -1.0;
            AUC_pred[t] = compute_AUC(
                          Se_baseline_pred[t], Sp_baseline_pred[t], n_thr[t], missing_value_marker);
          }
          ////
          //// ---- Pairwise AUC differences ----
          ////
          //// ---- Flatten these too to avoid waste
          ////
          vector[n_test_pairs] AUC_diff;
          {
            array[n_test_pairs] int AUC_test1_idx;
            array[n_test_pairs] int AUC_test2_idx;
            ////
            int pair_idx = 1;
            for (t1 in 1:(n_index_tests-1)) {
                for (t2 in (t1+1):n_index_tests) {
                    AUC_test1_idx[pair_idx] = t1;
                    AUC_test2_idx[pair_idx] = t2;
                    AUC_diff[pair_idx] = AUC[t1] - AUC[t2];
                    pair_idx += 1;
                }
            }
          }

}




