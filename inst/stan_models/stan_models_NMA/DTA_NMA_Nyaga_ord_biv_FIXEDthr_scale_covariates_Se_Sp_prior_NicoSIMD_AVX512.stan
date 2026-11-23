// NicoSIMD_AVX512 version of DTA_NMA_Nyaga_ord_biv_FIXEDthr_scale_covariates_Se_Sp_prior.stan written by NicoStan (source model md5 f86d5ca48cf982ef3664a195445cbb65; NicoSIMD declarations md5 e66ff8ff811e3e63c41449d24ec30a8b; writer implementation md5 6bb75965331afdf55944ee465bfac0dc)
// NicoSIMD functions used: exp, log, log1m, log1p_exp, log1m_exp, inv_logit, log_inv_logit, Phi, inv_Phi, tanh, logit, log1m_inv_logit, normal_rng, normal, lgamma, beta, dirichlet, lkj_corr_cholesky, log_diff_exp, std_normal_log_qf, std_normal_lcdf, log_sum_exp
//// DTA_NMA_Nyaga_ord_biv_FIXEDthr_scale_covariates_Se_Sp_prior.stan
//// DTA_NMA_Nyaga_ord_biv_FIXEDthr_Se_Sp_prior.stan (unchanged otherwise) with covariate-dependent scales: the
//// probability of each cutpoint is Phi((C_{t,k}^[d] - beta_{s,t}^[d]) / sigma_{s,t}^[d]) (or inv_logit), with
//// sigma_{s,t}^[d] = exp(Z_{s,t}^[d] gamma_t^[d]) and Z = X without its intercept column (first column), so the
//// reference category keeps scale 1 (what keeps the scales identified with fixed cutpoints). gamma_log_scale is
//// test- and class-specific, normal(0, prior_gamma_SD) (prior_gamma_SD[t][c, k] is the SD of the k-th covariate's
//// gamma, k = 2, ..., n_covariates; column 1 unused). sigma enters the likelihood, log_lik_study, the Se / Sp of
//// the baseline case (generated quantities) and the Se / Sp prior at the baseline case (use_Se_Sp_prior = 1).
//// With gamma_log_scale = 0 the log density is that of DTA_NMA_Nyaga_ord_biv_FIXEDthr_Se_Sp_prior.stan.
////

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
        #include "Stan_fns_NMA_bivariate_NicoSIMD_AVX.stan"
        #include "Stan_fns_Jacobian_NicoSIMD_AVX.stan"

        //// ---- Exact normalized Set-0 marginal log-density at chosen cutoffs via 24-node Laplace-centered Gauss-Hermite:
        real log_Set0_marginal_at_chosen_cutoffs(vector x_chosen,
                                                 vector alpha_of_the_segments,
                                                 real v0,
                                                 int use_probit_link) {
              int m = num_elements(x_chosen);
              if (m == 0) return 0.0;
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
          array[n_studies, n_index_tests] int<lower=0, upper=1> indicator_index_test_in_study;   // Binary indicator if test t is in study s
          ////
          //// ---- Data:
          ////
          array[n_index_tests, 2, n_studies, n_thr_max + 1] int x;
          array[n_index_tests, 2, n_studies, n_thr_max + 1] int cutpoint_index;
          // ////
          // //// ---- Covariates (w/ missing cts):
          // ////
          // array[n_index_tests] int n_missing_cov_nd;  // number of missing values per test
          // array[n_index_tests] int n_missing_cov_d;   // number of missing values per test
          // array[n_index_tests, n_studies] int<lower=0, upper=1> has_missing_nd;  // whether a study has ANY missing values
          // array[n_index_tests, n_studies] int<lower=0, upper=1> has_missing_d;   // whether a study has ANY missing values
          // array[n_index_tests, n_studies, max(n_covariates_nd)] int<lower=0, upper=1> is_missing_nd; // which SPECIFIC covariates are missing
          // array[n_index_tests, n_studies, max(n_covariates_d)]  int<lower=0, upper=1> is_missing_d;  // which SPECIFIC covariates are missing
          // int n_covariates_missing_nd;  // total missing values across all tests
          // int n_covariates_missing_d;   // total missing values across all tests
          ////
          array[n_index_tests] int n_covariates_nd; // total INCLUDING ones w/ missing
          array[n_index_tests] int n_covariates_d;  // total INCLUDING ones w/ missing
          array[n_index_tests] matrix[n_studies, max(n_covariates_nd)] X_nd; // "observed" with 999's for missing
          array[n_index_tests] matrix[n_studies, max(n_covariates_d)]  X_d;   // "observed" with 999's for missing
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
          //// ---- Priors for gamma (the coefficients of the log-scales; column k for the k-th covariate, k >= 2):
          ////
          array[n_index_tests] matrix<lower=0.0>[2, max(max(n_covariates_nd), max(n_covariates_d))] prior_gamma_SD;
          ////
          //// Priors (and possible restrictions) for between-study correlations:
          ////
          real<lower=-1.0, upper=+1.0> beta_corr_lb;
          real<lower=beta_corr_lb, upper=+1.0>  beta_corr_ub;
          real<lower=0.0>  prior_beta_corr_LKJ;
          ////
          //// ---- Induced-Dirichlet priors:
          ////
          array[2] matrix<lower=0.0>[n_index_tests, n_thr_max + 1] prior_dirichlet_alpha;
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
          int n_covariates_max = max(max(n_covariates_nd), max(n_covariates_d));
          //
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
          int n_tests = n_index_tests;
          ////
          //// ---- Calculate indices:
          ////
          array[n_tests] int start_index = calculate_start_indices(n_thr, n_tests);
          array[n_tests] int end_index   = calculate_end_indices(n_thr, n_tests, start_index);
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
          //// ---- Every reported cutpoint of each study with the test (and counted in the cross-validation) has its
          ////      index:
          ////
          for (t in 1:n_index_tests) {
                for (c in 1:2) {
                      for (s in 1:n_studies) {
                            if ((indicator_index_test_in_study[s, t] == 1) &&
                                (K_fold_CV_indicator[s] == 1)) {
                                  for (cut_i in 1:n_obs_cutpoints[t, s]) {
                                        if (cutpoint_index[t, c, s, cut_i + 1] < 1) {
                                              reject("a reported cutpoint without its index: test ",
                                                     t, ", class ", c, ", study ", s,
                                                     ", reported cutpoint ", cut_i);
                                        }
                                  }
                            }
                      }
                }
          }
          ////
          //// ---- Sums of prior_dirichlet_alpha over the segments between chosen cutoffs, per test:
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
                         alpha_of_the_segments[t, c][j] = sum(prior_dirichlet_alpha[c][t, (k_previous + 1):k]);
                         k_previous = k;
                    }
                    alpha_of_the_segments[t, c][n_chosen_cutoffs[t, c] + 1] =
                         sum(prior_dirichlet_alpha[c][t, (k_previous + 1):(n_thr[t] + 1)]);
              }
          }
}


parameters {
          matrix[2, n_studies] beta_eta_z;
          array[2] vector[n_total_obs] beta_delta_z_vec; //// Standard normal RVs for test-specific effects
          ////
          array[n_index_tests] matrix[2, n_covariates_max] beta_mu; 
          ////
          // array[2] vector<lower=-7.5, upper=2.5>[n_total_C_per_class_if_fixed] C_raw_vec;  //// RAW LOG-DIFFS - Global cutpoints for each test (staggered array/matrix using "n_thr[t]" to index correctly)
          array[2] vector<lower=C_raw_lower, upper=C_raw_upper>[n_total_C_per_class_if_fixed] C_raw_vec;  //// RAW LOG-DIFFS - Global cutpoints for each test (staggered array/matrix using "n_thr[t]" to index correctly)
          ////
          //// ---- "NMA" params:
          ////
          vector<lower=0.0>[2] beta_sigma;  //// Var component - Between-study SD (Nyaga's σ)
          ////
          matrix<lower=0.0>[n_index_tests, 2] beta_tau_raw;
          ////
          real<lower=beta_corr_lb, upper=beta_corr_ub> beta_corr;  //// between-study corr (possibly restricted)
          ////
          //// ---- Coefficients of the log-scales (X without its intercept column; declared last, so that the
          ////      other parameters keep their places):
          ////
          array[n_index_tests] matrix[2, n_covariates_max - 1] gamma_log_scale;
          // ////
          // //// ---- For missing covariates:
          // ////
          // vector[n_covariates_missing_nd] missing_cts_cov_vals_nd;
          // vector[n_covariates_missing_d]  missing_cts_cov_vals_d;
          // ////
          // vector[n_covariates_max] mu_cov_pop;
          // vector<lower=0>[n_covariates_max] sigma_cov_pop;
}


transformed parameters {
          // array[n_index_tests] matrix[n_studies, max(n_covariates_nd)] X_nd_complete;  // complete
          // array[n_index_tests] matrix[n_studies, max(n_covariates_d)]  X_d_complete;   // complete
          // for (t in 1:n_index_tests) {
          //   X_nd_complete[t] = X_nd[t]; // Initialize with observed
          //   X_d_complete[t]  = X_d[t];   // Initialize with observed
          // }
          // //// ---- Fill in missing cts covariate values:
          // {
          //   int pos_nd = 1;
          //   int pos_d = 1;
          //   for (t in 1:n_index_tests) {
          //     for (s in 1:n_studies) {
          //         if (has_missing_nd[t, s] == 1) {s
          //           for (cov in 1:n_covariates_nd[t]) {
          //             if (is_missing_nd[t, s, cov] == 1) {
          //               X_nd_complete[t][s, cov] = missing_cts_cov_vals_nd[pos_nd];
          //               pos_nd += 1;
          //             }
          //           }
          //         }
          //         if (has_missing_d[t, s] == 1) {
          //           for (cov in 1:n_covariates_d[t]) {
          //             if (is_missing_d[t, s, cov] == 1) {
          //               X_d_complete[t][s, cov] = missing_cts_cov_vals_d[pos_d];
          //               pos_d += 1;
          //             }
          //           }
          //         }
          //     }
          //   }
          // }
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
          //// ---- Construct (global) cutpoints:
          ////
          array[2] vector[n_total_C_per_class_if_fixed] C_vec;  //// Global cutpoints for each test ("staggered" array/matrix using "n_thr[t]" to index correctly)
          ////
          for (t in 1:n_index_tests) {
              for (c in 1:2) {
                    int n_thr_t = n_thr[t];
                    vector[n_thr_t] C_raw_vec_test_t = get_test_values(C_raw_vec[c], start_index, end_index, t);
                    vector[n_thr_t] C_vec_test_t = construct_C(C_raw_vec_test_t, softplus);
                    C_vec[c] = update_test_values(C_vec[c], C_vec_test_t, start_index, end_index, t);
              }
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
          ////
          //// ---- Scales: sigma = exp(Z * gamma), Z = X without its intercept column (one product per test and
          ////      class, every study at once; the studies without test t have X = 0, hence scale 1, unused):
          ////
          array[n_index_tests] matrix[n_studies, 2] Xscale;
          for (t in 1:n_index_tests) {
              Xscale[t][, 1] = nico_exp(X_nd[t][, 2:n_covariates_nd[t]] *
                                   to_vector(gamma_log_scale[t][1, 1:(n_covariates_nd[t] - 1)]));
              Xscale[t][, 2] = nico_exp(X_d[t][, 2:n_covariates_d[t]] *
                                   to_vector(gamma_log_scale[t][2, 1:(n_covariates_d[t] - 1)]));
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
        //// ---- gamma ~ normal(0, prior_gamma_SD) (the SD of covariate k + 1 for the k-th gamma):
        ////
        for (t in 1:n_index_tests) {
            gamma_log_scale[t][1, 1:(n_covariates_nd[t] - 1)] ~ normal(0.0,
                                                                prior_gamma_SD[t][1, 2:n_covariates_nd[t]]);
            gamma_log_scale[t][2, 1:(n_covariates_d[t] - 1)]  ~ normal(0.0,
                                                                prior_gamma_SD[t][2, 2:n_covariates_d[t]]);
        }
        ////
        to_vector(beta_tau_raw) ~ nico_normal(0.0, to_vector(prior_beta_tau_SD));  //// delta_{s, i, t} ~ normal(0, tau_{i, t}):
        beta_L_Omega ~ nico_lkj_corr_cholesky(prior_beta_corr_LKJ);
        ////
        for (c in 1:2) {
            beta_sigma[c] ~ nico_normal(0.0, prior_beta_sigma_SD[c]);
        }
        ////
        //// ---- Induced-dirichlet ** Prior ** model:
        ////
        ////
        //// ---- Anchor of the cutpoints: the prior mean of the intercept (prior intercepts as anchor point):
        ////
        array[n_index_tests, 2] real C_anchor;
        for (t in 1:n_index_tests) {
            //// (the baseline case of test t at the prior means, under every prior set)
            C_anchor[t, 1] = dot_product(baseline_case_nd[t][1:n_covariates_nd[t]],
                                         to_vector(prior_beta_mu_mean[t][1, 1:n_covariates_nd[t]]));
            C_anchor[t, 2] = dot_product(baseline_case_d[t][1:n_covariates_d[t]],
                                         to_vector(prior_beta_mu_mean[t][2, 1:n_covariates_d[t]]));
        }
        for (c in 1:2) {
            for (t in 1:n_index_tests) {
                  int n_thr_t = n_thr[t];
                  int n_cat_t = n_thr_t + 1;
                  vector[n_thr_t] C_vec_t = get_test_values(
                                            C_vec[c], start_index, end_index, t);
                  vector[n_thr_t] C_shifted = C_vec_t - C_anchor[t, c];
                  //// (induced Dirichlet of C_shifted = C - C_anchor, on the log scale)
                  target += induced_dirichlet_given_C_on_the_log_scale_lupdf(
                            C_shifted | to_vector(prior_dirichlet_alpha[c][t, 1:n_cat_t]), use_probit_link)
                            - (nico_lgamma(sum(prior_dirichlet_alpha[c][t, 1:n_cat_t])) -
                               sum(lgamma(prior_dirichlet_alpha[c][t, 1:n_cat_t])));
                  if (use_Se_Sp_prior == 1 && n_chosen_cutoffs[t, c] > 0) {
                       matrix[n_chosen_cutoffs[t, c], 2] prior_link_mean_SD_of_this_class =
                            prior_Se_Sp_link_mean_SD[t, c][1:n_chosen_cutoffs[t, c], ];
                       matrix[n_chosen_cutoffs[t, c], 2] prior_beta_of_this_class =
                            prior_Se_Sp_beta[t, c][1:n_chosen_cutoffs[t, c], ];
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
                       real v0 = (c == 1) ?
                            dot_self(baseline_case_nd[t][1:n_covariates_nd[t]] .*
                                     to_vector(prior_beta_mu_SD[t][1, 1:n_covariates_nd[t]])) :
                            dot_self(baseline_case_d[t][1:n_covariates_d[t]] .*
                                     to_vector(prior_beta_mu_SD[t][2, 1:n_covariates_d[t]]));
                       //// (the scale of the baseline case: the Se / Sp prior is on the baseline case's Se / Sp)
                       real log_Xscale_baseline = (c == 1) ?
                            dot_product(baseline_case_nd[t][2:n_covariates_nd[t]],
                                        to_vector(gamma_log_scale[t][1, 1:(n_covariates_nd[t] - 1)])) :
                            dot_product(baseline_case_d[t][2:n_covariates_d[t]],
                                        to_vector(gamma_log_scale[t][2, 1:(n_covariates_d[t] - 1)]));
                       real Xscale_baseline = nico_exp(log_Xscale_baseline);
                       vector[n_chosen_cutoffs[t, c]] x_chosen =
                            C_vec_t[chosen_cutoffs[t, c, 1:n_chosen_cutoffs[t, c]]] - Xbeta_baseline;
                       vector[n_chosen_cutoffs[t, c]] z_chosen = x_chosen / Xscale_baseline;
                       target += - log_Set0_marginal_at_chosen_cutoffs(
                                   x_chosen,
                                   alpha_of_the_segments[t, c][1:(n_chosen_cutoffs[t, c] + 1)],
                                   v0,
                                   use_probit_link)
                                 - n_chosen_cutoffs[t, c] * log_Xscale_baseline
                                 + Se_Sp_prior_at_chosen_cutoffs_lupdf(
                                   z_chosen | Se_Sp_prior_type,
                                   prior_Se_Sp_dirichlet_A[t, c][1:(n_chosen_cutoffs[t, c] + 1)],
                                   prior_beta_of_this_class,
                                   prior_link_mean_SD_of_this_class,
                                   use_probit_link);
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
        ////
        for (t in 1:n_index_tests) {
          for (c in 1:2) {
               int n_thr_t = n_thr[t];
               vector[n_thr_t] C_raw_vec_test_t = get_test_values(C_raw_vec[c], start_index, end_index, t);
               target += raw_C_to_C_log_det_J_lp(C_raw_vec_test_t, softplus);
          }
        }
        ////
        //// ---- Log-likelihood:
        ////
        {
              for (t in 1:n_index_tests) {
                    ////
                    array[2] vector[n_thr[t]] C_vec_t;
                    for (c in 1:2) {
                        vector[n_thr[t]] C_vec_t_given_c = get_test_values(
                                                           C_vec[c], start_index, end_index, t);
                        C_vec_t[c] = C_vec_t_given_c;
                    }
                    ////
                    // array[2] matrix[n_studies, n_thr[t]] latent_surv_t = map_latent_surv_to_fixed_hetero_C(
                    //                                                      C_vec_t, Xbeta[t], n_studies,
                    //                                                      n_obs_cutpoints[t, ], cutpoint_index[t, ]);
                    //// (with the scales: -(C - location) / scale)
                    array[2] matrix[n_studies, n_thr[t]] latent_surv_t = map_latent_surv_to_fixed_hetero_C(
                                                                         C_vec_t, Xbeta[t], Xscale[t], n_studies,
                                                                         n_obs_cutpoints[t, ], cutpoint_index[t, ]);
                    ////
                    target += compute_NMA_log_lik_binomial_fact_lp(
                              latent_surv_t, use_probit_link, n_thr[t], n_studies,
                              x_2[t, ], n[t, ], N_total[t, ], n_obs_cutpoints[t, ], 
                              indicator_index_test_in_study[, t], 
                              K_fold_CV_indicator); 
              }
        }
}

 
generated quantities {
    real simd_lanes = bmvp_simd_lanes();
          array[2] matrix[n_index_tests, n_thr_max] C_array;
          for (c in 1:2) {
            // array[n_index_tests] matrix[n_studies, n_thr_max] Ind_Dir_anchor; 
            for (t in 1:n_index_tests) {
                  int n_thr_t = n_thr[t]; 
                  vector[n_thr_t] C_vec_t = get_test_values(
                                            C_vec[c], start_index, end_index, t);
                  C_array[c][t, 1:n_thr_t] = to_row_vector(C_vec_t);
            }
          }
          ////
          //// ---- Compute between-study variance-covariance matrices:
          ////
          corr_matrix[2] beta_Omega      = multiply_lower_tri_self_transpose(beta_L_Omega);
          matrix[2, 2] beta_Sigma = multiply_lower_tri_self_transpose(beta_L_Sigma);
          ////
          //// ---- Calculate summary accuracy for each test - "baseline" covariate values:
          ////
          array[n_index_tests] real Xbeta_baseline_nd;
          array[n_index_tests] real Xbeta_baseline_d;
          ////
          for (t in 1:n_index_tests) {
              Xbeta_baseline_nd[t] = dot_product( baseline_case_nd[t][1:n_covariates_nd[t]],
                                                  to_vector(beta_mu[t][1, 1:n_covariates_nd[t]]));
              Xbeta_baseline_d[t]  = dot_product( baseline_case_d[t][1:n_covariates_d[t]],
                                                  to_vector(beta_mu[t][2, 1:n_covariates_d[t]]));
          }
          ////
          //// ---- The scales of the "baseline" case (Z = the baseline case without its intercept):
          ////
          array[n_index_tests] real Xscale_baseline_nd;
          array[n_index_tests] real Xscale_baseline_d;
          ////
          for (t in 1:n_index_tests) {
              Xscale_baseline_nd[t] = nico_exp(dot_product(baseline_case_nd[t][2:n_covariates_nd[t]],
                                                      to_vector(gamma_log_scale[t][1, 1:(n_covariates_nd[t] - 1)])));
              Xscale_baseline_d[t]  = nico_exp(dot_product(baseline_case_d[t][2:n_covariates_d[t]],
                                                      to_vector(gamma_log_scale[t][2, 1:(n_covariates_d[t] - 1)])));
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
              ////
              //// ---- Calculate for actual thresholds
              vector[n_thr[t]] C_vec_t_nd = get_test_values(C_vec[1], start_index, end_index, t);
              vector[n_thr[t]] C_vec_t_d  = get_test_values(C_vec[2], start_index, end_index, t);
              ////
              for (k in 1:n_thr[t]) {
                  Fp_baseline[t][k] = (use_probit_link == 1) ?
                                      nico_Phi(-(C_vec_t_nd[k] - Xbeta_baseline_nd[t]) / Xscale_baseline_nd[t]) :
                                      nico_inv_logit(-(C_vec_t_nd[k] - Xbeta_baseline_nd[t]) / Xscale_baseline_nd[t]);
                  Sp_baseline[t][k] = 1.0 - Fp_baseline[t][k];
                  Se_baseline[t][k] = (use_probit_link == 1) ?
                                      nico_Phi(-(C_vec_t_d[k] - Xbeta_baseline_d[t]) / Xscale_baseline_d[t]) :
                                      nico_inv_logit(-(C_vec_t_d[k] - Xbeta_baseline_d[t]) / Xscale_baseline_d[t]);
              }
          }
          ////
          //// ---- Calculate predictive accuracy for each test (NMA structure):
          ////
          array[n_index_tests] vector[n_thr_max] Fp_baseline_pred;
          array[n_index_tests] vector[n_thr_max] Sp_baseline_pred;
          array[n_index_tests] vector[n_thr_max] Se_baseline_pred;
          ////
          vector[2] beta_eta_pred      = multi_normal_cholesky_rng(rep_vector(0.0, 2), beta_L_Sigma);
          for (t in 1:n_index_tests) {
              ////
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
              //// ---- Calculate predictive Se/Sp
              vector[n_thr[t]] C_vec_t_nd = get_test_values(C_vec[1], start_index, end_index, t);
              vector[n_thr[t]] C_vec_t_d  = get_test_values(C_vec[2], start_index, end_index, t);
              ////
              for (k in 1:n_thr[t]) { 
                  Fp_baseline_pred[t][k] = (use_probit_link == 1) ?
                                           nico_Phi(-(C_vec_t_nd[k] - Xbeta_baseline_pred_nd) / Xscale_baseline_nd[t]) :
                                           nico_inv_logit(-(C_vec_t_nd[k] - Xbeta_baseline_pred_nd) / Xscale_baseline_nd[t]);
                  Sp_baseline_pred[t][k] = 1.0 - Fp_baseline_pred[t][k];
                  Se_baseline_pred[t][k] = (use_probit_link == 1) ?
                                           nico_Phi(-(C_vec_t_d[k]  - Xbeta_baseline_pred_d) / Xscale_baseline_d[t])   :
                                           nico_inv_logit(-(C_vec_t_d[k]  - Xbeta_baseline_pred_d) / Xscale_baseline_d[t]);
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
                      array[2] vector[n_thr[t]] C_vec_t_dummy;
                      for (c in 1:2) {
                          vector[n_thr[t]] C_vec_t = get_test_values(C_vec[c], start_index, end_index, t);
                          C_vec_t_dummy[c] = C_vec_t;
                      }
                      ////
                      // array[2] matrix[n_studies, n_thr[t]] latent_surv_t = map_latent_surv_to_fixed_hetero_C(
                      //                                                     C_vec_t_dummy, Xbeta[t], n_studies,
                      //                                                     n_obs_cutpoints[t, ], cutpoint_index[t, ]);
                      //// (with the scales: -(C - location) / scale)
                      array[2] matrix[n_studies, n_thr[t]] latent_surv_t = map_latent_surv_to_fixed_hetero_C(
                                                                           C_vec_t_dummy, Xbeta[t], Xscale[t],
                                                                           n_studies, n_obs_cutpoints[t, ],
                                                                           cutpoint_index[t, ]);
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
                          for (k in 1:n_obs_cutpoints[t, s]) {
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
          for (t in 1:n_index_tests) {
            for (c in 1:2) {
               // real median_C_SD = median(estimated_SD_C[c][t, 1:n_thr[t]]);
               total_SD_inc_C[t][c] = total_SD_beta[t][c]; ////  sqrt(square(total_SD_beta[t][c]) + square(median_C_SD));
            }
          }
          ////
          matrix[n_index_tests, n_index_tests] rho12;
          array[2] matrix[n_index_tests, n_index_tests] rho;
          {
             array[3, 2] matrix[n_index_tests, n_index_tests] outs = compute_Nyaga_NMA_summaries(
                                                                     n_index_tests, beta_tau, beta_Sigma, beta_Omega);
             rho12 = outs[3, 1];
             rho   = outs[2, ];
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

