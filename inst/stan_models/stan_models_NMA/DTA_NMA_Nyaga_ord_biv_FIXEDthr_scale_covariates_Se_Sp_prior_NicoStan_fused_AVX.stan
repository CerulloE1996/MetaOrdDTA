//// DTA_NMA_Nyaga_ord_biv_FIXEDthr_scale_covariates_Se_Sp_prior_NicoStan_fused_AVX.stan
//// DTA_NMA_Nyaga_ord_biv_FIXEDthr_Se_Sp_prior_NicoStan_fused_AVX.stan (unchanged otherwise) with covariate-dependent
//// scales, as DTA_NMA_Nyaga_ord_biv_FIXEDthr_scale_covariates_Se_Sp_prior.stan: the latent location of each term is
//// (location - C) / sigma, with sigma_{s,t}^[d] = exp(Z_{s,t}^[d] gamma_t^[d]) and Z = X without its intercept
//// column, so the reference category keeps scale 1. The likelihood stays ONE autodiff node (the scale of each term
//// is indexed as its location). With gamma_log_scale = 0 the log density is that of the file above.
////
//// DTA_NMA_Nyaga_ord_biv_FIXEDthr_NicoStan_fused_AVX.stan
//// The same model as MetaOrdDTA's DTA_NMA_Nyaga_ord_biv_FIXEDthr.stan (unchanged; its replaced lines kept here,
//// commented out), for NicoStan with NicoSIMD's AVX functions (MetaOrdDTA's NicoStan option; one file for AVX2
//// and AVX-512): the likelihood of every reported cutpoint of every test, study and class in ONE autodiff node
//// (NicoSIMD's general nico_binomial_counts_above_cuts_cumul_link_lpmf, the same node
//// as the MA models' and as Paper 1's chunked network meta-analysis's), the induced Dirichlet of each test's
//// cutpoints as NicoSIMD's general nico_induced_dirichlet_with_Se_Sp_prior_lpdf, the normal priors and
//// the standard normal random effects as nico_normal, and the exp() (or softplus) of the cutpoints' raw
//// differences as nico_exp (or nico_log1p_exp). Not chunked and without nuisance blocks (the parameters are the
//// original's, in the same order). The terms of the likelihood are listed once, in transformed data. The terms
//// that are constants of the data are left out of the log density when the sampler asks for it (propto:
//// _lupdf / _lupmf, as the ~ statements do); with propto = FALSE the log density is the model's, every constant
//// included. The generated quantities are the model's, unchanged.
////


functions {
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
        ////
        //// ---- NicoSIMD's AVX functions (declared without a body; stanc --allow-undefined, with NicoSIMD's
        ////      stan_external_functions_of_NicoSIMD.hpp as the user header):
        ////
        real nico_binomial_counts_above_cuts_cumul_link_lpmf(
              array[] int n, array[] int n_previous, vector latent, data vector is_first, data int link,
              data real bound);
        real nico_induced_dirichlet_with_Se_Sp_prior_lpdf(vector C, vector alpha, data int link,
                                                          data real location);
        real nico_Se_Sp_prior_at_chosen_cutoffs_lpdf(vector C_at_chosen, data int Se_Sp_prior_type,
                                                     vector prior_Se_Sp_dirichlet_A,
                                                     matrix prior_Se_Sp_beta,
                                                     matrix prior_Se_Sp_link_mean_SD,
                                                     data int use_probit_link);
        real nico_log_Set0_marginal_at_chosen_cutoffs(vector x_chosen, vector alpha_of_the_segments,
                                                      real v0, data int use_probit_link);
        vector nico_exp(vector x);
        vector nico_log1p_exp(vector x);
        vector nico_log_inv_logit(vector x);
        vector nico_log1m_inv_logit(vector x);
        real nico_log_det_jac_of_cuts_from_raw_diffs(vector C_raw, data int softplus);
        real nico_log_det_jac_of_cuts_from_raw_diffs(matrix C_raw, data int softplus);
        array[] matrix nico_map_latent_surv_to_fixed_hetero_C(data array[] vector C,
                                                              data matrix locations, data matrix scales,
                                                              data int n_studies, data array[] int n_obs_cutpoints,
                                                              data array[,,] int cutpoint_index);
        array[] matrix nico_map_latent_surv_to_fixed_hetero_C(data array[] vector C,
                                                              data matrix locations,
                                                              data int n_studies, data array[] int n_obs_cutpoints,
                                                              data array[,,] int cutpoint_index);
        array[,] matrix nico_compute_NMA_log_lik_binomial_fact_data(data array[] matrix latent_surv,
                                                                    data int use_probit_link, data int n_thr,
                                                                    data int n_studies, data array[,,] int x_2,
                                                                    data array[,,] int n, data array[,] int N_total,
                                                                    data array[] int n_obs_cutpoints,
                                                                    data array[] int indicator_index_test_t_in_study,
                                                                    data array[] int K_fold_CV_indicator);
        real nico_normal_lpdf(vector y, real mu, real sigma);
        real nico_normal_lpdf(vector y, real mu, vector sigma);
        real nico_normal_lpdf(vector y, vector mu, vector sigma);
        real nico_lkj_corr_cholesky_lpdf(matrix L, data real eta);
        real nico_Phi(real x);
        vector nico_Phi(vector x);
        real nico_inv_logit(real x);
        vector nico_inv_logit(vector x);
        real nico_dirichlet_lpdf(vector theta, vector alpha);
        real nico_beta_lpdf(vector y, vector alpha, vector beta);
        vector nico_log1m(vector x);
        real nico_normal_lpdf(real y, real mu, real sigma);
        real nico_log_inv_logit(real x);
        real nico_log1m_inv_logit(real x);
        //// (the nico_ functions of the NicoSIMD versions of the included files:)
        real nico_std_normal_lcdf(real x);
        real nico_std_normal_log_qf(real x);
        vector nico_std_normal_log_qf(vector x);
        real nico_log1m_exp(real x);
        vector nico_log1m_exp(vector x);
        row_vector nico_log1m_exp(row_vector x);
        matrix nico_log1m_exp(matrix x);
        real nico_exp(real x);
        real nico_log(real x);
        real nico_log1m(real x);
        real nico_log1p_exp(real x);
        real nico_inv_Phi(real x);
        real nico_tanh(real x);
        real nico_logit(real x);
        vector nico_log(vector x);
        vector nico_inv_Phi(vector x);
        vector nico_tanh(vector x);
        vector nico_logit(vector x);
        row_vector nico_exp(row_vector x);
        row_vector nico_log(row_vector x);
        row_vector nico_log1m(row_vector x);
        row_vector nico_log1p_exp(row_vector x);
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
        matrix nico_inv_logit(matrix x);
        matrix nico_log_inv_logit(matrix x);
        matrix nico_Phi(matrix x);
        matrix nico_inv_Phi(matrix x);
        matrix nico_tanh(matrix x);
        matrix nico_logit(matrix x);
        matrix nico_log1m_inv_logit(matrix x);
        real nico_normal_lpdf(vector y, vector mu, real sigma);
        real nico_normal_lpdf(row_vector y, row_vector mu, row_vector sigma);
        real nico_normal_lpdf(array[] real y, vector mu, vector sigma);
        real nico_normal_lpdf(array[] real y, vector mu, real sigma);
        real nico_normal_lpdf(array[] real y, real mu, vector sigma);
        real nico_normal_lpdf(array[] real y, real mu, real sigma);
        real nico_lgamma(real x);
        vector nico_lgamma(vector x);
        real nico_beta_lpdf(real y, data real alpha, data real beta);
        real nico_log_diff_exp(real x, real y);
        vector nico_log_diff_exp(vector x, vector y);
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
          //// ---- The terms of the likelihood, one per reported cutpoint of each study (with the test, and
          ////      counted in the cross-validation) and class, in the order of the tests, the classes, the studies
          ////      and their reported cutpoints, made once here: the count above the cutpoint, the count above the
          ////      study's previous reported cutpoint (or its total), whether the cutpoint is the study's first
          ////      reported one, the place of the test, class and study in the locations of all tests (to_vector()
          ////      of each Xbeta[t], one after the other), and the place of the cutpoint in the cutpoints of both
          ////      classes (C_vec[1], then C_vec[2]):
          ////
          int n_terms = 0;
          for (t in 1:n_index_tests) {
                for (c in 1:2) {
                      for (s in 1:n_studies) {
                            if ((indicator_index_test_in_study[s, t] == 1) && (K_fold_CV_indicator[s] == 1)) {
                                  n_terms += n_obs_cutpoints[t, s];
                            }
                      }
                }
          }
          array[n_terms] int count_above_the_cutpoint_of_each_term;
          array[n_terms] int count_above_the_previous_cutpoint_of_each_term;
          vector[n_terms] is_the_first_reported_cutpoint_of_each_term;
          array[n_terms] int index_of_the_location_of_each_term;
          array[n_terms] int index_of_the_cutpoint_of_each_term;
          {
                int term = 0;
                for (t in 1:n_index_tests) {
                      for (c in 1:2) {
                            for (s in 1:n_studies) {
                                  if ((indicator_index_test_in_study[s, t] == 1) &&
                                      (K_fold_CV_indicator[s] == 1)) {
                                        for (cut_i in 1:n_obs_cutpoints[t, s]) {
                                              int k = cutpoint_index[t, c, s, cut_i + 1];
                                              if (k < 1) reject("a reported cutpoint without its index: test ",
                                                                t, ", class ", c, ", study ", s,
                                                                ", reported cutpoint ", cut_i);
                                              term += 1;
                                              count_above_the_cutpoint_of_each_term[term] = x_2[t, c, s, cut_i];
                                              count_above_the_previous_cutpoint_of_each_term[term] =
                                                    n[t, c, s, cut_i];
                                              is_the_first_reported_cutpoint_of_each_term[term] =
                                                    (cut_i == 1) ? 1.0 : 0.0;
                                              index_of_the_location_of_each_term[term] =
                                                    (t - 1) * 2 * n_studies + (c - 1) * n_studies + s;
                                              index_of_the_cutpoint_of_each_term[term] =
                                                    (c - 1) * n_total_C_per_class_if_fixed + start_index[t] +
                                                    k - 1;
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
                    // vector[n_thr_t] C_vec_test_t =  construct_C(C_raw_vec_test_t, softplus);
                    //// (as construct_C: the first cutpoint, then the cumulative sums of the exp() (or softplus) of
                    ////  the raw differences, with NicoSIMD's nico_exp / nico_log1p_exp)
                    vector[n_thr_t] C_vec_test_t;
                    C_vec_test_t[1] = C_raw_vec_test_t[1];
                    if (n_thr_t > 1) {
                          vector[n_thr_t - 1] increments_of_the_cutpoints =
                                (softplus == 1) ? nico_log1p_exp(C_raw_vec_test_t[2:n_thr_t]) :
                                                  nico_exp(C_raw_vec_test_t[2:n_thr_t]);
                          for (k in 2:n_thr_t) {
                                C_vec_test_t[k] = C_vec_test_t[k - 1] + increments_of_the_cutpoints[k - 1];
                          }
                    }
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
            // beta_mu[t][1, 1:n_covariates_nd[t]] ~ normal(
            //                                       prior_beta_mu_mean[t][1, 1:n_covariates_nd[t]], 
            //                                       prior_beta_mu_SD[t][1, 1:n_covariates_nd[t]]);  
            // beta_mu[t][2, 1:n_covariates_d[t]]  ~ normal(
            //                                       prior_beta_mu_mean[t][2, 1:n_covariates_d[t]],  
            //                                       prior_beta_mu_SD[t][2, 1:n_covariates_d[t]]);
            to_vector(beta_mu[t][1, 1:n_covariates_nd[t]]) ~ nico_normal(
                                                  to_vector(prior_beta_mu_mean[t][1, 1:n_covariates_nd[t]]),
                                                  to_vector(prior_beta_mu_SD[t][1, 1:n_covariates_nd[t]]));
            to_vector(beta_mu[t][2, 1:n_covariates_d[t]])  ~ nico_normal(
                                                  to_vector(prior_beta_mu_mean[t][2, 1:n_covariates_d[t]]),
                                                  to_vector(prior_beta_mu_SD[t][2, 1:n_covariates_d[t]]));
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
        // to_vector(beta_tau_raw) ~ normal(0.0, to_vector(prior_beta_tau_SD));  //// delta_{s, i, t} ~ normal(0, tau_{i, t}):
        //// (delta_{s, i, t} ~ normal(0, tau_{i, t}))
        to_vector(beta_tau_raw) ~ nico_normal(0.0, to_vector(prior_beta_tau_SD));
        beta_L_Omega ~ nico_lkj_corr_cholesky(prior_beta_corr_LKJ);
        ////
        // for (c in 1:2) {
        //     beta_sigma[c] ~ normal(0.0, prior_beta_sigma_SD[c]);
        // }
        //// (both classes at once: the same two normal terms)
        beta_sigma ~ nico_normal(0.0, prior_beta_sigma_SD);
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
                  //// (as induced_dirichlet_given_C; anchor 0.0 on C_shifted = C - C_anchor, i.e. the anchor
                  ////  is C_anchor = the prior mean of the intercept, prior_beta_mu_mean[t][c, 1])
                  target += nico_induced_dirichlet_with_Se_Sp_prior_lupdf(
                            C_shifted | to_vector(prior_dirichlet_alpha[c][t, 1:n_cat_t]),
                            use_probit_link, 0.0);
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
                       target += - nico_log_Set0_marginal_at_chosen_cutoffs(
                                   x_chosen,
                                   alpha_of_the_segments[t, c][1:(n_chosen_cutoffs[t, c] + 1)],
                                   v0,
                                   use_probit_link)
                                 - n_chosen_cutoffs[t, c] * log_Xscale_baseline
                                 + nico_Se_Sp_prior_at_chosen_cutoffs_lupdf(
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
        // target += std_normal_lpdf(to_vector(beta_eta_z));
        target += nico_normal_lupdf(to_vector(beta_eta_z) | 0, 1);
        ////
        for (c in 1:2) {
          // target += std_normal_lpdf(to_vector(beta_delta_z_vec[c])); // part of between-study model, NOT prior
          //// (part of between-study model, NOT prior)
          target += nico_normal_lupdf(to_vector(beta_delta_z_vec[c]) | 0, 1);
        }
        ////
        for (t in 1:n_index_tests) {
          for (c in 1:2) {
               int n_thr_t = n_thr[t];
               vector[n_thr_t] C_raw_vec_test_t = get_test_values(C_raw_vec[c], start_index, end_index, t);
               // target += raw_C_to_C_log_det_J_lp(C_raw_vec_test_t, softplus);
               target += nico_log_det_jac_of_cuts_from_raw_diffs(C_raw_vec_test_t, softplus);
          }
        }
        ////
        //// ---- Log-likelihood:
        ////
        // {
        //       for (t in 1:n_index_tests) {
        //             ////
        //             array[2] vector[n_thr[t]] C_vec_t;
        //             for (c in 1:2) {
        //                 vector[n_thr[t]] C_vec_t_given_c = get_test_values(
        //                                                    C_vec[c], start_index, end_index, t);
        //                 C_vec_t[c] = C_vec_t_given_c;
        //             }
        //             ////
        //             array[2] matrix[n_studies, n_thr[t]] latent_surv_t = map_latent_surv_to_fixed_hetero_C(
        //                                                                  C_vec_t, Xbeta[t], n_studies, 
        //                                                                  n_obs_cutpoints[t, ], cutpoint_index[t, ]);
        //             ////
        //             target += compute_NMA_log_lik_binomial_fact_lp(
        //                       latent_surv_t, use_probit_link, n_thr[t], n_studies,
        //                       x_2[t, ], n[t, ], N_total[t, ], n_obs_cutpoints[t, ], 
        //                       indicator_index_test_in_study[, t], 
        //                       K_fold_CV_indicator); 
        //       }
        // }
        {
              ////
              //// ---- every term of every test in ONE autodiff node: NicoSIMD's general
              ////      nico_binomial_counts_above_cuts_cumul_link_lpmf (the survival
              ////      probability Phi or inv_logit of each term's latent location, its ratio to the previous
              ////      reported cutpoint's, within [1e-10, 1 - 1e-10] as safe_binomial_lpmf, and the binomial log
              ////      probability), the latent location as map_latent_surv_to_fixed_hetero_C: location - C
              ////
              vector[2 * n_studies * n_index_tests] locations_of_all_tests;
              vector[2 * n_studies * n_index_tests] scales_of_all_tests;
              for (t in 1:n_index_tests) {
                    locations_of_all_tests[((t - 1) * 2 * n_studies + 1):(t * 2 * n_studies)] =
                          to_vector(Xbeta[t]);
                    scales_of_all_tests[((t - 1) * 2 * n_studies + 1):(t * 2 * n_studies)] =
                          to_vector(Xscale[t]);
              }
              vector[2 * n_total_C_per_class_if_fixed] cutpoints_of_both_classes = append_row(C_vec[1], C_vec[2]);
              //// (with the scales: (location - C) / scale, the scale of each term indexed as its location)
              vector[n_terms] latent_of_each_term =
                    (locations_of_all_tests[index_of_the_location_of_each_term] -
                     cutpoints_of_both_classes[index_of_the_cutpoint_of_each_term]) ./
                    scales_of_all_tests[index_of_the_location_of_each_term];
              target += nico_binomial_counts_above_cuts_cumul_link_lupmf(
                              count_above_the_cutpoint_of_each_term |
                              count_above_the_previous_cutpoint_of_each_term, latent_of_each_term,
                              is_the_first_reported_cutpoint_of_each_term, use_probit_link, 1e-10);
        }
}

 
generated quantities {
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
              real beta_delta_pred_nd = normal_rng(0.0, beta_tau[t, 1]);
              real beta_delta_pred_d  = normal_rng(0.0, beta_tau[t, 2]);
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
                      //// (with the scales: -(C - location) / scale)
                      array[2] matrix[n_studies, n_thr[t]] latent_surv_t = nico_map_latent_surv_to_fixed_hetero_C(
                                                                           C_vec_t_dummy, Xbeta[t], Xscale[t],
                                                                           n_studies, n_obs_cutpoints[t, ],
                                                                           cutpoint_index[t, ]);
                      ////
                      array[n_studies] int dummy_CV_indicator;
                      for (s in 1:n_studies) {
                          dummy_CV_indicator[s] = 1;
                      }
                      array[3, 2] matrix[n_studies, n_thr[t]] outs = nico_compute_NMA_log_lik_binomial_fact_data(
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





