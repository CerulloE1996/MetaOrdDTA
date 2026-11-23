//// DTA_NMA_Nyaga_ord_biv_RANDthr_kappa_popmed_Se_Sp_prior_NicoStan_fused_AVX.stan
//// The model of MetaOrdDTA's DTA_NMA_Nyaga_ord_biv_RANDthr_kappa_popmed_Se_Sp_prior.stan (its replaced lines kept here,
//// commented out) with NicoSIMD's AVX functions: the likelihood of every reported cutpoint of every test, study
//// and class in one autodiff node (nico_binomial_counts_above_cuts_cumul_link_lpmf),
//// the induced-Dirichlet between-study model of the cutpoints of all the studies of each test and class in one
//// node (nico_induced_dirichlet_with_Se_Sp_prior_lpdf), the Jacobian of the cutpoints of each test in
//// one node, and nico_ versions of the other expensive calls. The parameters, transformed parameters and
//// generated quantities are the model's. With propto (the sampler), the constants of the data are left out of
//// the log density (_lupdf / _lupmf); with propto = FALSE the log density is the model's, every constant
//// included.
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
        #include "Stan_fns_Jacobian_NicoSIMD_AVX.stan"
        #include "Stan_fns_simplex_NicoSIMD_AVX.stan"
        #include "Stan_fns_NMA_bivariate_NicoSIMD_AVX.stan"
        ////
        //// ---- NicoSIMD's AVX functions (declared without a body; stanc --allow-undefined, with NicoSIMD's
        ////      stan_external_functions_of_NicoSIMD.hpp as the user header):
        ////
        real nico_binomial_counts_above_cuts_cumul_link_lpmf(
              array[] int n, array[] int n_previous, vector latent, data vector is_first, data int link,
              data real bound);
        real nico_induced_dirichlet_with_Se_Sp_prior_lpdf(vector C, vector alpha, data int link,
                                                          data real location);
        real nico_log_Set0_marginal_at_chosen_cutoffs(vector x_chosen, vector alpha_of_the_segments,
                                                      real v0, data int use_probit_link);
        real nico_Se_Sp_prior_at_chosen_cutoffs_lpdf(vector x, data int Se_Sp_prior_type,
                                                     vector prior_Se_Sp_dirichlet_A, matrix prior_Se_Sp_beta,
                                                     matrix prior_Se_Sp_link_mean_SD, data int link);
        real nico_std_normal_lcdf(real x);
        vector nico_dirichlet_cutpoint_median_and_log_J(real P_lower, real P_upper, real kappa,
                                                        data int use_probit_link);
        vector nico_exp(vector x);
        matrix nico_exp(matrix x);
        matrix nico_log1p_exp(matrix x);
        vector nico_log(vector x);
        vector nico_log_inv_logit(vector x);
        vector nico_log1m_exp(vector x);
        real nico_normal_lpdf(vector y, real mu, real sigma);
        real nico_normal_lpdf(vector y, real mu, vector sigma);
        real nico_normal_lpdf(vector y, vector mu, vector sigma);
        real nico_lkj_corr_cholesky_lpdf(matrix L, data real eta);
        real nico_student_t_lpdf(vector y, vector nu, vector mu, vector sigma);
        real nico_dirichlet_lpdf(vector theta, vector alpha);
        real nico_Phi(real x);
        vector nico_Phi(vector x);
        real nico_inv_logit(real x);
        vector nico_inv_logit(vector x);
        real nico_normal_lpdf(real y, real mu, real sigma);
        real nico_log_inv_logit(real x);
        real nico_expm1(real x);
        array[,] matrix nico_compute_NMA_log_lik_binomial_fact_data(
              data array[] matrix latent_surv, data int use_probit_link, data int n_thr, data int n_studies,
              data array[,,] int x_2, data array[,,] int n, data array[,] int N_total,
              data array[] int n_obs_cutpoints, data array[] int indicator_index_test_t_in_study,
              data array[] int K_fold_CV_indicator);
        //// (the nico_ functions of the NicoSIMD versions of the included files:)
        real nico_std_normal_log_qf(real x);
        vector nico_std_normal_log_qf(vector x);
        real nico_exp(real x);
        real nico_log(real x);
        real nico_log1m(real x);
        real nico_log1p_exp(real x);
        real nico_log1m_exp(real x);
        real nico_inv_Phi(real x);
        real nico_tanh(real x);
        real nico_logit(real x);
        real nico_log1m_inv_logit(real x);
        vector nico_log1m(vector x);
        vector nico_log1p_exp(vector x);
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
        matrix nico_log(matrix x);
        matrix nico_log1m(matrix x);
        matrix nico_log1m_exp(matrix x);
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
        real nico_beta_lpdf(vector y, vector alpha, vector beta);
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
          //// ---- The place of each test's cutpoints in C_vec[c] (the number of cutpoints before its first):
          ////
          array[n_index_tests] int start_of_the_cutpoints_of_each_test;
          {
                int n_cutpoints_before = 0;
                for (t in 1:n_index_tests) {
                      start_of_the_cutpoints_of_each_test[t] = n_cutpoints_before;
                      n_cutpoints_before += n_thr[t] * n_studies_per_test[t];
                }
          }
          ////
          //// ---- The studies with each test, test by test (in the order of their segments of C_vec[c]), and the
          ////      place of each in beta_delta_z_vec[c] (counted over the studies, then their tests):
          ////
          array[n_index_tests] int start_of_the_studies_of_each_test;
          array[n_total_obs] int study_of_each_test_and_study;
          array[n_total_obs] int random_effect_of_each_test_and_study;
          {
                array[n_studies, n_index_tests] int place_in_beta_delta_z_vec;
                int counter = 0;
                for (s in 1:n_studies) {
                      for (t in 1:n_index_tests) {
                            if (indicator_index_test_in_study[s, t] == 1) {
                                  counter += 1;
                                  place_in_beta_delta_z_vec[s, t] = counter;
                            }
                      }
                }
                int test_and_study = 0;
                for (t in 1:n_index_tests) {
                      start_of_the_studies_of_each_test[t] = test_and_study;
                      for (s in 1:n_studies) {
                            if (indicator_index_test_in_study[s, t] == 1) {
                                  test_and_study += 1;
                                  study_of_each_test_and_study[test_and_study] = s;
                                  random_effect_of_each_test_and_study[test_and_study] =
                                        place_in_beta_delta_z_vec[s, t];
                            }
                      }
                      if (test_and_study - start_of_the_studies_of_each_test[t] != n_studies_per_test[t]) {
                            reject("n_studies_per_test[", t, "] is not the number of studies with test ", t);
                      }
                }
          }
          ////
          //// ---- log(N - i) of the stick-breaking of each test's simplex (N = n_thr[t] + 1, i = 1 to n_thr[t]):
          ////
          vector[n_total_C_per_class_if_fixed] log_of_the_categories_left_of_each_stick;
          for (t in 1:n_index_tests) {
                for (i in 1:n_thr[t]) {
                      log_of_the_categories_left_of_each_stick[start_index[t] + i - 1] = log(n_thr[t] + 1 - i);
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
          //// ---- The terms of the likelihood, one per reported cutpoint of each study (with the test, and
          ////      counted in the cross-validation) and class, in the order of the tests, the classes, the
          ////      studies and their reported cutpoints: the count above the cutpoint, the count above the
          ////      study's previous reported cutpoint (or its total), whether the cutpoint is the study's first
          ////      reported one, the place of the test, class and study in the locations of all tests
          ////      (to_vector() of each Xbeta[t], one after the other), and the place of the study's cutpoint in
          ////      the cutpoints of both classes (C_vec[1], then C_vec[2]):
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
                                  if (indicator_index_test_in_study[s, t] == 1) {
                                        if (K_fold_CV_indicator[s] == 1) {
                                              for (cut_i in 1:n_obs_cutpoints[t, s]) {
                                                    int k = cutpoint_index[t, c, s, cut_i + 1];
                                                    if (k < 1) reject("a reported cutpoint without its index: ",
                                                                      "test ", t, ", class ", c, ", study ", s,
                                                                      ", reported cutpoint ", cut_i);
                                                    term += 1;
                                                    count_above_the_cutpoint_of_each_term[term] =
                                                          x_2[t, c, s, cut_i];
                                                    count_above_the_previous_cutpoint_of_each_term[term] =
                                                          n[t, c, s, cut_i];
                                                    is_the_first_reported_cutpoint_of_each_term[term] =
                                                          (cut_i == 1) ? 1.0 : 0.0;
                                                    index_of_the_location_of_each_term[term] =
                                                          (t - 1) * 2 * n_studies + (c - 1) * n_studies + s;
                                                    index_of_the_cutpoint_of_each_term[term] =
                                                          (c - 1) * n_C + position_of_each_C[t, s, cut_i];
                                              }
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
//           array[2] vector[n_index_tests] log_kappa;
//           for (c in 1:2) {
//              log_kappa[c] = log(kappa[c]);
//           }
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
//           for (t in 1:n_index_tests) {
//               for (c in 1:2) {
//                     vector[n_thr[t]] raw_vec_simplex_t = get_test_values(
//                                                          raw_dirichlet_phi_vec[c], start_index, end_index, t);
//                     vector[n_cat[t] + 1] out = stickbreaking_logistic_simplex_constrain_inc_J(raw_vec_simplex_t);
//                     ////
//                     log_det_J_simplex += out[1];
//                     ////
//                     dirichlet_phi[c][t, 1:n_cat[t]] = to_row_vector(out[2:(n_cat[t] + 1)]);
//                     ////
//                     alpha[c][t, 1:n_cat[t]] = 0.01 + dirichlet_phi[c][t, 1:n_cat[t]] * kappa[c][t];
//               }
//           }
          for (t in 1:n_index_tests) {
              for (c in 1:2) {
                    int n_thr_t = n_thr[t];
                    vector[n_thr_t] raw_vec_simplex_t = get_test_values(
                                                         raw_dirichlet_phi_vec[c], start_index, end_index, t);
                    //// (as stickbreaking_logistic_simplex_constrain_inc_J, every stick at once: log z_i,
                    ////  log(1 - z_i), log x_i = the cumulative sum of the log(1 - z_j) before i + log z_i,
                    ////  the last category's log x = the sum of all the log(1 - z_j); log_det_J = the sum of the
                    ////  log x)
                    vector[n_thr_t] log_of_the_categories_left_t = get_test_values(
                                                                   log_of_the_categories_left_of_each_stick,
                                                                   start_index, end_index, t);
                    vector[n_thr_t] log_z = nico_log_inv_logit(raw_vec_simplex_t - log_of_the_categories_left_t);
                    vector[n_thr_t] cumulative_log1m_z = cumulative_sum(nico_log1m_exp(log_z));
                    vector[n_thr_t + 1] log_x;
                    log_x[1] = log_z[1];
                    if (n_thr_t > 1) {
                          log_x[2:n_thr_t] = cumulative_log1m_z[1:(n_thr_t - 1)] + log_z[2:n_thr_t];
                    }
                    log_x[n_thr_t + 1] = cumulative_log1m_z[n_thr_t];
                    ////
                    log_det_J_simplex += sum(log_x);
                    ////
                    dirichlet_phi[c][t, 1:n_cat[t]] = to_row_vector(nico_exp(log_x));
                    ////
                    alpha[c][t, 1:n_cat[t]] = 0.01 + dirichlet_phi[c][t, 1:n_cat[t]] * kappa[c][t];
              }
          }
          ////
          //// ---- Construct study-specific cutpoints:
          ////
//           array[2] vector[n_total_C_if_random] C_vec;
//           real log_det_J_cutpoints = 0.0;
//           for (c in 1:2) { 
//             for (t in 1:n_index_tests) {
//                     int n_thr_t = n_thr[t];
//                     int study_idx = 0;
//                     ////
//                     for (s in 1:n_studies) {
//                             if (indicator_index_test_in_study[s, t] == 1) {
//                                 study_idx += 1;
//                                 vector[n_thr_t] C_raw_vec_test_t = get_test_t_study_s_segment_values(
//                                                                    C_raw_vec[c], t, study_idx, n_thr, n_studies_per_test);
//                                 vector[n_thr_t] C_vec_test_t = construct_C(C_raw_vec_test_t, softplus);
//                                 C_vec[c] = update_test_t_study_s_segment_values(
//                                            C_vec[c], C_vec_test_t, t, study_idx, n_thr, n_studies_per_test);
//                                 log_det_J_cutpoints += raw_C_to_C_log_det_J_lp(C_raw_vec_test_t, softplus);
//                             }
//                     }
//             }
//           }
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
//           array[n_index_tests] matrix[n_studies, 2] Xbeta = init_array_of_matrices(n_studies, 2, n_index_tests, 0.0); // NOT local
//           ////
//           {
//               {
//                 int counter = 0;
//                  for (s in 1:n_studies) {
//                      vector[2] beta_eta = beta_L_Sigma * beta_eta_z[1:2, s];
//                      for (t in 1:n_index_tests) { 
//                       if (indicator_index_test_in_study[s, t] == 1) {
//                           counter += 1;
//                           vector[2] beta_delta;
//                           vector[2] beta_random;
//                           for (c in 1:2) {
//                               beta_delta[c] = beta_tau[t, c] * beta_delta_z_vec[c][counter];
//                           }
//                           ////
//                           beta_random = beta_delta + beta_eta;
//                           ////
//                           Xbeta[t][s, 1] = X_nd[t][s, 1:n_covariates_nd[t]] * to_vector(beta_mu[t][1, 1:n_covariates_nd[t]]) + 
//                                            beta_random[1];
//                           Xbeta[t][s, 2] = X_d[t][s, 1:n_covariates_d[t]]   * to_vector(beta_mu[t][2, 1:n_covariates_d[t]])  + 
//                                            beta_random[2];
//                       }
//                   }
//                 }
//               }
//           }
          array[n_index_tests] matrix[n_studies, 2] Xbeta = init_array_of_matrices(n_studies, 2, n_index_tests,
                                                                                   0.0);
          {
              //// (every study's beta_eta at once, then every study with test t at once)
              matrix[n_studies, 2] beta_eta_of_each_study = (beta_L_Sigma * beta_eta_z)';
              for (t in 1:n_index_tests) {
                    int n_studies_t = n_studies_per_test[t];
                    int first = start_of_the_studies_of_each_test[t] + 1;
                    int last = start_of_the_studies_of_each_test[t] + n_studies_t;
                    array[n_studies_t] int studies_t = study_of_each_test_and_study[first:last];
                    array[n_studies_t] int random_effects_t = random_effect_of_each_test_and_study[first:last];
                    Xbeta[t][studies_t, 1] = X_nd[t][studies_t, 1:n_covariates_nd[t]] *
                                             to_vector(beta_mu[t][1, 1:n_covariates_nd[t]]) +
                                             (beta_tau[t, 1] * beta_delta_z_vec[1][random_effects_t] +
                                              beta_eta_of_each_study[studies_t, 1]);
                    Xbeta[t][studies_t, 2] = X_d[t][studies_t, 1:n_covariates_d[t]] *
                                             to_vector(beta_mu[t][2, 1:n_covariates_d[t]]) +
                                             (beta_tau[t, 2] * beta_delta_z_vec[2][random_effects_t] +
                                              beta_eta_of_each_study[studies_t, 2]);
              }
          }
}


model {
//           ////
//           //// ---- Priors:
//           ////
//           for (t in 1:n_index_tests) {
//               beta_mu[t][1, 1:n_covariates_nd[t]] ~ normal(
//                                                     prior_beta_mu_mean[t][1, 1:n_covariates_nd[t]], 
//                                                     prior_beta_mu_SD[t][1, 1:n_covariates_nd[t]]);  
//               beta_mu[t][2, 1:n_covariates_d[t]]  ~ normal(
//                                                     prior_beta_mu_mean[t][2, 1:n_covariates_d[t]],  
//                                                     prior_beta_mu_SD[t][2, 1:n_covariates_d[t]]);
//           }
//           ////
//           to_vector(beta_tau_raw) ~ normal(0.0, to_vector(prior_beta_tau_SD));
//           beta_L_Omega ~ lkj_corr_cholesky(prior_beta_corr_LKJ);
//           ////
//           for (c in 1:2) {
//               beta_sigma[c] ~ normal(0.0, prior_beta_sigma_SD[c]);
//           }
//           ////
//           //// ---- Priors for Induced-Dirichlet params for each test:
//           ////
//           for (t in 1:n_index_tests) {
//               for (c in 1:2) {
//                  log_kappa[c][t] ~ student_t(prior_kappa_df[c][t], prior_kappa_mean[c][t], prior_kappa_SD[c][t]);
//                  target += -log_kappa[c][t];
//                  // kappa[c][t] ~ normal(0.0, 1000);
//                  ////
//                  dirichlet_phi[c][t, 1:n_cat[t]] ~ dirichlet(prior_dirichlet_phi[c][t, 1:n_cat[t]]); // ID prior
//                  ////
//                  //// ---- Induced-dirichlet between study ** model ** (NOT a prior model here but part of the actual 
//                  //// ---- likelihood since random-effect cutpoints!):
//                  ////
//                  vector[n_cat[t]] alpha_vec = to_vector(alpha[c][t, 1:n_cat[t]]);
//                  int study_idx = 0;  // Track position among studies with test t
//                  ////
//                  for (s in 1:n_studies) {
//                    if (indicator_index_test_in_study[s, t] == 1) {
//                          study_idx += 1;  // Increment sparse index
//                          vector[n_thr[t]] C_vec_t = get_test_t_study_s_segment_values(
//                                                     C_vec[c], t, study_idx, n_thr, n_studies_per_test);
//                          ////
//                          vector[n_cat[t]] Ind_Dir_ord_prob = (use_probit_link == 1) ?
//                                                              cumul_probs_to_ord_probs(Phi(C_vec_t)) :
//                                                              cumul_probs_to_ord_probs(inv_logit(C_vec_t));
//                          ////
//                          Ind_Dir_ord_prob ~ induced_dirichlet_given_C(
//                                             C_vec_t, alpha_vec, use_probit_link);
//                    }
//                  }
//               }
//           }
//           ////
//           //// ---- Likelihood / Observational Model:
//           ////
//           target += std_normal_lpdf(to_vector(beta_eta_z));
//           ////
//           for (c in 1:2) {
//             target += std_normal_lpdf(to_vector(beta_delta_z_vec[c])); // part of between-study model, NOT prior
//           }
//           // ////
//           // for (t in 1:n_index_tests) {
//           //    for (c in 1:2) {
//           //          int study_idx = 0;
//           //          for (s in 1:n_studies) {
//           //             if (indicator_index_test_in_study[s, t] == 1) {
//           //                  study_idx += 1;
//           //                  vector[n_thr[t]] C_raw_vec_test_t = get_test_t_study_s_segment_values(
//           //                                                      C_raw_vec[c], t, study_idx, n_thr, n_studies_per_test);
//           //                  target += raw_C_to_C_log_det_J_lp(C_raw_vec_test_t, softplus);
//           //             }
//           //          }
//           //    }
//           // }
//           ////
//           target += log_det_J_simplex + log_det_J_cutpoints;
//           // for (t in 1:n_index_tests) {
//           //     for (c in 1:2) {
//           //           vector[n_thr[t]] raw_vec_simplex_t = get_test_values(
//           //                                                raw_dirichlet_phi_vec[c], start_index, end_index, t);
//           //           target += stickbreaking_logistic_simplex_constrain_lp(raw_vec_simplex_t);
//           //     }
//           // }
//           ////
//           //// ---- Log-likelihood:
//           ////
//           for (t in 1:n_index_tests) {
//                 array[2] matrix[n_studies, n_thr[t]] C_mat;
//                 for (c in 1:2) {
//                     int study_idx = 0;
//                     for (s in 1:n_studies) {
//                         if (indicator_index_test_in_study[s, t] == 1) {
//                              study_idx += 1;
//                              vector[n_thr[t]] C_vec_t_study_s = get_test_t_study_s_segment_values(
//                                                                 C_vec[c], t, study_idx, n_thr, n_studies_per_test);
//                              C_mat[c][s, ] = to_row_vector(C_vec_t_study_s);
//                         }
//                     }
//                 }
//                 ////
//                 array[2] matrix[n_studies, n_thr[t]] latent_surv_t = map_latent_surv_to_random_hetero_C(
//                                                                      C_mat, n_thr[t], Xbeta[t], n_studies, 
//                                                                      n_obs_cutpoints[t, ], cutpoint_index[t, ]);
//                 ////
//                 target += compute_NMA_log_lik_binomial_fact_lp(
//                           latent_surv_t, use_probit_link, n_thr[t], n_studies, 
//                           x_2[t, ], n[t, ], N_total[t, ], n_obs_cutpoints[t, ], 
//                           indicator_index_test_in_study[, t],
//                           K_fold_CV_indicator);
//           }
          ////
          //// ---- Priors:
          ////
          for (t in 1:n_index_tests) {
              to_vector(beta_mu[t][1, 1:n_covariates_nd[t]]) ~ nico_normal(
                                                    to_vector(prior_beta_mu_mean[t][1, 1:n_covariates_nd[t]]),
                                                    to_vector(prior_beta_mu_SD[t][1, 1:n_covariates_nd[t]]));
              to_vector(beta_mu[t][2, 1:n_covariates_d[t]])  ~ nico_normal(
                                                    to_vector(prior_beta_mu_mean[t][2, 1:n_covariates_d[t]]),
                                                    to_vector(prior_beta_mu_SD[t][2, 1:n_covariates_d[t]]));
          }
          ////
          to_vector(beta_tau_raw) ~ nico_normal(0.0, to_vector(prior_beta_tau_SD));
          beta_L_Omega ~ nico_lkj_corr_cholesky(prior_beta_corr_LKJ);
          ////
          //// (both classes at once: the same two normal terms)
          beta_sigma ~ nico_normal(0.0, prior_beta_sigma_SD);
          ////
          //// ---- Priors for Induced-Dirichlet params for each test (every test at once for kappa):
          ////
          for (c in 1:2) {
              log_kappa[c] ~ nico_student_t(prior_kappa_df[c], prior_kappa_mean[c], prior_kappa_SD[c]);
              target += -sum(log_kappa[c]);
          }
          for (t in 1:n_index_tests) {
              for (c in 1:2) {
                 vector[n_cat[t]] alpha_vec = to_vector(alpha[c][t, 1:n_cat[t]]);
                 //// (the anchor point: the baseline case of test t at the prior means)
                 real anchor_ct = (c == 1) ? dot_product(baseline_case_nd[t][1:n_covariates_nd[t]],
                                                         to_vector(prior_beta_mu_mean[t][1, 1:n_covariates_nd[t]])) :
                                             dot_product(baseline_case_d[t][1:n_covariates_d[t]],
                                                         to_vector(prior_beta_mu_mean[t][2, 1:n_covariates_d[t]]));
                 if (use_Se_Sp_prior == 1 && n_chosen_cutoffs[t, c] > 0) {
                      matrix[n_chosen_cutoffs[t, c], 2] prior_beta_of_this_class =
                           prior_Se_Sp_beta[t, c][1:n_chosen_cutoffs[t, c], ];
                      matrix[n_chosen_cutoffs[t, c], 2] prior_link_mean_SD_of_this_class =
                           prior_Se_Sp_link_mean_SD[t, c][1:n_chosen_cutoffs[t, c], ];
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
                           vector[2] median_and_log_J = nico_dirichlet_cutpoint_median_and_log_J(
                                 P_of_alpha[k], P_upper_of_alpha[k], alpha_0, use_probit_link);
                           popmed_chosen[j] = median_and_log_J[1];
                           log_J_chosen[j]  = median_and_log_J[2] + log_kappa_over_alpha0;
                      }
                      vector[m_c] x_chosen = popmed_chosen + (anchor_ct - Xbeta_baseline);
                      real v0 = (c == 1) ?
                                dot_self(baseline_case_nd[t][1:n_covariates_nd[t]] .*
                                         to_vector(prior_beta_mu_SD[t][1, 1:n_covariates_nd[t]])) :
                                dot_self(baseline_case_d[t][1:n_covariates_d[t]] .*
                                         to_vector(prior_beta_mu_SD[t][2, 1:n_covariates_d[t]]));
                      for (k in 1:n_cat[t]) {
                           if (prior_dirichlet_phi[c][t, k] != 1.0) {
                                target += (prior_dirichlet_phi[c][t, k] - 1.0) * nico_log(dirichlet_phi[c][t, k]);
                           }
                      }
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
                      target += sum(log_J_chosen);
                      target += nico_induced_dirichlet_with_Se_Sp_prior_lupdf(
                                popmed_chosen | alpha_seg_c, use_probit_link, 0.0);
                      target += - nico_log_Set0_marginal_at_chosen_cutoffs(
                                x_chosen, alpha_seg_c, v0, use_probit_link);
                      target += nico_Se_Sp_prior_at_chosen_cutoffs_lupdf(
                                x_chosen | Se_Sp_prior_type,
                                prior_Se_Sp_dirichlet_A[t, c][1:(m_c + 1)],
                                prior_beta_of_this_class,
                                prior_link_mean_SD_of_this_class,
                                use_probit_link);
                 } else {
                      to_vector(dirichlet_phi[c][t, 1:n_cat[t]]) ~ nico_dirichlet(
                                                                   to_vector(prior_dirichlet_phi[c][t, 1:n_cat[t]]));
                 }
                 ////
                 //// ---- Induced-dirichlet between study ** model ** (part of the likelihood since random-effect
                 ////      cutpoints): each study with test t, its reported cutpoints only, shifted by
                 ////      the prior mean of the intercept (the anchor point), as induced_dirichlet_given_C
                 ////
                 vector[n_cat[t] + 1] cumulative_alpha = append_row(0.0, cumulative_sum(alpha_vec));
                 for (s in 1:n_studies) {
                       if (indicator_index_test_in_study[s, t] == 1 && n_reported_cutpoints[t, s] > 0) {
                             //// (the reported cutpoints only: the alpha of each segment between them is the sum of
                             ////  alpha over its categories, the same distribution with the other cutpoints integrated out)
                             int p_1 = first_C_of_each_study[t, s];
                             int p_2 = p_1 + n_reported_cutpoints[t, s] - 1;
                             int q_1 = first_segment_of_each_study[t, s];
                             int q_2 = q_1 + n_reported_cutpoints[t, s];
                             target += nico_induced_dirichlet_with_Se_Sp_prior_lupdf(
                                             C_vec[c][p_1:p_2] - anchor_ct |
                                             cumulative_alpha[upper_index_of_each_segment[q_1:q_2]] -
                                             cumulative_alpha[lower_index_of_each_segment[q_1:q_2]],
                                             use_probit_link, 0.0);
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
            target += nico_normal_lupdf(beta_delta_z_vec[c] | 0, 1); // part of between-study model, NOT prior
          }
          ////
          target += log_det_J_simplex + log_det_J_cutpoints;
          ////
          //// ---- Log-likelihood: every term of every test in ONE autodiff node (the survival probability Phi
          ////      or inv_logit of each term's latent location, its ratio to the previous reported cutpoint's,
          ////      within [1e-10, 1 - 1e-10] as safe_binomial_lpmf, and the binomial log probability), the
          ////      latent location as map_latent_surv_to_random_hetero_C: the study's location - its cutpoint
          ////
          {
                vector[2 * n_studies * n_index_tests] locations_of_all_tests;
                for (t in 1:n_index_tests) {
                      locations_of_all_tests[((t - 1) * 2 * n_studies + 1):(t * 2 * n_studies)] =
                            to_vector(Xbeta[t]);
                }
                vector[2 * n_C] cutpoints_of_both_classes = append_row(C_vec[1], C_vec[2]);
                vector[n_terms] latent_of_each_term =
                      locations_of_all_tests[index_of_the_location_of_each_term] -
                      cutpoints_of_both_classes[index_of_the_cutpoint_of_each_term];
                target += nico_binomial_counts_above_cuts_cumul_link_lupmf(
                                count_above_the_cutpoint_of_each_term |
                                count_above_the_previous_cutpoint_of_each_term, latent_of_each_term,
                                is_the_first_reported_cutpoint_of_each_term, use_probit_link, 1e-10);
          }
}


generated quantities {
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
                                      nico_dirichlet_cutpoint_median_and_log_J(P[k], P_upper[k], alpha_0, use_probit_link)[1];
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
                       C_pred[c][t, k] = C_mu[c][t, k] + normal_rng(0, sigma_C_k);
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
              real beta_delta_pred_nd = normal_rng(0.0, beta_tau[t, 1]);
              real beta_delta_pred_d  = normal_rng(0.0, beta_tau[t, 2]);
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






