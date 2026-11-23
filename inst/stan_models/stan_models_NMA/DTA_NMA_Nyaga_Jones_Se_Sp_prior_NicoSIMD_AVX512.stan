// NicoSIMD_AVX512 version of DTA_NMA_Nyaga_Jones_Se_Sp_prior.stan written by NicoStan (source model md5 36f6bcc8679cf79629047ce755bf46ad; NicoSIMD declarations md5 e66ff8ff811e3e63c41449d24ec30a8b; writer implementation md5 6bb75965331afdf55944ee465bfac0dc)
// NicoSIMD functions used: exp, log, log1m, log1p_exp, log1m_exp, inv_logit, log_inv_logit, Phi, inv_Phi, tanh, logit, log1m_inv_logit, expm1, normal_rng, normal, lgamma, beta, dirichlet, lkj_corr_cholesky, sinh, asinh, atanh, log_diff_exp, std_normal_log_qf, std_normal_lcdf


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
    real nico_sinh(real x);
    vector nico_sinh(vector x);
    row_vector nico_sinh(row_vector x);
    matrix nico_sinh(matrix x);
    real nico_asinh(real x);
    vector nico_asinh(vector x);
    row_vector nico_asinh(row_vector x);
    matrix nico_asinh(matrix x);
    real nico_atanh(real x);
    vector nico_atanh(vector x);
    row_vector nico_atanh(row_vector x);
    matrix nico_atanh(matrix x);
    real nico_log_diff_exp(real x, real y);
    vector nico_log_diff_exp(vector x, vector y);
    real nico_std_normal_log_qf(real x);
    vector nico_std_normal_log_qf(vector x);
    real nico_std_normal_lcdf(real x);
        ////
        //// ---- Include files to compile the necessary custom (user-defined) Stan functions:
        ////
        #include "Stan_fns_basic_NicoSIMD_AVX.stan"
        #include "Stan_fns_Box_Cox_NicoSIMD_AVX.stan"
        #include "Stan_fns_corr_NicoSIMD_AVX.stan"
        #include "Stan_fns_ordinal_NicoSIMD_AVX.stan"
        #include "Stan_fns_log_lik_NicoSIMD_AVX.stan"
        #include "Stan_fns_ragged_NicoSIMD_AVX.stan"
        #include "Stan_fns_NMA_NicoSIMD_AVX.stan"
        #include "Stan_fns_model_fit_NicoSIMD_AVX.stan"
        #include "Stan_fns_NMA_bivariate_NicoSIMD_AVX.stan"
}

 
data {
          int<lower=1> n_studies;
          int<lower=1> n_index_tests;
          ////
          array[n_index_tests] int<lower=1> n_thr;
          int<lower=1> n_thr_max; // corresponding to the test with the most thresholds/cutpoints. 
          int<lower=1> n_cat_max; // corresponding to the test with the most thresholds/cutpoints. 
          ////
          array[n_index_tests, n_studies] int n_obs_cutpoints; //// OBSERVED cutpoints for test t in study s
          ////
          array[n_studies, n_index_tests] int<lower=0, upper=1> indicator_index_test_in_study;   // Binary indicator if test t is in study s
          ////
          //// ---- Data:
          ////
          array[n_index_tests, 2, n_studies, n_thr_max + 1] int x;
          array[n_index_tests, 2, n_studies, n_thr_max + 1] int cutpoint_index;
          ////
          //// ---- Covariates:
          ////
          array[n_index_tests] int n_covariates_nd;
          array[n_index_tests] int n_covariates_d;
          array[n_index_tests] matrix[n_studies, max(n_covariates_nd)] X_nd;
          array[n_index_tests] matrix[n_studies, max(n_covariates_d)]  X_d;
          array[n_index_tests] vector[max(n_covariates_nd)] baseline_case_nd;  // must be user-inputted - e.g. could be {0, 1, 45.3} for 2 binary covariates and 1 cts one (e.g. age)
          array[n_index_tests] vector[max(n_covariates_d)]  baseline_case_d;   // must be user-inputted - e.g. could be {0, 1, 45.3} for 2 binary covariates and 1 cts one (e.g. age)
          ////
          //// ---- Priors for beta:
          ////
          array[n_index_tests] matrix[2, max(max(n_covariates_nd), max(n_covariates_d))] prior_beta_mu_mean;
          array[n_index_tests] matrix<lower=0.0>[2, max(max(n_covariates_nd), max(n_covariates_d))] prior_beta_mu_SD;
          ////
          matrix<lower=0.0>[n_index_tests, 2] prior_beta_tau_SD;
          vector<lower=0.0>[2] prior_beta_sigma_SD; //// "sigma's (Nyaga et al. notation) are shared between tests.
          ////
          //// ---- Priors for raw_scale:
          ////
          array[n_index_tests] matrix[2, max(max(n_covariates_nd), max(n_covariates_d))] prior_raw_scale_mu_mean;
          array[n_index_tests] matrix<lower=0.0>[2, max(max(n_covariates_nd), max(n_covariates_d))] prior_raw_scale_mu_SD;
          ////
          matrix<lower=0.0>[n_index_tests, 2] prior_raw_scale_tau_SD; 
          vector<lower=0.0>[2] prior_raw_scale_sigma_SD; //// "sigma's (Nyaga et al. notation) are shared between tests.
          ////
          //// ---- Priors for box-cox:
          ////
          array[2] vector[n_index_tests] prior_boxcox_lambda_mean;
          array[2] vector<lower=0.0>[n_index_tests] prior_boxcox_lambda_SD;
          ////
          //// ---- Priors (and possible restrictions) for between-study correlations:
          ////
          real<lower=-1.0, upper=+1.0> beta_corr_lb;
          real<lower=beta_corr_lb, upper=+1.0>  beta_corr_ub;
          real<lower=0.0>  prior_beta_corr_LKJ;
          ////
          real<lower=-1.0, upper=+1.0> raw_scale_corr_lb;
          real<lower=raw_scale_corr_lb, upper=+1.0>  raw_scale_corr_ub;
          real<lower=0.0>  prior_raw_scale_corr_LKJ;
          ////
          //// ---- Other:
          ////
          int<lower=0, upper=1> softplus;
          int<lower=0, upper=1> log_lik_indicator; //// 1 = compute log_lik_study; 0 = skip it
          int<lower=0, upper=1> box_cox;
          array[n_index_tests] vector[n_thr_max] cts_thr_values;
          ////
          int use_probit_link;
          ////
          //// ---- Direct baseline Sp (class 1) and Se (class 2) priors of each test:
          ////
          int<lower=0, upper=1> use_Se_Sp_prior;
          int<lower=1, upper=4> Se_Sp_prior_type;
          int<lower=0, upper=n_thr_max> n_chosen_cutoffs_max;
          array[n_index_tests, 2] int<lower=0, upper=n_chosen_cutoffs_max> n_chosen_cutoffs;
          array[n_index_tests, 2, n_chosen_cutoffs_max] int<lower=1, upper=n_thr_max> chosen_cutoffs;
          array[n_index_tests, 2] vector<lower=0.0>[n_chosen_cutoffs_max + 1] prior_Se_Sp_dirichlet_A;
          array[n_index_tests, 2] matrix<lower=0.0>[n_chosen_cutoffs_max, 2] prior_Se_Sp_beta;
          array[n_index_tests, 2] matrix[n_chosen_cutoffs_max, 2] prior_Se_Sp_link_mean_SD;
          ////
          //// ---- The Se / Sp prior of each test converted to the Jones parameters by the prior conversion model: a
          //// ---- trivariate Normal of the baseline location, log(scale) and 5 * atanh(lambda / 5) of each class (the
          //// ---- chosen cutoffs then unused):
          ////
          int<lower=0, upper=1> use_converted_Se_Sp_prior;
          array[n_index_tests, 2] vector[3] prior_converted_mean;
          array[n_index_tests, 2] vector<lower=0.0>[3] prior_converted_SD;
          array[n_index_tests, 2] matrix[3, 3] prior_converted_L_Omega;
          ////
          //// ---- The Se / Sp prior of each test made from the chosen cutoffs and their Normals: the one-hill law of the
          //// ---- baseline location, log(scale) and 5 * atanh(lambda / 5) of each class, taken as a transform of 3
          //// ---- standard Normals held in the places of the two intercepts and lambda:
          ////
          int<lower=0, upper=1> use_one_hill_Se_Sp_prior;
          array[n_index_tests, 2] vector[3] prior_one_hill_mean;
          array[n_index_tests, 2] vector<lower=0.0>[3] prior_one_hill_SD;
          array[n_index_tests, 2] matrix[3, 3] prior_one_hill_L_Omega;
          array[n_index_tests, 2] vector[3] prior_one_hill_skew;
          array[n_index_tests, 2] vector[3] prior_one_hill_log_tail;
          array[n_index_tests, 2] vector[2] prior_one_hill_bend;
          ////
          int hetero_sigma;
          int compound_symmetry;
          ////
          array[n_studies] int<lower=0, upper=1> K_fold_CV_indicator;
}

transformed data {
          ////
          int n_covariates_max = max(max(n_covariates_nd), max(n_covariates_d));
          ////
          if (use_one_hill_Se_Sp_prior == 1 && (use_Se_Sp_prior == 0 || use_converted_Se_Sp_prior == 1 || softplus == 1)) {
               reject("The one-hill Se / Sp prior needs use_Se_Sp_prior = 1, use_converted_Se_Sp_prior = 0 and softplus = 0");
          }
          ////
          //// ---- One cutoff replaces location; multiple cutoffs also replace scale:
          ////
          if (use_Se_Sp_prior == 1) {
               if (Se_Sp_prior_type == 3) {
                    reject("Jones direct priors support type 1 (Dirichlet), 2 (Beta) or 4 (link-scale Normal)");
               }
               if (use_probit_link != 0 && use_probit_link != 1) reject("use_probit_link must be 0 or 1");
               for (t in 1:n_index_tests) {
                    for (c in 1:2) {
                         if (n_chosen_cutoffs[t, c] > 0) {
                              if (c == 1 && baseline_case_nd[t][1] == 0.0) {
                                   reject("baseline_case_nd[1] must not be 0: t = ", t);
                              }
                              if (c == 2 && baseline_case_d[t][1] == 0.0) {
                                   reject("baseline_case_d[1] must not be 0: t = ", t);
                              }
                              for (j in 1:n_chosen_cutoffs[t, c]) {
                                   if (chosen_cutoffs[t, c, j] > n_thr[t]) {
                                        reject("chosen_cutoffs above n_thr[t]: t = ", t, ", c = ", c);
                                   }
                                   if (j > 1) {
                                        if (chosen_cutoffs[t, c, j] <= chosen_cutoffs[t, c, j - 1]) {
                                             reject("Chosen cutoffs must rise: t = ", t, ", c = ", c);
                                        }
                                        if (cts_thr_values[t][chosen_cutoffs[t, c, j]] <=
                                            cts_thr_values[t][chosen_cutoffs[t, c, j - 1]]) {
                                             reject("Chosen threshold values must rise: t = ", t, ", c = ", c);
                                        }
                                   }
                                   if (Se_Sp_prior_type == 1 &&
                                       min(prior_Se_Sp_dirichlet_A[t, c][1:(n_chosen_cutoffs[t, c] + 1)]) <= 0.0) {
                                        reject("Dirichlet weights must be positive: t = ", t, ", c = ", c);
                                   }
                                   if (Se_Sp_prior_type == 2 &&
                                       min(prior_Se_Sp_beta[t, c][j, ]) <= 0.0) {
                                        reject("Beta shapes must be positive: t = ", t, ", c = ", c);
                                   }
                                   if (Se_Sp_prior_type == 4 &&
                                       prior_Se_Sp_link_mean_SD[t, c][j, 2] <= 0.0) {
                                        reject("The link-scale prior SD must be positive: t = ", t, ", c = ", c);
                                   }
                              }
                         }
                    }
               }
          }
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
          int n_total_C_if_fixed = sum(n_thr); // total # of fixed-effect cutpoints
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
              n_total_study_thresh += n_studies * n_thr[t];
          }
          ////
          int n_total_comparisons = 0;
          for (t1 in 1:(n_index_tests - 1)) {
              for (t2 in (t1 + 1):n_index_tests) {
                  n_total_comparisons += n_thr[t1] * n_thr[t2];
              }
          }
          ////
          //// ---- Every reported cutpoint of each study (with the test, and counted in the cross-validation) and
          ////      class has its index:
          ////
          for (t in 1:n_index_tests) {
                for (c in 1:2) {
                      for (s in 1:n_studies) {
                            if ((indicator_index_test_in_study[s, t] == 1) && (K_fold_CV_indicator[s] == 1)) {
                                  for (cut_i in 1:n_obs_cutpoints[t, s]) {
                                        int k = cutpoint_index[t, c, s, cut_i + 1];
                                        if (k < 1) reject("a reported cutpoint without its index: test ",
                                                          t, ", class ", c, ", study ", s,
                                                          ", reported cutpoint ", cut_i);
                                  }
                            }
                      }
                }
          }
          ////
          //// ---- the thresholds of each test shifted to be positive, and their logs (for the Box-Cox transform of the
          //// ---- cutpoints):
          ////
          array[n_index_tests] vector[n_thr_max] cts_thr_shifted_data = cts_thr_values;
          array[n_index_tests] vector[n_thr_max] log_of_cts_thr_shifted_data = rep_array(rep_vector(0.0, n_thr_max), n_index_tests);
          for (t in 1:n_index_tests) {
                real min_of_cts_thr_values_t = min(cts_thr_values[t][1:n_thr[t]]);
                cts_thr_shifted_data[t][1:n_thr[t]] = cts_thr_values[t][1:n_thr[t]] +
                                                      ((min_of_cts_thr_values_t <= 0) ? abs(min_of_cts_thr_values_t) + 1.0 : 0.0);
                log_of_cts_thr_shifted_data[t][1:n_thr[t]] = nico_log(cts_thr_shifted_data[t][1:n_thr[t]]);
          }
}


parameters {
          array[n_index_tests] matrix[2, n_covariates_max] beta_mu;   
          array[n_index_tests] matrix[2, n_covariates_max] raw_scale_mu; 
          ////
          array[2] vector<lower=-5.0, upper=5.0>[n_index_tests] lambda;
          ////
          //// ---- "NMA" params:
          ////
          // vector<lower=0.0>[2] beta_sigma; 
          vector[2] log_beta_sigma_MU;
          vector<lower=0.0>[2] log_beta_sigma_SD;
          matrix[n_index_tests, 2] log_beta_sigma_z;
          ////
          matrix<lower=0.0>[n_index_tests, 2] beta_tau_raw;
          ////
          array[n_index_tests] matrix[n_studies, 2] beta_eta_z;  
          array[n_index_tests] matrix[n_studies, 2] beta_delta_z; 
          ////
          // vector<lower=0.0>[2] raw_scale_sigma;
          vector[2] log_raw_scale_sigma_MU;
          vector<lower=0.0>[2] log_raw_scale_sigma_SD;
          matrix[n_index_tests, 2] log_raw_scale_sigma_z;
          ////
          matrix<lower=0.0>[n_index_tests, 2] raw_scale_tau_raw;
          ////
          array[n_index_tests] matrix[n_studies, 2] raw_scale_eta_z;
          array[n_index_tests] matrix[n_studies, 2] raw_scale_delta_z;
          ////
          //// ---- Between-study corr's:
          ////
          real<lower=beta_corr_lb, upper=beta_corr_ub> beta_corr;       //// between-study corr (possibly restricted)
          real<lower=raw_scale_corr_lb, upper=raw_scale_corr_ub> raw_scale_corr;  //// between-study corr (possibly restricted)
}


transformed parameters {
          ////
          //// ---- Locations, raw scales and lambda of each test: the parameters themselves, or (one-hill Se / Sp prior)
          //// ---- the baseline location, log(scale) and lambda of each class as the transform of its 3 standard Normals:
          ////
          array[n_index_tests] matrix[2, n_covariates_max] beta_mu_transformed = beta_mu;
          array[n_index_tests] matrix[2, n_covariates_max] raw_scale_mu_transformed = raw_scale_mu;
          array[2] vector[n_index_tests] lambda_transformed = lambda;
          if (use_one_hill_Se_Sp_prior == 1) {
               for (t in 1:n_index_tests) {
                    for (c in 1:2) {
                         int n_covariates_c = (c == 1) ? n_covariates_nd[t] : n_covariates_d[t];
                         vector[n_covariates_c] baseline = (c == 1) ? baseline_case_nd[t][1:n_covariates_c] :
                                                                      baseline_case_d[t][1:n_covariates_c];
                         real location_of_the_other_covariates = 0.0;
                         real raw_scale_of_the_other_covariates = 0.0;
                         if (n_covariates_c > 1) {
                              location_of_the_other_covariates = dot_product(baseline[2:n_covariates_c],
                                                                             to_vector(beta_mu[t][c, 2:n_covariates_c]));
                              raw_scale_of_the_other_covariates = dot_product(baseline[2:n_covariates_c],
                                                                              to_vector(raw_scale_mu[t][c, 2:n_covariates_c]));
                         }
                         if (Se_Sp_prior_type == 4 && n_chosen_cutoffs[t, c] > 0) {
                              real rho_23 = dot_product(to_vector(prior_one_hill_L_Omega[t, c][2, 1:3]),
                                                        to_vector(prior_one_hill_L_Omega[t, c][3, 1:3]));
                              real s_23 = sqrt(fmax(1e-12, 1.0 - square(rho_23)));
                              real x2_corr = raw_scale_mu[t][c, 1];
                              real x3_raw  = 5.0 * nico_atanh(lambda[c][t] / 5.0);
                              real x3_corr = rho_23 * x2_corr + s_23 * x3_raw;
                              real v_2 = prior_one_hill_mean[t, c][2] + prior_one_hill_SD[t, c][2] * nico_sinh(nico_exp(prior_one_hill_log_tail[t, c][2]) * nico_asinh(x2_corr) + prior_one_hill_skew[t, c][2]);
                              real v_3 = prior_one_hill_mean[t, c][3] + prior_one_hill_SD[t, c][3] * nico_sinh(nico_exp(prior_one_hill_log_tail[t, c][3]) * nico_asinh(x3_corr) + prior_one_hill_skew[t, c][3]);
                              raw_scale_mu_transformed[t][c, 1] = (v_2 - raw_scale_of_the_other_covariates) / baseline[1];
                              lambda_transformed[c][t] = 5.0 * nico_tanh(v_3 / 5.0);
                         } else {
                              vector[3] x_raw = [beta_mu[t][c, 1], raw_scale_mu[t][c, 1], 5.0 * nico_atanh(lambda[c][t] / 5.0)]';
                              vector[3] x_correlated = prior_one_hill_L_Omega[t, c] * x_raw;
                              vector[3] v = prior_one_hill_mean[t, c] + prior_one_hill_SD[t, c] .* nico_sinh(nico_exp(prior_one_hill_log_tail[t, c]) .* nico_asinh(x_correlated) + prior_one_hill_skew[t, c]);
                              v[2] += prior_one_hill_bend[t, c][1] * (square(x_correlated[1]) - 1.0);
                              v[3] += prior_one_hill_bend[t, c][2] * (square(x_correlated[1]) - 1.0);
                              beta_mu_transformed[t][c, 1] = (v[1] - location_of_the_other_covariates) / baseline[1];
                              raw_scale_mu_transformed[t][c, 1] = (v[2] - raw_scale_of_the_other_covariates) / baseline[1];
                              lambda_transformed[c][t] = 5.0 * nico_tanh(v[3] / 5.0);
                         }
                    }
               }
          }
          ////
          matrix<lower=0.0>[n_index_tests, 2] beta_tau;
          matrix<lower=0.0>[n_index_tests, 2] raw_scale_tau;
          if (compound_symmetry) {
              for (t in 1:n_index_tests) {
                for (c in 1:2) {
                   beta_tau[t, c] = beta_tau_raw[1, c];
                   raw_scale_tau[t, c] = raw_scale_tau_raw[1, c];
                }
              }
          } else {
              beta_tau = beta_tau_raw;
              raw_scale_tau = raw_scale_tau_raw;
          }
          ////
          array[n_index_tests] vector[2] log_beta_sigma;
          array[n_index_tests] vector[2] log_raw_scale_sigma;
          array[n_index_tests] vector[2] beta_sigma;
          array[n_index_tests] vector[2] raw_scale_sigma;
          ////
          for (t in 1:n_index_tests) {
             for (c in 1:2) {
               log_beta_sigma[t][c]      = log_beta_sigma_MU[c] + log_beta_sigma_SD[c] * log_beta_sigma_z[t, c];
               log_raw_scale_sigma[t][c] = log_raw_scale_sigma_MU[c] + log_raw_scale_sigma_SD[c] * log_raw_scale_sigma_z[t, c];
               if (hetero_sigma) {
                    beta_sigma[t][c] = nico_exp(log_beta_sigma[t][c]);
                    raw_scale_sigma[t][c] = nico_exp(log_raw_scale_sigma[t][c]);
               } else {
                    beta_sigma[t][c] = nico_exp(log_beta_sigma[1][c]);
                    raw_scale_sigma[t][c] = nico_exp(log_raw_scale_sigma[1][c]);
               }
             }
          }
          ////
          //// ---- Construct simple 2x2 (bivariate) between-study corr matrices:
          ////
          cholesky_factor_corr[2] beta_L_Omega = make_bivariate_L_Omega(beta_corr);
          cholesky_factor_corr[2] raw_scale_L_Omega = make_bivariate_L_Omega(raw_scale_corr);
          array[n_index_tests] cholesky_factor_cov[2]  beta_L_Sigma;
          array[n_index_tests] cholesky_factor_cov[2]  raw_scale_L_Sigma;
          ////
          for (t in 1:n_index_tests) {
               beta_L_Sigma[t] = diag_pre_multiply(beta_sigma[t], beta_L_Omega);
               raw_scale_L_Sigma[t] = diag_pre_multiply(raw_scale_sigma[t], raw_scale_L_Omega);
          }
          ////
          //// ---- Cutpoint params:
          ////
          array[2] vector[n_total_C_if_fixed] C_vec;  //// Global cutpoints for each test ("staggered" array/matrix using "n_thr[t]" to index correctly)
          ////
          //// ---- Construct cutpoints for each test: log of the shifted thresholds (box_cox == 0), or their Box-Cox from
          //// ---- their logs: expm1(lambda * log(x)) / lambda, log(x) at lambda = 0, and near lambda * log(x) = 0 the
          //// ---- series of expm1(lambda * log(x)) / lambda (whose derivative in lambda is the series
          //// ---- log(x)^2 (1/2 + u/3 + u^2/8 + u^3/30), u = lambda * log(x)):
          ////
          for (t in 1:n_index_tests) {
            for (c in 1:2) {
                  int n_thr_t = n_thr[t];
                  vector[n_thr_t] C_vec_test_t;
                  for (k in 1:n_thr_t) {
                       real lambda_log_x = lambda_transformed[c][t] * log_of_cts_thr_shifted_data[t][k];
                       if (box_cox == 0 || lambda_transformed[c][t] == 0.0) {
                            C_vec_test_t[k] = log_of_cts_thr_shifted_data[t][k];
                       } else if (abs(lambda_transformed[c][t]) < 1e-5 || abs(lambda_log_x) < 1e-4) {
                            C_vec_test_t[k] = log_of_cts_thr_shifted_data[t][k] *
                                              (1.0 + lambda_log_x * (0.5 + lambda_log_x * (1.0 / 6.0 +
                                               lambda_log_x * (1.0 / 24.0 + lambda_log_x / 120.0))));
                       } else {
                            C_vec_test_t[k] = nico_expm1(lambda_log_x) / lambda_transformed[c][t];
                       }
                  }
                  C_vec[c] = update_test_values(C_vec[c], C_vec_test_t, start_index, end_index, t);
            }
          }
          ////
          //// ---- Factorized direct location conditional p_direct(location | shape) of each test for Sets 1 & 2
          //// ---- (Se_Sp_prior_type == 4):
          ////
          if (use_one_hill_Se_Sp_prior == 1 && Se_Sp_prior_type == 4) {
               for (t in 1:n_index_tests) {
                    for (c in 1:2) {
                         if (n_chosen_cutoffs[t, c] > 0) {
                              int n_covariates_c = (c == 1) ? n_covariates_nd[t] : n_covariates_d[t];
                              vector[n_covariates_c] baseline = (c == 1) ? baseline_case_nd[t][1:n_covariates_c] :
                                                                           baseline_case_d[t][1:n_covariates_c];
                              vector[n_thr[t]] C_vec_t = get_test_values(C_vec[c], start_index, end_index, t);
                              real v_2 = dot_product(baseline, to_vector(raw_scale_mu_transformed[t][c, 1:n_covariates_c]));
                              real scale = nico_exp(v_2);
                              real W = 0.0;
                              real num = 0.0;
                              for (j in 1:n_chosen_cutoffs[t, c]) {
                                   real m_j = (c == 1) ? prior_Se_Sp_link_mean_SD[t, c][j, 1] : -prior_Se_Sp_link_mean_SD[t, c][j, 1];
                                   real s_j = prior_Se_Sp_link_mean_SD[t, c][j, 2];
                                   real w_j = 1.0 / square(s_j);
                                   real loc_j = C_vec_t[chosen_cutoffs[t, c, j]] - scale * m_j;
                                   W += w_j;
                                   num += w_j * loc_j;
                              }
                              real loc_mean = num / W;
                              real loc_SD = scale / sqrt(W);
                              real baseline_location = loc_mean + loc_SD * beta_mu[t][c, 1];
                              real location_of_the_other_covariates = (n_covariates_c > 1) ?
                                   dot_product(baseline[2:n_covariates_c], to_vector(beta_mu[t][c, 2:n_covariates_c])) : 0.0;
                              beta_mu_transformed[t][c, 1] = (baseline_location - location_of_the_other_covariates) / baseline[1];
                         }
                    }
               }
          }
          ////
          //// ---- "NMA" params:
          //// ---- Declare Study-level random effects (eta in Nyaga notation) - eta[s, 1:2] ~ multi_normal({0, 0}, Sigma):
          ////
          array[n_index_tests] matrix[n_studies, 2] beta_eta        = init_array_of_matrices(n_studies, 2, n_index_tests, 0.0);
          array[n_index_tests] matrix[n_studies, 2] raw_scale_eta   = init_array_of_matrices(n_studies, 2, n_index_tests, 0.0);
          array[n_index_tests] matrix[n_studies, 2] beta_delta      = init_array_of_matrices(n_studies, 2, n_index_tests, 0.0);
          array[n_index_tests] matrix[n_studies, 2] raw_scale_delta = init_array_of_matrices(n_studies, 2, n_index_tests, 0.0);
          ////
          //// ---- Compute Study-level random effects (eta in Nyaga notation):
          ////
          for (t in 1:n_index_tests) { 
            for (s in 1:n_studies) {
              if (indicator_index_test_in_study[s, t] == 1) {
                 if (hetero_sigma) {
                      beta_eta[t][s, 1:2] = to_row_vector( beta_L_Sigma[t] * to_vector(beta_eta_z[t][s, 1:2]) );
                      raw_scale_eta[t][s, 1:2] = to_row_vector( raw_scale_L_Sigma[t] * to_vector(raw_scale_eta_z[t][s, 1:2]) );
                 } else  {
                      beta_eta[t][s, 1:2] = to_row_vector( beta_L_Sigma[1] * to_vector(beta_eta_z[1][s, 1:2]) );
                      raw_scale_eta[t][s, 1:2] = to_row_vector( raw_scale_L_Sigma[1] * to_vector(raw_scale_eta_z[1][s, 1:2]) );
                 }
              }
            }
          }
          ////
          for (t in 1:n_index_tests) {
              for (c in 1:2) {
                  beta_delta[t][1:n_studies, c]      = beta_tau[t, c]      * beta_delta_z[t][1:n_studies, c];       
                  raw_scale_delta[t][1:n_studies, c] = raw_scale_tau[t, c] * raw_scale_delta_z[t][1:n_studies, c];
              }
          }
          ////
          //// ---- Study-level random effects (after Cholesky decomposition):
          ////
          array[n_index_tests] matrix[n_studies, 2] beta_random;
          array[n_index_tests] matrix[n_studies, 2] raw_scale_random;
          for (t in 1:n_index_tests) {
                for (s in 1:n_studies) {
                     beta_random[t][s, 1:2]      =  beta_delta[t][s, 1:2]      + beta_eta[t][s, 1:2];
                     raw_scale_random[t][s, 1:2] =  raw_scale_delta[t][s, 1:2] + raw_scale_eta[t][s, 1:2];
                }
          }
          ////
          //// ---- Linear predictors for each disease statu + apply covariates for non-diseased and diseased groups:
          ////
          array[n_index_tests] matrix[n_studies, 2] Xbeta; // NOT local
          array[n_index_tests] matrix[n_studies, 2] Xraw_scale; // NOT local
          array[n_index_tests] matrix[n_studies, 2] Xscale; // NOT local
          ////
          for (t in 1:n_index_tests) {
                for (s in 1:n_studies) {
                    if (indicator_index_test_in_study[s, t] == 1) {
                        Xbeta[t][s, 1] = X_nd[t][s, 1:n_covariates_nd[t]] * to_vector(beta_mu_transformed[t][1, 1:n_covariates_nd[t]]) +
                                         beta_random[t][s, 1];
                        Xbeta[t][s, 2] = X_d[t][s, 1:n_covariates_d[t]]   * to_vector(beta_mu_transformed[t][2, 1:n_covariates_d[t]])  +
                                         beta_random[t][s, 2];
                        ////
                        Xraw_scale[t][s, 1] = X_nd[t][s, 1:n_covariates_nd[t]] * to_vector(raw_scale_mu_transformed[t][1, 1:n_covariates_nd[t]]) +
                                              raw_scale_random[t][s, 1];
                        Xraw_scale[t][s, 2] = X_d[t][s, 1:n_covariates_d[t]]   * to_vector(raw_scale_mu_transformed[t][2, 1:n_covariates_d[t]])  +
                                              raw_scale_random[t][s, 2];
                        ////
                        Xscale[t][s, ] = ((softplus == 1) ? softplus_scaled(Xraw_scale[t][s, ]) : nico_exp(Xraw_scale[t][s, ]));  // local
                    }
                }
          }
}


model {
        ////
        //// ---- Priors for between-study SDs and correlations:
        ////
        to_vector(beta_tau) ~ nico_normal(0.0, to_vector(prior_beta_tau_SD));  //// delta_{s, i, t} ~ normal(0, tau_{i, t}):
        beta_L_Omega ~ nico_lkj_corr_cholesky(prior_beta_corr_LKJ);
        ////
        for (c in 1:2) {
            log_beta_sigma_MU[c] ~ nico_normal(-1, 0.50);
            log_beta_sigma_SD[c] ~ nico_normal(0, 0.25);
            // for (t in 1:n_index_tests) {
            //     target += log_beta_sigma[t][c]; //// ??? - J not needed as putting prior on heirarchical components.
            // }
            // beta_sigma_raw[c] ~ normal(0.0, prior_beta_sigma_SD[c]);
        }
        ////
        to_vector(raw_scale_tau) ~ nico_normal(0.0, to_vector(prior_beta_tau_SD));  //// delta_{s, i, t} ~ normal(0, tau_{i, t}):
        raw_scale_L_Omega ~ nico_lkj_corr_cholesky(prior_raw_scale_corr_LKJ);
        ////
        for (c in 1:2) {
            log_raw_scale_sigma_MU[c] ~ nico_normal(-1, 0.50);
            log_raw_scale_sigma_SD[c] ~ nico_normal(0, 0.25);
            // for (t in 1:n_index_tests) {
            //     target += log_beta_sigma[t][c]; //// ??? - J not needed as putting prior on heirarchical components.
            // }
            // beta_sigma_raw[c] ~ normal(0.0, prior_beta_sigma_SD[c]);
        }
        ////
        //// ---- Priors for locations, scales and box-cox parameters of each test, one regime at a time (each
        //// ---- coefficient gets its own prior or the Se / Sp prior in its place, never both):
        ////
        // to_vector(beta_mu)  ~ normal(to_vector(prior_beta_mu_mean), to_vector(prior_beta_mu_SD));
        // to_vector(raw_scale_mu)  ~ normal(to_vector(prior_raw_scale_mu_mean), to_vector(prior_raw_scale_mu_SD));
        if (use_Se_Sp_prior == 1 && use_one_hill_Se_Sp_prior == 1) {
             ////
             //// ---- The one-hill Se / Sp prior: the 3 standard Normals of each test and class replace the priors of the
             //// ---- baseline location, the baseline scale and lambda:
             ////
             for (t in 1:n_index_tests) {
                  for (c in 1:2) {
                       int n_covariates_c = (c == 1) ? n_covariates_nd[t] : n_covariates_d[t];
                       if (n_covariates_c > 1) {
                            beta_mu_transformed[t][c, 2:n_covariates_c] ~ nico_normal(prior_beta_mu_mean[t][c, 2:n_covariates_c],
                                                                                 prior_beta_mu_SD[t][c, 2:n_covariates_c]);
                            raw_scale_mu_transformed[t][c, 2:n_covariates_c] ~ nico_normal(prior_raw_scale_mu_mean[t][c, 2:n_covariates_c],
                                                                                      prior_raw_scale_mu_SD[t][c, 2:n_covariates_c]);
                       }
                       target += nico_normal_lupdf(beta_mu[t][c, 1] | 0, 1) + nico_normal_lupdf(raw_scale_mu[t][c, 1] | 0, 1) +
                                 nico_normal_lupdf(5.0 * nico_atanh(lambda[c][t] / 5.0) | 0, 1);
                       //// (the Jacobian: 5 * atanh(lambda / 5) from the lambda parameter)
                       target += -nico_log1m(square(lambda[c][t] / 5.0));
                  }
             }
        } else if (use_Se_Sp_prior == 1 && use_converted_Se_Sp_prior == 1) {
             ////
             //// ---- The converted Se / Sp prior: the trivariate Normal of (location, log(scale), 5 atanh(lambda / 5)) of
             //// ---- each test and class replaces the priors of the baseline location, the baseline scale and lambda:
             ////
             for (t in 1:n_index_tests) {
                  for (c in 1:2) {
                       int n_covariates_c = (c == 1) ? n_covariates_nd[t] : n_covariates_d[t];
                       if (n_covariates_c > 1) {
                            beta_mu_transformed[t][c, 2:n_covariates_c] ~ nico_normal(prior_beta_mu_mean[t][c, 2:n_covariates_c],
                                                                                 prior_beta_mu_SD[t][c, 2:n_covariates_c]);
                            raw_scale_mu_transformed[t][c, 2:n_covariates_c] ~ nico_normal(prior_raw_scale_mu_mean[t][c, 2:n_covariates_c],
                                                                                      prior_raw_scale_mu_SD[t][c, 2:n_covariates_c]);
                       }
                       vector[n_covariates_c] baseline = (c == 1) ? baseline_case_nd[t][1:n_covariates_c] :
                                                                    baseline_case_d[t][1:n_covariates_c];
                       real location  = dot_product(baseline, to_vector(beta_mu_transformed[t][c, 1:n_covariates_c]));
                       real raw_scale = dot_product(baseline, to_vector(raw_scale_mu_transformed[t][c, 1:n_covariates_c]));
                       ////
                       real scale = (softplus == 1) ? softplus_scaled(raw_scale) : nico_exp(raw_scale);
                       real log_scale_derivative = (softplus == 1) ?
                                                   nico_log_inv_logit(raw_scale) - nico_log(nico_log(2.0)) : raw_scale;
                       vector[3] converted = [location, nico_log(scale), 5.0 * nico_atanh(lambda_transformed[c][t] / 5.0)]';
                       ////
                       target += multi_normal_cholesky_lupdf(converted | prior_converted_mean[t, c],
                                                             diag_pre_multiply(prior_converted_SD[t, c],
                                                                               prior_converted_L_Omega[t, c]));
                       //// (the Jacobian: the two intercepts, log(scale) from the raw scale, 5 * atanh(lambda / 5)
                       ////  from lambda)
                       target += 2.0 * nico_log(abs(baseline[1])) + log_scale_derivative - nico_log(scale) -
                                 nico_log1m(square(lambda_transformed[c][t] / 5.0));
                  }
             }
        } else {
             ////
             //// ---- The direct Se / Sp prior at the chosen cutoffs of each test (one chosen cutoff replaces the prior of
             //// ---- the baseline location; 2 or more also replace those of the baseline scale and lambda), or the
             //// ---- standard priors (use_Se_Sp_prior == 0):
             ////
             for (t in 1:n_index_tests) {
                  for (c in 1:2) {
                       int n_covariates_c = (c == 1) ? n_covariates_nd[t] : n_covariates_d[t];
                       int location_replaced = (use_Se_Sp_prior == 1 && n_chosen_cutoffs[t, c] > 0) ? 1 : 0;
                       int scale_replaced = (use_Se_Sp_prior == 1 && n_chosen_cutoffs[t, c] >= 2) ? 1 : 0;
                       ////
                       //// ---- Priors for locations:
                       ////
                       if (location_replaced == 0) {
                            beta_mu_transformed[t][c, 1:n_covariates_c] ~ nico_normal(prior_beta_mu_mean[t][c, 1:n_covariates_c],
                                                                                 prior_beta_mu_SD[t][c, 1:n_covariates_c]);
                       } else if (n_covariates_c > 1) {
                            beta_mu_transformed[t][c, 2:n_covariates_c] ~ nico_normal(prior_beta_mu_mean[t][c, 2:n_covariates_c],
                                                                                 prior_beta_mu_SD[t][c, 2:n_covariates_c]);
                       }
                       ////
                       //// ---- Priors for scales:
                       ////
                       if (scale_replaced == 0) {
                            raw_scale_mu_transformed[t][c, 1:n_covariates_c] ~ nico_normal(prior_raw_scale_mu_mean[t][c, 1:n_covariates_c],
                                                                                      prior_raw_scale_mu_SD[t][c, 1:n_covariates_c]);
                       } else if (n_covariates_c > 1) {
                            raw_scale_mu_transformed[t][c, 2:n_covariates_c] ~ nico_normal(prior_raw_scale_mu_mean[t][c, 2:n_covariates_c],
                                                                                      prior_raw_scale_mu_SD[t][c, 2:n_covariates_c]);
                       }
                       ////
                       //// ---- The Se / Sp prior at the chosen cutoffs:
                       ////
                       if (location_replaced == 1) {
                            vector[n_covariates_c] baseline = (c == 1) ? baseline_case_nd[t][1:n_covariates_c] :
                                                                         baseline_case_d[t][1:n_covariates_c];
                            real location = dot_product(baseline, to_vector(beta_mu_transformed[t][c, 1:n_covariates_c]));
                            real raw_scale = dot_product(baseline, to_vector(raw_scale_mu_transformed[t][c, 1:n_covariates_c]));
                            real scale = (softplus == 1) ? softplus_scaled(raw_scale) : nico_exp(raw_scale);
                            vector[n_thr[t]] C_vec_t = get_test_values(C_vec[c], start_index, end_index, t);
                            vector[n_chosen_cutoffs[t, c]] C_baseline = (C_vec_t[chosen_cutoffs[t, c, 1:n_chosen_cutoffs[t, c]]] - location) / scale;
                            matrix[n_chosen_cutoffs[t, c], 2] prior_beta_of_this_class =
                                 prior_Se_Sp_beta[t, c][1:n_chosen_cutoffs[t, c], ];
                            matrix[n_chosen_cutoffs[t, c], 2] prior_link_mean_SD_of_this_class =
                                 prior_Se_Sp_link_mean_SD[t, c][1:n_chosen_cutoffs[t, c], ];
                            if (c == 2) {
                                 prior_link_mean_SD_of_this_class[, 1] = -prior_link_mean_SD_of_this_class[, 1];
                                 if (Se_Sp_prior_type == 2) {
                                      prior_beta_of_this_class = append_col(prior_beta_of_this_class[, 2],
                                                                            prior_beta_of_this_class[, 1]);
                                 }
                            }
                            target += Se_Sp_prior_at_chosen_cutoffs_lupdf(
                                      C_baseline | Se_Sp_prior_type,
                                      prior_Se_Sp_dirichlet_A[t, c][1:(n_chosen_cutoffs[t, c] + 1)],
                                      prior_beta_of_this_class, prior_link_mean_SD_of_this_class, use_probit_link);
                            target += nico_log(abs(baseline[1])) - nico_log(scale);
                            if (scale_replaced == 1) {
                                 real log_scale_derivative = (softplus == 1) ?
                                       nico_log_inv_logit(raw_scale) - nico_log(nico_log(2.0)) : raw_scale;
                                 real C_gap = C_vec_t[chosen_cutoffs[t, c, 2]] - C_vec_t[chosen_cutoffs[t, c, 1]];
                                 target += nico_log(abs(baseline[1])) + nico_log(C_gap) +
                                           log_scale_derivative - 2.0 * nico_log(scale);
                                 ////
                                 //// ---- Lambda has no prior of its own: between the chosen cutoffs, the flat Dirichlet(1, ..., 1)
                                 //// ---- prior as close as the Box-Cox curve allows. With 2 chosen cutoffs: the length, along
                                 //// ---- lambda, of the curve of the probabilities of all categories, the chosen cutoffs held;
                                 //// ---- with 3 or more: the Jacobian of the third chosen cutoff with respect to lambda:
                                 ////
                                 if (box_cox == 1) {
                                      int k_1 = chosen_cutoffs[t, c, 1];
                                      int k_2 = chosen_cutoffs[t, c, 2];
                                      real lambda_t = lambda_transformed[c][t];
                                      vector[n_thr[t]] dB_dlambda;
                                      for (k in 1:n_thr[t]) {
                                           real log_x = log_of_cts_thr_shifted_data[t][k];
                                           dB_dlambda[k] = (abs(lambda_t) < 1e-4) ?
                                                           0.5 * square(log_x) + lambda_t * pow(log_x, 3.0) / 3.0 :
                                                           (nico_exp(lambda_t * log_x) * (lambda_t * log_x - 1.0) + 1.0) /
                                                           square(lambda_t);
                                      }
                                      real B_gap = C_vec_t[k_2] - C_vec_t[k_1];
                                      vector[n_thr[t]] d_rho_d_lambda = ((dB_dlambda - dB_dlambda[k_1]) * B_gap -
                                                                         (C_vec_t - C_vec_t[k_1]) *
                                                                         (dB_dlambda[k_2] - dB_dlambda[k_1])) / square(B_gap);
                                      real log_z_gap = nico_log(C_baseline[2] - C_baseline[1]);
                                      if (n_chosen_cutoffs[t, c] == 2) {
                                           vector[n_thr[t]] z = (C_vec_t - location) / scale;
                                           vector[n_thr[t]] f_of_z = (use_probit_link == 1) ?
                                                                     nico_exp(-0.5 * square(z) - 0.9189385332046728) :
                                                                     nico_inv_logit(z) .* nico_inv_logit(-z);
                                           vector[n_thr[t]] dP_dlambda = f_of_z .* d_rho_d_lambda;
                                           dP_dlambda[k_1] = 0.0;
                                           dP_dlambda[k_2] = 0.0;
                                           vector[n_thr[t] + 1] d_increments = append_row(dP_dlambda, 0.0) -
                                                                               append_row(0.0, dP_dlambda);
                                           target += log_z_gap + 0.5 * nico_log(dot_self(d_increments));
                                      } else {
                                           target += log_z_gap + nico_log(abs(d_rho_d_lambda[chosen_cutoffs[t, c, 3]]));
                                      }
                                 }
                            }
                       }
                       ////
                       //// ---- Prior for box-cox parameters (only where the Se / Sp prior does not set lambda: no Box-Cox,
                       //// ---- no Se / Sp prior, or fewer than 2 chosen cutoffs):
                       ////
                       if (box_cox == 0 || scale_replaced == 0) {
                            lambda_transformed[c][t] ~ nico_normal(prior_boxcox_lambda_mean[c][t], prior_boxcox_lambda_SD[c][t]);
                       }
                  }
             }
        }
        ////
        target += nico_normal_lupdf(to_vector(log_beta_sigma_z) | 0, 1);
        target += nico_normal_lupdf(to_vector(log_raw_scale_sigma_z) | 0, 1);
        ////
        for (t in 1:n_index_tests) {
            target += nico_normal_lupdf(to_vector(beta_eta_z[t]) | 0, 1);   
            target += nico_normal_lupdf(to_vector(raw_scale_eta_z[t]) | 0, 1);   
            ////
            target += nico_normal_lupdf(to_vector(beta_delta_z[t]) | 0, 1);   
            target += nico_normal_lupdf(to_vector(raw_scale_delta_z[t]) | 0, 1); 
        }
        ////
        //// ---- Log-likelihood:
        ////
        {
              for (t in 1:n_index_tests) { 
                    ////
                    array[2] vector[n_thr[t]] C_vec_t;
                    for (c in 1:2) {
                        vector[n_thr[t]] C_vec_t_given_c = get_test_values(C_vec[c], start_index, end_index, t);
                        C_vec_t[c] = C_vec_t_given_c;
                    }
                    ////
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
          ////
          //// ---- Compute between-study variance-covariance matrices:
          ////
          corr_matrix[2] beta_Omega      = multiply_lower_tri_self_transpose(beta_L_Omega);
          corr_matrix[2] raw_scale_Omega = multiply_lower_tri_self_transpose(raw_scale_L_Omega);
          array[n_index_tests] matrix[2, 2] beta_Sigma;
          array[n_index_tests] matrix[2, 2] raw_scale_Sigma;
          for (t in 1:n_index_tests) {
              beta_Sigma[t]      = multiply_lower_tri_self_transpose(beta_L_Sigma[t]);
              raw_scale_Sigma[t] = multiply_lower_tri_self_transpose(raw_scale_L_Sigma[t]);
          }
          ////
          //// ---- Calculate summary accuracy for each test - "baseline" covariate values:
          ////
          array[n_index_tests] real Xbeta_baseline_nd;
          array[n_index_tests] real Xbeta_baseline_d;
          array[n_index_tests] real Xraw_scale_baseline_nd;
          array[n_index_tests] real Xraw_scale_baseline_d;
          array[n_index_tests] real scale_nd_baseline;
          array[n_index_tests] real scale_d_baseline;
          ////
          for (t in 1:n_index_tests) {
              Xbeta_baseline_nd[t] = dot_product( baseline_case_nd[t][1:n_covariates_nd[t]], 
                                                  to_vector(beta_mu_transformed[t][1, 1:n_covariates_nd[t]]));
              Xbeta_baseline_d[t] = dot_product( baseline_case_d[t][1:n_covariates_d[t]], 
                                                 to_vector(beta_mu_transformed[t][2, 1:n_covariates_d[t]]));
              ////
              Xraw_scale_baseline_nd[t] = dot_product( baseline_case_nd[t][1:n_covariates_nd[t]], 
                                                       to_vector(raw_scale_mu_transformed[t][1, 1:n_covariates_nd[t]]));
              Xraw_scale_baseline_d[t] = dot_product( baseline_case_d[t][1:n_covariates_d[t]], 
                                                      to_vector(raw_scale_mu_transformed[t][2, 1:n_covariates_d[t]]));
              ////
              scale_nd_baseline[t] = ((softplus == 1) ? 
                                     softplus_scaled(Xraw_scale_baseline_nd[t]) : nico_exp(Xraw_scale_baseline_nd[t]));
              scale_d_baseline[t] = ((softplus == 1) ? 
                                    softplus_scaled(Xraw_scale_baseline_d[t]) : nico_exp(Xraw_scale_baseline_d[t]));
          }
          ////
          //// ---- Calculate baseline Se/Sp for each test:
          ////
          array[n_index_tests] vector[n_thr_max] Fp_baseline;
          array[n_index_tests] vector[n_thr_max] Sp_baseline;
          array[n_index_tests] vector[n_thr_max] Se_baseline;
          ////
          for (t in 1:n_index_tests) {
              //// Initialize with -1 for unused thresholds
              Fp_baseline[t] = rep_vector(-1.0, n_thr_max);
              Sp_baseline[t] = rep_vector(-1.0, n_thr_max);
              Se_baseline[t] = rep_vector(-1.0, n_thr_max);
              
              //// Calculate for actual thresholds
              vector[n_thr[t]] C_vec_t_nd = get_test_values(C_vec[1], start_index, end_index, t);
              vector[n_thr[t]] C_vec_t_d  = get_test_values(C_vec[2], start_index, end_index, t);
              
              for (k in 1:n_thr[t]) {
                  Fp_baseline[t][k] = (use_probit_link == 1) ? 
                                      nico_Phi(-(C_vec_t_nd[k] - Xbeta_baseline_nd[t])/scale_nd_baseline[t]) : 
                                      nico_inv_logit(-(C_vec_t_nd[k] - Xbeta_baseline_nd[t])/scale_nd_baseline[t]);
                  Sp_baseline[t][k] = 1.0 - Fp_baseline[t][k];
                  Se_baseline[t][k] = (use_probit_link == 1) ? 
                                      nico_Phi(-(C_vec_t_d[k] - Xbeta_baseline_d[t])/scale_d_baseline[t]) : 
                                      nico_inv_logit(-(C_vec_t_d[k] - Xbeta_baseline_d[t])/scale_d_baseline[t]);
              }
          }
          ////
          //// ---- Calculate predictive accuracy for each test (NMA structure):
          ////
          array[n_index_tests] vector[n_thr_max] Fp_baseline_pred;
          array[n_index_tests] vector[n_thr_max] Sp_baseline_pred;
          array[n_index_tests] vector[n_thr_max] Se_baseline_pred;
          ////
          for (t in 1:n_index_tests) {
              //// ---- Draw shared study-level effects
              vector[2] beta_eta_pred      = multi_normal_cholesky_rng(rep_vector(0.0, 2), beta_L_Sigma[t]);
              vector[2] raw_scale_eta_pred = multi_normal_cholesky_rng(rep_vector(0.0, 2), raw_scale_L_Sigma[t]);
              //// ---- Initialize with -1 for unused thresholds
              Fp_baseline_pred[t] = rep_vector(-1.0, n_thr_max);
              Sp_baseline_pred[t] = rep_vector(-1.0, n_thr_max);
              Se_baseline_pred[t] = rep_vector(-1.0, n_thr_max);
              //// ---- Draw test-specific deviations
              real beta_delta_pred_nd = nico_normal_rng(0.0, beta_tau[t, 1]);
              real beta_delta_pred_d  = nico_normal_rng(0.0, beta_tau[t, 2]);
              real raw_scale_delta_pred_nd = nico_normal_rng(0.0, raw_scale_tau[t, 1]);
              real raw_scale_delta_pred_d  = nico_normal_rng(0.0, raw_scale_tau[t, 2]);
              //// ---- Combine to get predictive values
              real Xbeta_baseline_pred_nd = Xbeta_baseline_nd[t] + beta_eta_pred[1] + beta_delta_pred_nd;
              real Xbeta_baseline_pred_d  = Xbeta_baseline_d[t]  + beta_eta_pred[2] + beta_delta_pred_d;
              ////
              real Xraw_scale_baseline_pred_nd = Xraw_scale_baseline_nd[t] + raw_scale_eta_pred[1] + raw_scale_delta_pred_nd;
              real Xraw_scale_baseline_pred_d  = Xraw_scale_baseline_d[t]  + raw_scale_eta_pred[2] + raw_scale_delta_pred_d;
              ////
              real scale_nd_baseline_pred = ((softplus == 1) ? 
                                            softplus_scaled(Xraw_scale_baseline_pred_nd) : nico_exp(Xraw_scale_baseline_pred_nd));
              real scale_d_baseline_pred  = ((softplus == 1) ? 
                                            softplus_scaled(Xraw_scale_baseline_pred_d)  : nico_exp(Xraw_scale_baseline_pred_d));
              //// ---- Calculate predictive Se/Sp
              vector[n_thr[t]] C_vec_t_nd = get_test_values(C_vec[1], start_index, end_index, t);
              vector[n_thr[t]] C_vec_t_d  = get_test_values(C_vec[2], start_index, end_index, t);
              ////
              for (k in 1:n_thr[t]) {
                  Fp_baseline_pred[t][k] = (use_probit_link == 1) ? 
                                           nico_Phi(-(C_vec_t_nd[k] - Xbeta_baseline_pred_nd)/scale_nd_baseline_pred) : 
                                           nico_inv_logit(-(C_vec_t_nd[k] - Xbeta_baseline_pred_nd)/scale_nd_baseline_pred);
                  Sp_baseline_pred[t][k] = 1.0 - Fp_baseline_pred[t][k];
                  Se_baseline_pred[t][k] = (use_probit_link == 1) ? 
                                           nico_Phi(-(C_vec_t_d[k]  - Xbeta_baseline_pred_d)/scale_d_baseline_pred)   : 
                                           nico_inv_logit(-(C_vec_t_d[k]  - Xbeta_baseline_pred_d)/scale_d_baseline_pred);
              }
          }
          ////
          //// ---- Log-lik + study-specific accuracy computation:
          ////
          vector[n_total_study_thresh] fp_flat = rep_vector(-1.0, n_total_study_thresh); // global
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
              for (t in 1:n_index_tests) {
                  array[2] vector[n_thr[t]] C_vec_t_dummy;
                  for (c in 1:2) {
                      vector[n_thr[t]] C_vec_t = get_test_values(C_vec[c], start_index, end_index, t);
                      C_vec_t_dummy[c] = C_vec_t;
                  }
                  ////
                  array[2] matrix[n_studies, n_thr[t]] latent_surv_t = map_latent_surv_to_fixed_hetero_C(
                                                                       C_vec_t_dummy, Xbeta[t], Xscale[t], n_studies,
                                                                       n_obs_cutpoints[t, ], cutpoint_index[t, ]);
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
                  int flat_idx = 1;
                  for (s in 1:n_studies) {
                      for (k in 1:n_thr[t]) {
                          ////
                          fp_flat[flat_idx] = surv_prob[1][s, k];
                          sp_flat[flat_idx] = 1.0 - fp_flat[flat_idx];
                          se_flat[flat_idx] = surv_prob[2][s, k];
                          ////
                          flat_idx += 1;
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
          array[n_index_tests] vector[2] total_SD_raw_scale;
          ////
          for (t in 1:n_index_tests) {
            for (c in 1:2) {
              total_SD_beta[t][c]      = sqrt(square(beta_sigma[t][c]) + square(beta_tau[t, c]));
              total_SD_raw_scale[t][c] = sqrt(square(raw_scale_sigma[t][c]) + square(raw_scale_tau[t, c]));
            }
          }
          ////
          //// Proportion of variance explained by test-specific component
          array[n_index_tests] vector[2] prop_test_SD_beta;
          array[n_index_tests] vector[2] prop_test_SD_raw_scale;
          ////
          for (t in 1:n_index_tests) {
            for (c in 1:2) {
               prop_test_SD_beta[t][c]      = beta_tau[t, c] / total_SD_beta[t][c];
               prop_test_SD_raw_scale[t][c] = raw_scale_tau[t, c] / total_SD_raw_scale[t][c];
            }
          }
          //// Estimate of "total_SD_inc_C":
          array[n_index_tests] vector[2] total_SD_inc_C;
          ////
          for (t in 1:n_index_tests) {
            for (c in 1:2) {
              ////
              //// Baseline scale
              real scale_baseline = (c == 1) ? scale_nd_baseline[t] : scale_d_baseline[t];
              ////
              //// SD on latent scale from location parameters
              real latent_SD_from_location = total_SD_beta[t][c] / scale_baseline;
              ////
              //// Approximate CV of scale (SD on log scale ≈ CV on original scale for small SD)
              real scale_relative_SD = total_SD_raw_scale[t][c];
              ////
              //// First-order approximation: multiply by (1 + CV²)^0.5
              total_SD_inc_C[t][c] = latent_SD_from_location * sqrt(1 + square(scale_relative_SD));
            }
          }
          ////
          matrix[n_index_tests, n_index_tests] rho12;
          array[2] matrix[n_index_tests, n_index_tests] rho;
          {
             array[3, 2] matrix[n_index_tests, n_index_tests] outs = compute_Nyaga_NMA_summaries_hetero_SDs(
                                                                     n_index_tests, beta_tau, beta_Sigma, beta_Omega);
             rho12 = outs[3, 1];
             rho   = outs[2, ];
          }
          ////
          //// ---- AUC computation for each test: ----------------------------------------------------------------------
          ////
          vector[n_index_tests] AUC;
          ////
          for (t in 1:n_index_tests) {
              //// Initialize AUC
              AUC[t] = 0.0;
              ////
              //// We need to add points (0,0) and (1,1) to complete the ROC curve
              //// Create extended arrays with these points
              ////
              int n_points = n_thr[t] + 2;
              vector[n_points] FPR; // False Positive Rate = 1 - Specificity
              vector[n_points] TPR; // True Positive Rate = Sensitivity
              ////
              //// Add (0,0) point
              ////
              FPR[1] = 0.0;
              TPR[1] = 0.0;
              ////
              //// Add actual threshold points
              ////
              for (k in 1:n_thr[t]) {
                  FPR[k+1] = 1.0 - Sp_baseline[t][k];  // FPR = 1 - Specificity
                  TPR[k+1] = Se_baseline[t][k];         // TPR = Sensitivity
              }
              ////
              //// Add (1,1) point
              ////
              FPR[n_points] = 1.0;
              TPR[n_points] = 1.0;
              ////
              //// Sort by FPR (in case thresholds aren't ordered by FPR)
              //// Simple bubble sort since n_points is typically small
              ////
              for (i in 1:(n_points-1)) {
                  for (j in 1:(n_points-i)) {
                      if (FPR[j] > FPR[j+1]) {
                          // Swap FPR
                          real temp_fpr = FPR[j];
                          FPR[j] = FPR[j+1];
                          FPR[j+1] = temp_fpr;
                          // Swap TPR
                          real temp_tpr = TPR[j];
                          TPR[j] = TPR[j+1];
                          TPR[j+1] = temp_tpr;
                      }
                  }
              }
              ////
              //// Calculate AUC using trapezoidal rule
              ////
              for (i in 1:(n_points-1)) {
                  AUC[t] += 0.5 * (TPR[i] + TPR[i+1]) * (FPR[i+1] - FPR[i]);
              }
          }
          ////
          //// ---- Predictive AUC (accounting for uncertainty) ----
          ////
          vector[n_index_tests] AUC_pred;
          ////
          for (t in 1:n_index_tests) {
              AUC_pred[t] = 0.0;
              ////
              int n_points = n_thr[t] + 2;
              vector[n_points] FPR_pred;
              vector[n_points] TPR_pred;
              ////
              FPR_pred[1] = 0.0;
              TPR_pred[1] = 0.0;
              ////
              for (k in 1:n_thr[t]) {
                  FPR_pred[k+1] = 1.0 - Sp_baseline_pred[t][k];
                  TPR_pred[k+1] = Se_baseline_pred[t][k];
              }
              ////
              FPR_pred[n_points] = 1.0;
              TPR_pred[n_points] = 1.0;
              ////
              //// Sort by FPR
              ////
              for (i in 1:(n_points-1)) {
                  for (j in 1:(n_points-i)) {
                      if (FPR_pred[j] > FPR_pred[j+1]) {
                          real temp_fpr = FPR_pred[j];
                          FPR_pred[j] = FPR_pred[j+1];
                          FPR_pred[j+1] = temp_fpr;
                          real temp_tpr = TPR_pred[j];
                          TPR_pred[j] = TPR_pred[j+1];
                          TPR_pred[j+1] = temp_tpr;
                      }
                  }
              }
              ////
              //// Calculate AUC
              ////
              for (i in 1:(n_points-1)) {
                  AUC_pred[t] += 0.5 * (TPR_pred[i] + TPR_pred[i+1]) * (FPR_pred[i+1] - FPR_pred[i]);
              }
          }
          ////
          //// ---- Pairwise AUC differences ----
          ////
          //// ---- Flatten these too to avoid waste
          ////
          vector[n_test_pairs] AUC_diff;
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





