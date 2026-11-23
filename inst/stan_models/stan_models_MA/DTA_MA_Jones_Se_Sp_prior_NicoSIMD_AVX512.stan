// NicoSIMD_AVX512 version of DTA_MA_Jones_Se_Sp_prior.stan written by NicoStan (source model md5 d09f883c152733dcdaef3497e64a5156; NicoSIMD declarations md5 e66ff8ff811e3e63c41449d24ec30a8b; writer implementation md5 6bb75965331afdf55944ee465bfac0dc)
// NicoSIMD functions used: exp, log, log1m, log1p_exp, log1m_exp, inv_logit, log_inv_logit, Phi, inv_Phi, tanh, logit, log1m_inv_logit, expm1, normal, lgamma, beta, dirichlet, lkj_corr_cholesky, sinh, asinh, atanh, log_diff_exp, std_normal_log_qf, std_normal_lcdf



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
        #include "Stan_fns_Jacobian_NicoSIMD_AVX.stan"
        #include "Stan_fns_model_fit_NicoSIMD_AVX.stan"
}


data {
    
        ////
        //// ---- Data:
        ////
        int<lower=1> n_studies;
        int<lower=1> n_thr;
        array[n_studies] int n_obs_cutpoints;
        ////
        array[2, n_studies, n_thr + 1] int x;
        array[2, n_studies, n_thr + 1] int cutpoint_index;
        ////
        vector[n_thr] cts_thr_values; 
        ////
        //// ---- Covariates:
        ////
        int n_covariates_nd;
        int n_covariates_d;
        int n_covariates_max;
        matrix[n_studies, n_covariates_nd] X_nd;
        matrix[n_studies, n_covariates_d]  X_d;
        vector[n_covariates_nd] baseline_case_nd;  // must be user-inputted - e.g. could be {0, 1, 45.3} for 2 binary covariates and 1 cts one (e.g. age)
        vector[n_covariates_d]  baseline_case_d;   // must be user-inputted - e.g. could be {0, 1, 45.3} for 2 binary covariates and 1 cts one (e.g. age)
        ////
        //// ---- Priors for locations ("beta"):
        ////
        matrix[2, n_covariates_max] prior_beta_mu_mean;
        matrix[2, n_covariates_max] prior_beta_mu_SD;  
        vector[2] prior_beta_SD_mean;   
        vector[2] prior_beta_SD_SD;   
        ////
        //// ---- Priors for raw scales: 
        ////
        matrix[2, n_covariates_max] prior_raw_scale_mu_mean;
        matrix[2, n_covariates_max] prior_raw_scale_mu_SD;  
        vector[2] prior_raw_scale_SD_mean; 
        vector[2] prior_raw_scale_SD_SD; 
        //// 
        //// ---- Priors for box-cox ("lambda"):
        ////
        vector[2] prior_boxcox_lambda_mean;
        vector[2] prior_boxcox_lambda_SD;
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
        ////
        //// ---- Direct baseline Sp (class 1) and Se (class 2) priors:
        ////
        int<lower=0, upper=1> use_Se_Sp_prior;
        int<lower=1, upper=4> Se_Sp_prior_type;
        int<lower=0, upper=n_thr> n_chosen_cutoffs_max;
        array[2] int<lower=0, upper=n_chosen_cutoffs_max> n_chosen_cutoffs;
        array[2, n_chosen_cutoffs_max] int<lower=1, upper=n_thr> chosen_cutoffs;
        array[2] vector<lower=0.0>[n_chosen_cutoffs_max + 1] prior_Se_Sp_dirichlet_A;
        array[2] matrix<lower=0.0>[n_chosen_cutoffs_max, 2] prior_Se_Sp_beta;
        array[2] matrix[n_chosen_cutoffs_max, 2] prior_Se_Sp_link_mean_SD;
        ////
        //// ---- The Se / Sp prior converted to the Jones parameters by the prior conversion model: a trivariate
        //// ---- Normal of the baseline location, log(scale) and 5 * atanh(lambda / 5) of each class (the chosen
        //// ---- cutoffs then unused):
        ////
        int<lower=0, upper=1> use_converted_Se_Sp_prior;
        array[2] vector[3] prior_converted_mean;
        array[2] vector<lower=0.0>[3] prior_converted_SD;
        array[2] matrix[3, 3] prior_converted_L_Omega;
        ////
        //// ---- The Se / Sp prior made from the chosen cutoffs and their Normals: the one-hill law of the baseline
        //// ---- location, log(scale) and 5 * atanh(lambda / 5) of each class, taken as a transform of 3 standard
        //// ---- Normals held in the places of the two intercepts and lambda:
        ////
        int<lower=0, upper=1> use_one_hill_Se_Sp_prior;
        array[2] vector[3] prior_one_hill_mean;
        array[2] vector<lower=0.0>[3] prior_one_hill_SD;
        array[2] matrix[3, 3] prior_one_hill_L_Omega;
        array[2] vector[3] prior_one_hill_skew;
        array[2] vector[3] prior_one_hill_log_tail;
        array[2] vector[2] prior_one_hill_bend;
        ////
        //// ---- Other:
        ////
        int<lower=0, upper=1> box_cox;
        int<lower=0, upper=1> softplus;
        int<lower=0, upper=1> log_lik_indicator; //// 1 = compute log_lik_study; 0 = skip it
        ////
        int use_probit_link;
        ////
        array[n_studies] int<lower=0, upper=1> K_fold_CV_indicator;
  
}

transformed data {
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
             for (c in 1:2) {
                  if (n_chosen_cutoffs[c] > 0) {
                       if (c == 1 && baseline_case_nd[1] == 0.0) reject("baseline_case_nd[1] must not be 0");
                       if (c == 2 && baseline_case_d[1] == 0.0) reject("baseline_case_d[1] must not be 0");
                       for (j in 1:n_chosen_cutoffs[c]) {
                            if (j > 1) {
                                 if (chosen_cutoffs[c, j] <= chosen_cutoffs[c, j - 1]) {
                                      reject("Chosen cutoffs must rise");
                                 }
                                 if (cts_thr_values[chosen_cutoffs[c, j]] <=
                                     cts_thr_values[chosen_cutoffs[c, j - 1]]) {
                                      reject("Chosen threshold values must rise");
                                 }
                            }
                            if (Se_Sp_prior_type == 1 &&
                                min(prior_Se_Sp_dirichlet_A[c][1:(n_chosen_cutoffs[c] + 1)]) <= 0.0) {
                                 reject("Dirichlet weights must be positive");
                            }
                            if (Se_Sp_prior_type == 2 &&
                                min(prior_Se_Sp_beta[c][j, ]) <= 0.0) {
                                 reject("Beta shapes must be positive");
                            }
                            if (Se_Sp_prior_type == 4 &&
                                prior_Se_Sp_link_mean_SD[c][j, 2] <= 0.0) {
                                 reject("The link-scale prior SD must be positive");
                            }
                       }
                  }
             }
        }
        ////
        array[2, n_studies, n_thr] int x_2;
        array[2, n_studies] int N_total;
        array[2, n_studies, n_thr] int n;
        ////
        for (s in 1:n_studies) {
              for (c in 1:2) {
                  N_total[c, s] = x[c, s, 1];
                  for (k in 1:n_thr) { 
                     x_2[c, s, k] = x[c, s, k + 1];
                  }
              }
              for (c in 1:2) {
                   n[c, s, 1] = N_total[c, s];
                   for (k in 2:n_obs_cutpoints[s]) {
                              n[c, s, k] = x_2[c, s, k - 1];
                   }
              }
       }
       ////
       //// ---- the thresholds shifted to be positive, and their logs (for the Box-Cox transform of the cutpoints):
       ////
       vector[n_thr] cts_thr_shifted_data = cts_thr_values +
                                            ((min(cts_thr_values) <= 0) ? abs(min(cts_thr_values)) + 1.0 : 0.0);
       vector[n_thr] log_of_cts_thr_shifted_data = nico_log(cts_thr_shifted_data);
}


parameters {
        matrix[2, n_covariates_max] beta_mu;  
        row_vector<lower=0.0>[2] beta_SD;   
        matrix[n_studies, 2] beta_z; //// Study-specific random effects (off-centered parameterisation)
        ////
        matrix[2, n_covariates_max] raw_scale_mu;
        row_vector<lower=0.0>[2] raw_scale_SD;
        matrix[n_studies, 2] raw_scale_z; //// Study-specific random effects (off-centered parameterisation)
        ////
        real<lower=beta_corr_lb, upper=beta_corr_ub> beta_corr;  //// between-study corr (possibly restricted)
        real<lower=raw_scale_corr_lb, upper=raw_scale_corr_ub> raw_scale_corr;  //// between-study corr (possibly restricted)
        ////
        vector<lower=-5.0, upper=5.0>[2] lambda; //// box-cox params
}


transformed parameters {
        ////
        //// ---- Locations, raw scales and lambda: the parameters themselves, or (one-hill Se / Sp prior) the baseline
        //// ---- location, log(scale) and lambda of each class as the transform of its 3 standard Normals:
        ////
        matrix[2, n_covariates_max] beta_mu_transformed = beta_mu;
        matrix[2, n_covariates_max] raw_scale_mu_transformed = raw_scale_mu;
        vector[2] lambda_transformed = lambda;
        if (use_one_hill_Se_Sp_prior == 1) {
             for (c in 1:2) {
                  int n_covariates_c = (c == 1) ? n_covariates_nd : n_covariates_d;
                  vector[n_covariates_c] baseline = (c == 1) ? baseline_case_nd : baseline_case_d;
                  real location_of_the_other_covariates = 0.0;
                  real raw_scale_of_the_other_covariates = 0.0;
                  if (n_covariates_c > 1) {
                       location_of_the_other_covariates = dot_product(baseline[2:n_covariates_c],
                                                                      to_vector(beta_mu[c, 2:n_covariates_c]));
                       raw_scale_of_the_other_covariates = dot_product(baseline[2:n_covariates_c],
                                                                       to_vector(raw_scale_mu[c, 2:n_covariates_c]));
                  }
                  if (Se_Sp_prior_type == 4 && n_chosen_cutoffs[c] > 0) {
                       real rho_23 = dot_product(to_vector(prior_one_hill_L_Omega[c][2, 1:3]),
                                                 to_vector(prior_one_hill_L_Omega[c][3, 1:3]));
                       real s_23 = sqrt(fmax(1e-12, 1.0 - square(rho_23)));
                       real x2_corr = raw_scale_mu[c, 1];
                       real x3_raw  = 5.0 * nico_atanh(lambda[c] / 5.0);
                       real x3_corr = rho_23 * x2_corr + s_23 * x3_raw;
                       real v_2 = prior_one_hill_mean[c][2] + prior_one_hill_SD[c][2] * nico_sinh(nico_exp(prior_one_hill_log_tail[c][2]) * nico_asinh(x2_corr) + prior_one_hill_skew[c][2]);
                       real v_3 = prior_one_hill_mean[c][3] + prior_one_hill_SD[c][3] * nico_sinh(nico_exp(prior_one_hill_log_tail[c][3]) * nico_asinh(x3_corr) + prior_one_hill_skew[c][3]);
                       raw_scale_mu_transformed[c, 1] = (v_2 - raw_scale_of_the_other_covariates) / baseline[1];
                       lambda_transformed[c] = 5.0 * nico_tanh(v_3 / 5.0);
                  } else {
                       vector[3] x_raw = [beta_mu[c, 1], raw_scale_mu[c, 1], 5.0 * nico_atanh(lambda[c] / 5.0)]';
                       vector[3] x_correlated = prior_one_hill_L_Omega[c] * x_raw;
                       vector[3] v = prior_one_hill_mean[c] + prior_one_hill_SD[c] .* nico_sinh(nico_exp(prior_one_hill_log_tail[c]) .* nico_asinh(x_correlated) + prior_one_hill_skew[c]);
                       v[2] += prior_one_hill_bend[c][1] * (square(x_correlated[1]) - 1.0);
                       v[3] += prior_one_hill_bend[c][2] * (square(x_correlated[1]) - 1.0);
                       beta_mu_transformed[c, 1] = (v[1] - location_of_the_other_covariates) / baseline[1];
                       raw_scale_mu_transformed[c, 1] = (v[2] - raw_scale_of_the_other_covariates) / baseline[1];
                       lambda_transformed[c] = 5.0 * nico_tanh(v[3] / 5.0);
                  }
             }
        }
        ////
        //// ---- Construct simple 2x2 (bivariate) between-study corr matrices:
        ////
        cholesky_factor_corr[2] beta_L_Omega       = make_bivariate_L_Omega(beta_corr);
        cholesky_factor_corr[2] raw_scale_L_Omega  = make_bivariate_L_Omega(raw_scale_corr);
        cholesky_factor_cov[2]  beta_L_Sigma       = diag_pre_multiply(beta_SD, beta_L_Omega);
        cholesky_factor_cov[2]  raw_scale_L_Sigma  = diag_pre_multiply(raw_scale_SD, raw_scale_L_Omega);
        ////
        //// ---- Compute (global) cutpoints using Box-Cox transform and rescale to [-2, +2]:
        ////
        array[2] vector[n_thr] C_raw;  // Unconstrained Box-Cox output
        array[2] vector[n_thr] C;      // Scaled to [-2, +2]
        ////
        //// ---- Box-Cox of the shifted thresholds from their logs: expm1(lambda * log(x)) / lambda, log(x) at
        //// ---- lambda = 0, and near lambda * log(x) = 0 the series of expm1(lambda * log(x)) / lambda (whose
        //// ---- derivative in lambda is the series log(x)^2 (1/2 + u/3 + u^2/8 + u^3/30), u = lambda * log(x)):
        ////
        for (c in 1:2) {
            for (k in 1:n_thr) {
                real lambda_log_x = lambda_transformed[c] * log_of_cts_thr_shifted_data[k];
                if (lambda_transformed[c] == 0.0) {
                     C_raw[c][k] = log_of_cts_thr_shifted_data[k];
                } else if (abs(lambda_transformed[c]) < 1e-5 || abs(lambda_log_x) < 1e-4) {
                     C_raw[c][k] = log_of_cts_thr_shifted_data[k] *
                                   (1.0 + lambda_log_x * (0.5 + lambda_log_x * (1.0 / 6.0 +
                                    lambda_log_x * (1.0 / 24.0 + lambda_log_x / 120.0))));
                } else {
                     C_raw[c][k] = nico_expm1(lambda_log_x) / lambda_transformed[c];
                }
            }
        }
        ////
        //// ---- Scale to [-2, +2] range:
        ////
        for (c in 1:2) {
            real C_min = min(C_raw[c]);
            real C_max = max(C_raw[c]);
            real C_range = C_max - C_min;

            if (C_range > 0) {
                // Linear rescaling: map [C_min, C_max] → [-2, +2]
                C[c] = -2.0 + 4.0 * (C_raw[c] - C_min) / C_range;
            } else {
                C[c] = rep_vector(0.0, n_thr);  // All same value → center at 0
            }
        }
        ////
        //// ---- Factorized direct location conditional p_direct(location | shape) for Sets 1 & 2 (Se_Sp_prior_type == 4):
        ////
        if (use_one_hill_Se_Sp_prior == 1 && Se_Sp_prior_type == 4) {
             for (c in 1:2) {
                  if (n_chosen_cutoffs[c] > 0) {
                       int n_covariates_c = (c == 1) ? n_covariates_nd : n_covariates_d;
                       vector[n_covariates_c] baseline = (c == 1) ? baseline_case_nd : baseline_case_d;
                       real v_2 = dot_product(baseline, to_vector(raw_scale_mu_transformed[c, 1:n_covariates_c]));
                       real scale = nico_exp(v_2);
                       real W = 0.0;
                       real num = 0.0;
                       for (j in 1:n_chosen_cutoffs[c]) {
                            real m_j = (c == 1) ? prior_Se_Sp_link_mean_SD[c][j, 1] : -prior_Se_Sp_link_mean_SD[c][j, 1];
                            real s_j = prior_Se_Sp_link_mean_SD[c][j, 2];
                            real w_j = 1.0 / square(s_j);
                            real loc_j = C[c][chosen_cutoffs[c, j]] - scale * m_j;
                            W += w_j;
                            num += w_j * loc_j;
                       }
                       real loc_mean = num / W;
                       real loc_SD = scale / sqrt(W);
                       real baseline_location = loc_mean + loc_SD * beta_mu[c, 1];
                       real location_of_the_other_covariates = (n_covariates_c > 1) ?
                            dot_product(baseline[2:n_covariates_c], to_vector(beta_mu[c, 2:n_covariates_c])) : 0.0;
                       beta_mu_transformed[c, 1] = (baseline_location - location_of_the_other_covariates) / baseline[1];
                  }
             }
        }
        ////
        //// ---- Study-level random effects (after Cholesky decomposition):
        ////
        matrix[n_studies, 2] beta_random;
        matrix[n_studies, 2] raw_scale_random;
        for (s in 1:n_studies) {
             beta_random[s, ]      =  beta_z[s, ]      * beta_L_Sigma;
             raw_scale_random[s, ] =  raw_scale_z[s, ] * raw_scale_L_Sigma;
        }
        ////
        //// ---- Linear predictors for each disease statu + apply covariates for non-diseased and diseased groups:
        ////
        matrix[n_studies, 2] Xbeta; // NOT local
        matrix[n_studies, 2] Xraw_scale; // NOT local
        matrix[n_studies, 2] Xscale; // NOT local
        ////
        Xbeta[, 1]       = X_nd[1:n_studies, 1:n_covariates_nd]  * to_vector(beta_mu_transformed[1, 1:n_covariates_nd]) + beta_random[, 1];
        Xbeta[, 2]       = X_d[1:n_studies,  1:n_covariates_d]   * to_vector(beta_mu_transformed[2, 1:n_covariates_d])  + beta_random[, 2];
        ////
        Xraw_scale[, 1]  = X_nd[1:n_studies, 1:n_covariates_nd]  * to_vector(raw_scale_mu_transformed[1, 1:n_covariates_nd]) + raw_scale_random[, 1];
        Xraw_scale[, 2]  = X_d[1:n_studies,  1:n_covariates_d]   * to_vector(raw_scale_mu_transformed[2, 1:n_covariates_d])  + raw_scale_random[, 2];
        ////
        Xscale = ((softplus == 1) ? softplus_scaled(Xraw_scale) : nico_exp(Xraw_scale));  // local
}


model {
        ////
        //// ---- Priors for between-study SDs and correlations:
        ////
        beta_SD    ~ normal(prior_beta_SD_mean, prior_beta_SD_SD);
        beta_L_Omega ~ nico_lkj_corr_cholesky(prior_beta_corr_LKJ);
        ////
        raw_scale_SD    ~ normal(prior_raw_scale_SD_mean, prior_raw_scale_SD_SD);
        raw_scale_L_Omega ~ nico_lkj_corr_cholesky(prior_raw_scale_corr_LKJ);
        ////
        //// ---- Priors for locations, scales and box-cox parameters, one regime at a time (each coefficient gets
        //// ---- its own prior or the Se / Sp prior in its place, never both):
        ////
        if (use_Se_Sp_prior == 1 && use_one_hill_Se_Sp_prior == 1) {
             ////
             //// ---- The one-hill Se / Sp prior: the 3 standard Normals of each class replace the priors of the baseline
             //// ---- location, the baseline scale and lambda:
             ////
             for (c in 1:2) {
                  int n_covariates_c = (c == 1) ? n_covariates_nd : n_covariates_d;
                  if (n_covariates_c > 1) {
                       beta_mu_transformed[c, 2:n_covariates_c] ~ nico_normal(prior_beta_mu_mean[c, 2:n_covariates_c],
                                                                         prior_beta_mu_SD[c, 2:n_covariates_c]);
                       raw_scale_mu_transformed[c, 2:n_covariates_c] ~ nico_normal(prior_raw_scale_mu_mean[c, 2:n_covariates_c],
                                                                              prior_raw_scale_mu_SD[c, 2:n_covariates_c]);
                  }
                  target += nico_normal_lupdf(beta_mu[c, 1] | 0, 1) + nico_normal_lupdf(raw_scale_mu[c, 1] | 0, 1) +
                            nico_normal_lupdf(5.0 * nico_atanh(lambda[c] / 5.0) | 0, 1);
                  //// (the Jacobian: 5 * atanh(lambda / 5) from the lambda parameter)
                  target += -nico_log1m(square(lambda[c] / 5.0));
             }
        } else if (use_Se_Sp_prior == 1 && use_converted_Se_Sp_prior == 1) {
             ////
             //// ---- The converted Se / Sp prior: the trivariate Normal of (location, log(scale), 5 atanh(lambda / 5))
             //// ---- replaces the priors of the baseline location, the baseline scale and lambda:
             ////
             for (c in 1:2) {
                  int n_covariates_c = (c == 1) ? n_covariates_nd : n_covariates_d;
                  if (n_covariates_c > 1) {
                       beta_mu_transformed[c, 2:n_covariates_c] ~ nico_normal(prior_beta_mu_mean[c, 2:n_covariates_c],
                                                                         prior_beta_mu_SD[c, 2:n_covariates_c]);
                       raw_scale_mu_transformed[c, 2:n_covariates_c] ~ nico_normal(prior_raw_scale_mu_mean[c, 2:n_covariates_c],
                                                                              prior_raw_scale_mu_SD[c, 2:n_covariates_c]);
                  }
                  vector[n_covariates_c] baseline = (c == 1) ? baseline_case_nd : baseline_case_d;
                  real location  = dot_product(baseline, to_vector(beta_mu_transformed[c, 1:n_covariates_c]));
                  real raw_scale = dot_product(baseline, to_vector(raw_scale_mu_transformed[c, 1:n_covariates_c]));
                  ////
                  real scale = (softplus == 1) ? softplus_scaled(raw_scale) : nico_exp(raw_scale);
                  real log_scale_derivative = (softplus == 1) ?
                                              nico_log_inv_logit(raw_scale) - nico_log(nico_log(2.0)) : raw_scale;
                  vector[3] converted = [location, nico_log(scale), 5.0 * nico_atanh(lambda_transformed[c] / 5.0)]';
                  ////
                  target += multi_normal_cholesky_lupdf(converted | prior_converted_mean[c],
                                                        diag_pre_multiply(prior_converted_SD[c],
                                                                          prior_converted_L_Omega[c]));
                  //// (the Jacobian: the two intercepts, log(scale) from the raw scale, 5 * atanh(lambda / 5)
                  ////  from lambda)
                  target += 2.0 * nico_log(abs(baseline[1])) + log_scale_derivative - nico_log(scale) -
                            nico_log1m(square(lambda_transformed[c] / 5.0));
             }
        } else {
             ////
             //// ---- The direct Se / Sp prior at the chosen cutoffs (one chosen cutoff replaces the prior of the baseline
             //// ---- location; 2 or more also replace those of the baseline scale and lambda), or the standard priors
             //// ---- (use_Se_Sp_prior == 0):
             ////
             for (c in 1:2) {
                  int n_covariates_c = (c == 1) ? n_covariates_nd : n_covariates_d;
                  int location_replaced = (use_Se_Sp_prior == 1 && n_chosen_cutoffs[c] > 0) ? 1 : 0;
                  int scale_replaced = (use_Se_Sp_prior == 1 && n_chosen_cutoffs[c] >= 2) ? 1 : 0;
                  ////
                  //// ---- Priors for locations:
                  ////
                  if (location_replaced == 0) {
                       beta_mu_transformed[c, 1:n_covariates_c] ~ nico_normal(prior_beta_mu_mean[c, 1:n_covariates_c],
                                                                         prior_beta_mu_SD[c, 1:n_covariates_c]);
                  } else if (n_covariates_c > 1) {
                       beta_mu_transformed[c, 2:n_covariates_c] ~ nico_normal(prior_beta_mu_mean[c, 2:n_covariates_c],
                                                                         prior_beta_mu_SD[c, 2:n_covariates_c]);
                  }
                  ////
                  //// ---- Priors for scales:
                  ////
                  if (scale_replaced == 0) {
                       raw_scale_mu_transformed[c, 1:n_covariates_c] ~ nico_normal(prior_raw_scale_mu_mean[c, 1:n_covariates_c],
                                                                              prior_raw_scale_mu_SD[c, 1:n_covariates_c]);
                  } else if (n_covariates_c > 1) {
                       raw_scale_mu_transformed[c, 2:n_covariates_c] ~ nico_normal(prior_raw_scale_mu_mean[c, 2:n_covariates_c],
                                                                              prior_raw_scale_mu_SD[c, 2:n_covariates_c]);
                  }
                  ////
                  //// ---- The Se / Sp prior at the chosen cutoffs:
                  ////
                  if (location_replaced == 1) {
                       vector[n_covariates_c] baseline = (c == 1) ? baseline_case_nd : baseline_case_d;
                       real location  = dot_product(baseline, to_vector(beta_mu_transformed[c, 1:n_covariates_c]));
                       real raw_scale = dot_product(baseline, to_vector(raw_scale_mu_transformed[c, 1:n_covariates_c]));
                       ////
                       real scale = (softplus == 1) ? softplus_scaled(raw_scale) : nico_exp(raw_scale);
                       ////
                       vector[n_chosen_cutoffs[c]] C_baseline = (C[c][chosen_cutoffs[c, 1:n_chosen_cutoffs[c]]] - location) / scale;
                       matrix[n_chosen_cutoffs[c], 2] prior_beta_of_this_class = prior_Se_Sp_beta[c][1:n_chosen_cutoffs[c], ];
                       matrix[n_chosen_cutoffs[c], 2] prior_link_mean_SD_of_this_class = prior_Se_Sp_link_mean_SD[c][1:n_chosen_cutoffs[c], ];
                       ////
                       if (c == 2) {
                            prior_link_mean_SD_of_this_class[, 1] = -prior_link_mean_SD_of_this_class[, 1];
                            if (Se_Sp_prior_type == 2) {
                                 prior_beta_of_this_class = append_col(prior_beta_of_this_class[, 2],
                                                                       prior_beta_of_this_class[, 1]);
                            }
                       }
                       target += Se_Sp_prior_at_chosen_cutoffs_lupdf(  C_baseline | Se_Sp_prior_type, 
                                                                       prior_Se_Sp_dirichlet_A[c][1:(n_chosen_cutoffs[c] + 1)],
                                                                       prior_beta_of_this_class, 
                                                                       prior_link_mean_SD_of_this_class, 
                                                                       use_probit_link);
                       target += nico_log(abs(baseline[1])) - nico_log(scale);
                       ////
                       if (scale_replaced == 1) {
                            real log_scale_derivative = (softplus == 1) ?
                                                        nico_log_inv_logit(raw_scale) - nico_log(nico_log(2.0)) : raw_scale;
                            real C_gap = C[c][chosen_cutoffs[c, 2]] - C[c][chosen_cutoffs[c, 1]];
                            target += nico_log(abs(baseline[1])) + nico_log(C_gap) +
                                      log_scale_derivative - 2.0 * nico_log(scale);
                            ////
                            //// ---- Lambda has no prior of its own: between the chosen cutoffs, the flat Dirichlet(1, ..., 1)
                            //// ---- prior as close as the Box-Cox curve allows. With 2 chosen cutoffs: the length, along
                            //// ---- lambda, of the curve of the probabilities of all categories, the chosen cutoffs held; with
                            //// ---- 3 or more: the Jacobian of the third chosen cutoff with respect to lambda:
                            ////
                            {
                                 int k_1 = chosen_cutoffs[c, 1];
                                 int k_2 = chosen_cutoffs[c, 2];
                                 vector[n_thr] dB_dlambda;
                                 for (k in 1:n_thr) {
                                      real log_x = log_of_cts_thr_shifted_data[k];
                                      dB_dlambda[k] = (abs(lambda_transformed[c]) < 1e-4) ?
                                                      0.5 * square(log_x) + lambda_transformed[c] * pow(log_x, 3.0) / 3.0 :
                                                      (nico_exp(lambda_transformed[c] * log_x) * (lambda_transformed[c] * log_x - 1.0) + 1.0) /
                                                      square(lambda_transformed[c]);
                                 }
                                 real B_gap = C_raw[c][k_2] - C_raw[c][k_1];
                                 vector[n_thr] d_rho_d_lambda = ((dB_dlambda - dB_dlambda[k_1]) * B_gap -
                                                                 (C_raw[c] - C_raw[c][k_1]) *
                                                                 (dB_dlambda[k_2] - dB_dlambda[k_1])) / square(B_gap);
                                 real log_z_gap = nico_log(C_baseline[2] - C_baseline[1]);
                                 if (n_chosen_cutoffs[c] == 2) {
                                      vector[n_thr] z = (C[c] - location) / scale;
                                      vector[n_thr] f_of_z = (use_probit_link == 1) ?
                                                             nico_exp(-0.5 * square(z) - 0.9189385332046728) :
                                                             nico_inv_logit(z) .* nico_inv_logit(-z);
                                      vector[n_thr] dP_dlambda = f_of_z .* d_rho_d_lambda;
                                      dP_dlambda[k_1] = 0.0;
                                      dP_dlambda[k_2] = 0.0;
                                      vector[n_thr + 1] d_increments = append_row(dP_dlambda, 0.0) -
                                                                       append_row(0.0, dP_dlambda);
                                      target += log_z_gap + 0.5 * nico_log(dot_self(d_increments));
                                 } else {
                                      target += log_z_gap + nico_log(abs(d_rho_d_lambda[chosen_cutoffs[c, 3]]));
                                 }
                            }
                       }
                  }
                  ////
                  //// ---- Prior for box-cox parameters (only where the Se / Sp prior does not set lambda):
                  ////
                  if (scale_replaced == 0) {
                       lambda_transformed[c] ~ nico_normal(prior_boxcox_lambda_mean[c], prior_boxcox_lambda_SD[c]);
                  }
             }
        }
        ////
        //// ---- Likelihood / Model:
        ////
        target += nico_normal_lupdf(to_vector(beta_z) | 0, 1); // part of between-study model, NOT prior
        target += nico_normal_lupdf(to_vector(raw_scale_z) | 0, 1); // part of between-study model, NOT prior
        ////
        //// target += raw_scale_to_scale_log_det_J_lp(Xraw_scale, softplus); // dont actually need this as not putting a prior on "Xscale"
        ////
        //// ---- Log-likelihood:
        ////
        {
            ////
            //// ---- Get the cutpoint index (k) to map "latent_surv[c][s, cut_i]" to correct cutpoint "C[k]":
            ////
            array[2] matrix[n_studies, n_thr] latent_surv = map_latent_surv_to_fixed_hetero_C(
                                                            C, Xbeta, Xscale, n_studies,
                                                            n_obs_cutpoints, cutpoint_index);
            target += compute_log_lik_binomial_fact_lp(
                      latent_surv, use_probit_link, n_thr, n_studies,
                      x_2, n, N_total, n_obs_cutpoints,
                      K_fold_CV_indicator);
        }
}


generated quantities {
    real simd_lanes = bmvp_simd_lanes(); 
          ////
          //// ---- Compute between-study variance-covariance matrix for location parameters:
          ////
          corr_matrix[2] beta_Omega      = multiply_lower_tri_self_transpose(beta_L_Omega);
          corr_matrix[2] raw_scale_Omega = multiply_lower_tri_self_transpose(raw_scale_L_Omega);
          ////
          matrix[2, 2] beta_Sigma      = multiply_lower_tri_self_transpose(beta_L_Sigma);
          matrix[2, 2] raw_scale_Sigma = multiply_lower_tri_self_transpose(raw_scale_L_Sigma); 
          ////
          //// ---- Calculate summary accuracy - "baseline" covariate values:
          ////  
          real Xbeta_baseline_nd = dot_product(baseline_case_nd, to_vector(beta_mu_transformed[1, 1:n_covariates_nd]));
          real Xbeta_baseline_d  = dot_product(baseline_case_d,  to_vector(beta_mu_transformed[2, 1:n_covariates_d]));
          ////
          real Xraw_scale_baseline_nd = dot_product(baseline_case_nd, raw_scale_mu_transformed[1, 1:n_covariates_nd]);
          real Xraw_scale_baseline_d  = dot_product(baseline_case_d,  raw_scale_mu_transformed[2, 1:n_covariates_d]);
          real scale_nd_baseline = ((softplus == 1) ? softplus_scaled(Xraw_scale_baseline_nd) : nico_exp(Xraw_scale_baseline_nd));
          real scale_d_baseline  = ((softplus == 1) ? softplus_scaled(Xraw_scale_baseline_d)  : nico_exp(Xraw_scale_baseline_d));
          ////
          //// ---- Calculate baseline Se/Sp:
          ////
          vector[n_thr] Fp_baseline = (use_probit_link == 1) ? 
                                      safe_Phi(-(C[1] - Xbeta_baseline_nd)/scale_nd_baseline) : 
                                      nico_inv_logit(-(C[1] - Xbeta_baseline_nd)/scale_nd_baseline);
          vector[n_thr] Sp_baseline = 1.0 - Fp_baseline;
          vector[n_thr] Se_baseline = (use_probit_link == 1) ?
                                      safe_Phi(-(C[2] - Xbeta_baseline_d)/scale_d_baseline) : 
                                      nico_inv_logit(-(C[2] - Xbeta_baseline_d)/scale_d_baseline);
          ////
          //// ---- Calculate predictive accuracy:
          ////
          vector[2] beta_random_pred      = multi_normal_cholesky_rng(rep_vector(0.0, 2), beta_L_Sigma);
          vector[2] raw_scale_random_pred = multi_normal_cholesky_rng(rep_vector(0.0, 2), raw_scale_L_Sigma);
          ////
          real Xbeta_baseline_pred_nd = dot_product(baseline_case_nd, beta_mu_transformed[1, 1:n_covariates_nd]) + beta_random_pred[1];
          real Xbeta_baseline_pred_d  = dot_product(baseline_case_d,  beta_mu_transformed[2, 1:n_covariates_d])  + beta_random_pred[2];
          ////
          real Xraw_scale_baseline_pred_nd = dot_product(baseline_case_nd, raw_scale_mu_transformed[1, 1:n_covariates_nd]) + raw_scale_random_pred[1];
          real Xraw_scale_baseline_pred_d  = dot_product(baseline_case_d,  raw_scale_mu_transformed[2, 1:n_covariates_d]) + raw_scale_random_pred[2];
          real scale_nd_baseline_pred = ((softplus == 1) ? 
                                        softplus_scaled(Xraw_scale_baseline_pred_nd) : nico_exp(Xraw_scale_baseline_pred_nd));
          real scale_d_baseline_pred  = ((softplus == 1) ? 
                                        softplus_scaled(Xraw_scale_baseline_pred_d)  : nico_exp(Xraw_scale_baseline_pred_d));
          ////
          vector[n_thr] Fp_baseline_pred = (use_probit_link == 1) ? 
                                           safe_Phi(-(C[1] - Xbeta_baseline_pred_nd)/scale_nd_baseline_pred)  : 
                                           nico_inv_logit(-(C[1] - Xbeta_baseline_pred_nd)/scale_nd_baseline_pred);
          vector[n_thr] Sp_baseline_pred = 1.0 - Fp_baseline_pred;
          vector[n_thr] Se_baseline_pred = (use_probit_link == 1) ? 
                                           safe_Phi(-(C[2] - Xbeta_baseline_pred_d)/scale_d_baseline_pred) : 
                                           nico_inv_logit(-(C[2] - Xbeta_baseline_pred_d)/scale_d_baseline_pred);
          ////
          //// ---- Log-lik + study-specific accuracy computation (using "data" / double-precision fn for efficiency):
          ////
          vector[n_studies] log_lik_study = rep_vector(0.0, n_studies);
          ////
          // matrix[n_studies, n_thr] fp; // global
          // matrix[n_studies, n_thr] sp; // global
          // matrix[n_studies, n_thr] se; // global
          // ////
          // vector[n_studies] deviance_nd; // global
          // vector[n_studies] deviance_d;  // global
          // vector[n_studies] deviance;    // global
          if (log_lik_indicator == 1) {
              array[2] matrix[n_studies, n_thr] latent_surv = map_latent_surv_to_fixed_hetero_C(
                                                              C, Xbeta, Xscale, n_studies, 
                                                              n_obs_cutpoints, cutpoint_index);
              ////
              array[n_studies] int dummy_CV_indicator;
              for (s in 1:n_studies) {
                  dummy_CV_indicator[s] = 1;
              }
              array[3, 2] matrix[n_studies, n_thr] outs = compute_log_lik_binomial_fact_data(
                                                          latent_surv, use_probit_link, n_thr, n_studies,
                                                          x_2, n, N_total, n_obs_cutpoints,
                                                          dummy_CV_indicator);
              ////
              //// ---- Sum log-lik across thresholds and disease status within each study
              ////
              for (s in 1:n_studies) {
                  for (k in 1:n_obs_cutpoints[s]) {
                    log_lik_study[s] += outs[1][1][s, k];  // Non-diseased
                    log_lik_study[s] += outs[1][2][s, k];  // Diseased
                  }
              }
              ////
              array[2] matrix[n_studies, n_thr] cond_prob = outs[2];
              array[2] matrix[n_studies, n_thr] surv_prob = outs[3];
              ////
              // fp = surv_prob[1];
              // sp = 1.0 - fp;
              // se = surv_prob[2];
              // ////
              // //// ---- Model fit (deviance):
              // ////
              // array[4] matrix[n_studies, n_thr] outs_model_fit = compute_deviance(
              //                                                    cond_prob, n_thr, n_studies, 
              //                                                    x_2, n, n_obs_cutpoints);
              // ////
              // matrix[n_studies, n_thr] x_hat_nd = outs_model_fit[1];
              // matrix[n_studies, n_thr] dev_nd   = outs_model_fit[2];
              // matrix[n_studies, n_thr] x_hat_d  = outs_model_fit[3];
              // matrix[n_studies, n_thr] dev_d    = outs_model_fit[4];
              // ////
              // for (s in 1:n_studies) {
              //     for (k in 1:to_int(n_obs_cutpoints[s])) {
              //        deviance_nd[s] += dev_nd[s, k];
              //        deviance_d[s]  += dev_d[s, k];
              //     }
              //     deviance[s] = deviance_nd[s] + deviance_d[s];
              // }
          }
}













