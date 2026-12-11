#' @title Operating Characteristics for the TITE-SKBD Design
#'
#' @description
#' Simulate phase I dose-finding trials under the time-to-event shared keyboard design (TITE-SKBD),
#' which accommodates late-onset toxicities and pending outcomes via weighted (partial) follow-up.
#'
#' @details
#' This function implements a cohort-wise trial simulation with time-to-event toxicity outcomes.
#' Patients accrue according to \code{dist_enter} at rate \code{accrual}, and each patient has a
#' DLT time generated under \code{dist_DLT} over a maximum assessment window \code{tau}.
#'
#' At each interim decision time, pending patients contribute fractional information through
#' weights \eqn{\omega_i \in [0,1]} proportional to follow-up time, i.e., \eqn{\omega_i=u_i/\tau}
#' under a uniform conditional time-to-DLT distribution, with an optional piecewise
#' extension controlled by \code{piecewise} and \code{prior_p}. The design borrows information across dose levels using
#' a kernel-weighted Beta pseudo-posterior when \code{shared = TRUE}; otherwise it reduces to
#' a keyboard-style Beta-binomial update using only within-dose data.
#'
#' A safety suspension rule is enforced: dose escalation is not allowed until at least two
#' patients at the current dose have completed the DLT assessment. Dose elimination is based
#' on a separate posterior constructed from the cross-sectional data, treating pending
#' outcomes as non-DLTs for the purpose of elimination. A dose is eliminated when the
#' posterior overdose probability exceeds \code{cutoff_elimin} (or
#' \code{cutoff_elimin - offset} when \code{extra_safe = TRUE}) and at least three patients
#' have been treated at that dose.
#'
#' At the end of the trial, dose elimination is reassessed using complete DLT outcomes.
#' Final toxicity estimates use a Beta(0.01, 0.01) prior with symmetric kernel borrowing
#' from all observed doses when \code{shared = TRUE}, and within-dose updating otherwise.
#' The final MTD is selected from admissible doses (treated and not eliminated) as the dose
#' whose isotonic-adjusted posterior mean toxicity is closest to \code{target_prob}.
#'
#' @param target_prob Scalar in \eqn{(0,1)}. Target toxicity rate \eqn{\phi}.
#' @param tox_prob Numeric vector in \eqn{(0,1)}. True DLT probabilities at each dose level.
#' @param n_cohort Positive integer. Number of cohorts per simulated trial.
#' @param cohort_size Positive integer. Number of patients per cohort.
#' @param k_left,k_right Scalars in \eqn{[0,1]} controlling borrowing strength to the left and right
#' neighbors when \code{shared = TRUE}. Typically \code{k_right > k_left} for safety.
#' @param ref_gap Optional positive scalar. Reference spacing passed to `kernel_fun()`. If `NULL`,
#'   kernel defaults to the minimum adjacent spacing in `dose_set`.
#' @param shared Logical. If \code{TRUE}, use kernel borrowing (TITE-SKBD). If \code{FALSE}, use
#' within-dose updates (keyboard-style).
#' @param dose_set Strictly increasing numeric vector of at least two dose values.
#' Defaults to \code{1:length(tox_prob)} and is internally standardized to
#' \eqn{[0,1]} for kernel construction.
#' @param n_earlystop Positive integer. Operational cap on the number of treated patients at a
#' single dose; if reached, accrual at that dose stops.
#' @param start_dose Positive integer. Starting dose index in \code{1:length(tox_prob)}.
#' @param margin_left,margin_right Nonnegative scalars. Define the target key
#' \eqn{(\phi-\epsilon_1,\phi+\epsilon_2)}.
#' @param cutoff_elimin Scalar in \eqn{(0,1)}. Overdose elimination cutoff for
#' \eqn{Pr(\pi(d)>\phi \mid \mathcal D)}.
#' @param extra_safe Logical. If \code{TRUE}, use a more conservative elimination cutoff
#' \code{cutoff_elimin - offset}.
#' @param offset Scalar in \eqn{[0,0.5)}. Safety offset used when \code{extra_safe = TRUE}.
#' @param tau Positive scalar. Length of the DLT assessment window (maximum follow-up time).
#' @param accrual Positive scalar. Patient accrual rate parameter (used as \code{rate} for exponential,
#' or to set the range for uniform inter-arrival times).
#' @param alpha Scalar in \eqn{(0,1)} specifying the proportion of DLTs
#' occurring in the first half of the assessment window under the Weibull
#' and log-logistic models.
#' @param piecewise Logical. If \code{TRUE}, use a piecewise weighting function for pending outcomes
#' over thirds of \code{tau}, with probabilities \code{prior_p}.
#' @param prior_p Numeric vector of length 3. Prior probabilities for the piecewise weighting
#' segments; will be normalized to sum to 1 if needed.
#' @param dist_DLT Character. Distribution for time-to-DLT generation in \code{gen_tite()}:
#' one of \code{"weibull"}, \code{"loglogistic"}, \code{"uniform"}.
#' @param dist_enter Character. Enrollment-time distribution: \code{"exp"} or \code{"uniform"}.
#' @param light_return Logical. If \code{TRUE}, do not store full patient-level paths for each trial.
#' If \code{FALSE}, return \code{dose_Paths} and \code{DLT_Paths}.
#' @param n_trial Positive integer. Number of simulated trials.
#' @param seed Integer. RNG seed for reproducibility.
#' @param pri_alpha,pri_beta Shape parameters of the Beta prior used for dose
#'   assignment and overdose control during the trial. Each can be a positive finite
#'   numeric scalar, repeated at every dose, or a numeric vector of positive finite
#'   values of length \code{n_dose} in dose order. Both default to 1, giving a uniform
#'   Beta(1, 1) prior at each dose.
#'
#' @return A list containing operating characteristics and trial-level summaries:
#' \describe{
#'   \item{\code{PCS}}{Percentage of correct selection (%).}
#'   \item{\code{PCA}}{Percentage of correct allocation (%).}
#'   \item{\code{above_MTD}}{Percentage of patients treated at doses with true DLT
#'     probabilities above the target toxicity rate (%).}
#'   \item{\code{ROD60}, \code{ROD80}}{Risk of overdosing (%): proportion of trials
#'     where more than 60% (or 80%) of patients were treated at such doses.}
#'   \item{\code{dose_select}}{Selected MTD index for each trial; \code{-1} indicates
#'     that no dose is selected.}
#'   \item{\code{select_percent}}{Selection percentage by dose (including \code{-1} for no selection).}
#'   \item{\code{n_patient_mean}}{Average number of patients per trial.}
#'   \item{\code{n_DLT}}{Average number of DLTs per trial.}
#'   \item{\code{duration_mean}}{Average trial duration, measured from the first
#'     enrollment to the end of the last patient's DLT assessment window.}
#'   \item{\code{monotonic_percent}}{Percentage of trials where estimated toxicity means are monotone
#'     before isotonic adjustment.}
#'   \item{\code{earlystop_percent}}{Percentage of trials terminated before
#'     reaching the planned sample size.}
#'   \item{\code{MTD_elimination_percent}}{Percentage of trials in which the
#'     true MTD is eliminated by the end of the trial; \code{NA} if no true MTD exists.}
#'   \item{\code{above_MTD_elimination_percent}}{Average elimination percentage
#'     across doses above the true MTD by the end of the trial; \code{NA} if no true
#'     MTD exists or the true MTD is the highest dose.}
#'   \item{\code{Y}, \code{N}}{Matrices (\code{n_trial} by \code{n_dose}) of DLT counts and treated counts.}
#'   \item{\code{dose_Paths}, \code{DLT_Paths}}{(Only if \code{light_return = FALSE}) Patient-level
#'     dose assignment paths and DLT indicators for each trial.}
#' }
#'
#' @references
#' Zhao J, Shi X, Xu J (2026). Shared Keyboard: An improved Bayesian design 
#'   for phase I clinical trials via Beta kernel process. \emph{ArXiv}. 
#'   https://arxiv.org/abs/2605.25043
#' 
#' Lin, R. and Y. Yuan (2020). Time-to-event model-assisted designs for 
#' dose-finding trials with delayed toxicity. \emph{Biostatistics 21}(4), 807--824.
#' 
#' @examples
#' tox_prob <- c(0.05, 0.12, 0.20, 0.35, 0.50)
#' out <- get_OC_TITE_SKBD(
#'   target_prob = 0.20,
#'   tox_prob = tox_prob,
#'   n_cohort = 10,
#'   cohort_size = 3,
#'   tau = 3,
#'   accrual = 2,
#'   dist_DLT = "weibull",
#'   dist_enter = "exp",
#'   n_trial = 200,
#'   seed = 1
#' )
#' out$PCS
#'
#' @export

get_OC_TITE_SKBD <- function(target_prob, tox_prob, 
                        n_cohort, cohort_size,
                        k_left = 0.2, k_right = 0.8, ref_gap = NULL,
                        shared = TRUE, # incorporate the keybooard design
                        dose_set = 1:length(tox_prob), 
                        n_earlystop = 1000, start_dose = 1,
                        margin_left = 0.05, margin_right = 0.05, 
                        cutoff_elimin = 0.95,
                        extra_safe = FALSE, offset = 0.05, 
                        tau = 3, accrual = 2, alpha = 0.5,
                        piecewise = FALSE, prior_p = rep(1/3,3), 
                        dist_DLT = c("weibull", "loglogistic", "uniform"),
                        dist_enter = c("exp", "uniform"),
                        light_return = TRUE,
                        n_trial = 1000, seed = 6,
                        pri_alpha = 1, pri_beta = 1) {
  set.seed(seed)
  
  dist_DLT = match.arg(dist_DLT)
  dist_enter = match.arg(dist_enter)
  
  ## ---- argument checks ----
  if (!is.numeric(target_prob) || length(target_prob) != 1 ||
      !is.finite(target_prob) || target_prob <= 0 || target_prob >= 1) {
    stop("`target_prob` must be a single number in (0, 1).")
  }
  
  if (target_prob < 0.05) {
    warning("`target_prob` is very low (< 0.05); ",
            "operating characteristics may be unstable.")
  }
  
  if (target_prob > 0.5) {
    warning("`target_prob` is very high (> 0.5); ",
            "this is uncommon in dose-finding designs.")
  }
  
  if (!is.numeric(tox_prob) || length(tox_prob) == 0 ||
      any(!is.finite(tox_prob) | tox_prob <= 0 | tox_prob >= 1)) {
    stop("`tox_prob` must contain numeric values in (0, 1).")
  }
  
  if (!is.numeric(cutoff_elimin) || length(cutoff_elimin) != 1 ||
      !is.finite(cutoff_elimin) ||
      cutoff_elimin <= 0 || cutoff_elimin >= 1) {
    stop("`cutoff_elimin` must be a single number in (0, 1).")
  }
  
  if (!is.numeric(offset) || length(offset) != 1 ||
      !is.finite(offset) || offset < 0 || offset >= 0.5) {
    stop("`offset` must be a single number in [0, 0.5).")
  }
  
  if (extra_safe && (cutoff_elimin - offset) <= 0) {
    stop("When `extra_safe=TRUE`, require `cutoff_elimin - offset > 0`.")
  }
  
  ## check: positive integer arguments
  is_positive_integer = function(x) {
    is.numeric(x) && length(x) == 1 &&
      is.finite(x) && x > 0 && x %% 1 == 0
  }
  
  if (!is_positive_integer(n_cohort)) {
    stop("`n_cohort` must be a positive integer.")
  }
  
  if (!is_positive_integer(cohort_size)) {
    stop("`cohort_size` must be a positive integer.")
  }
  
  if (!is_positive_integer(n_trial)) {
    stop("`n_trial` must be a positive integer.")
  }
  
  if (!is_positive_integer(n_earlystop)) {
    stop("`n_earlystop` must be a positive integer.")
  }
  
  if (n_earlystop <= 6) {
    warning(
      "`n_earlystop` is too small to ensure good operating characteristics. ",
      "Recommended range is 9-18."
    )
  }
  
  if (!is.numeric(tau) || length(tau) != 1 ||
      !is.finite(tau) || tau <= 0) {
    stop("`tau` must be a positive finite scalar.")
  }
  
  if (!is.numeric(accrual) || length(accrual) != 1 ||
      !is.finite(accrual) || accrual <= 0) {
    stop("`accrual` must be a positive finite scalar.")
  }
  
  if (!is.numeric(prior_p) || length(prior_p) != 3 ||
      any(!is.finite(prior_p) | prior_p < 0) ||
      sum(prior_p) <= 0) {
    stop("`prior_p` must be a non-negative numeric vector of length 3 with a positive sum.")
  }
  
  if (abs(sum(prior_p) - 1) > 1e-8) {
    warning("`prior_p` does not sum to 1; it will be normalized internally.")
    prior_p = prior_p / sum(prior_p)
  }
  
  if (!all(dist_DLT %in% c("uniform", "weibull", "loglogistic"))) {
    stop("`dist_DLT` must be one of 'uniform', 'weibull', or 'loglogistic'.")
  }
  
  if (!all(dist_enter %in% c("uniform", "exp"))) {
    stop("`dist_enter` must be either 'uniform' or 'exp'.")
  }
  

  ## check: dose_set is a strictly increasing numeric vector
  if (!is.numeric(dose_set) || !is.null(dim(dose_set)) ||
      length(dose_set) != length(tox_prob) ||
      length(dose_set) < 2 ||
      any(!is.finite(dose_set)) ||
      any(diff(dose_set) <= 0)) {
    stop("`dose_set` must be a strictly increasing finite numeric vector of length n_dose >= 2.")
  }
  
  ## check: start_dose is a valid dose index
  if (!is.numeric(start_dose) || length(start_dose) != 1 ||
      !is.finite(start_dose) || start_dose %% 1 != 0 ||
      start_dose < 1 || start_dose > length(tox_prob)) {
    stop("`start_dose` must be a single integer in 1:n_dose.")
  }
  
  ## get keys
  keys = get_Key(target_prob, margin_left, margin_right)
  target_key = which.min(abs(keys - (target_prob - margin_left)))
  
  #-------------------------- begin setting -------------------------------#
  n_dose = length(tox_prob)                                   # number of dose
  n_patient = n_cohort * cohort_size                          # number of patients
  
  Y = N = matrix(NA, nrow = n_trial, ncol = n_dose)           # Y: number of DLT response at each dose; N: number of patients at each dose
  eliminated = matrix(FALSE, nrow = n_trial, ncol = n_dose)   # record dose elimination status for each simulated trial
  dose_select = rep(NA, n_trial)                              # MTD selection                           
  
  is_monotonic_trial = rep(NA, n_trial)
  duration = rep(0, n_trial)
  
  if (!light_return) {
    dose_Paths = matrix(NA, nrow = n_trial, ncol = n_patient) # record the dose path of the dose assignment for all patients
    DLT_Paths = matrix(NA, nrow = n_trial, ncol = n_patient)  # record the DLT path of the dose assignment for all patients
  }
  
  ## prior specification
  ## allow either a common prior or dose-specific priors
  expand_prior = function(prior, name) {
    if (!is.numeric(prior) || !is.null(dim(prior)) ||
        !(length(prior) %in% c(1L, n_dose)) ||
        any(!is.finite(prior) | prior <= 0)) {
      stop(
        sprintf(
          "`%s` must contain positive finite numbers and have length 1 or n_dose.",
          name
        ),
        call. = FALSE
      )
    }
    rep_len(prior, n_dose)
  }
  
  pri_alpha = expand_prior(pri_alpha, "pri_alpha")
  pri_beta = expand_prior(pri_beta, "pri_beta")
  
  ## dose standardization
  dose_set_std = (dose_set - min(dose_set)) / (max(dose_set) - min(dose_set))
  
  ## get kernel
  if(shared){
    ker_vals = matrix(0, nrow = n_dose, ncol = n_dose)
    if (is.null(ref_gap)) {
      ref_gap = min(diff(dose_set_std))
    }
    for (i in 1:n_dose) {
      ker_vals[i, ] = kernel_fun(
        dose = dose_set_std[i],
        dose_set = dose_set_std,
        k_left = k_left,
        k_right = k_right,
        ref_gap = ref_gap
      )
    }
  } else {
    ker_vals = diag(n_dose)
  }
  #-------------------------- end setting -------------------------------#
  
  
  #------------------------ begin trials -------------------------#
  for (trial in 1:n_trial) {
    ## initial for each trial
    d = start_dose
    if (light_return) {
      dose_Paths <- rep(NA, n_patient)
      DLT_Paths  <- rep(NA, n_patient)
    }
    is_earlystop = FALSE               # Whether to stop the design early
    eliminate = rep(FALSE, n_dose) 
    
    ## recode the times
    time_DLT = rep(NA, n_patient)        # t_i: the acutal time to DLT
    time_enroll = rep(NA, n_patient)     # the enrollment time
    time_decision = 0                    # the decision making time

    ## recode the effective data
    y_tilde = rep(0, n_dose)        # \tlide{y}_j: # patients experienced DLT by the decision marking time
    m = rep(0, n_dose)              # m_j: # patients completed the DLT assessment without experiencing a DLT
    m_tilde = rep(0, n_dose)        # \tlide{m}_j: the effective number of non-DLTs
    n_tilde = rep(0, n_dose)        # \tlide{n}_j = \tlide{y}_j + \tlide{m}_j: ESS (effective sample size)
    n_ascertaining = rep(0, n_dose) # r_j: # ascertaining patients
    n_pending = rep(0, n_dose)      # c_j: # pending patients
    y = rep(0, n_dose)              # # DLT responses
    n = rep(0, n_dose)              # # patients
    
    #-------------------------------- begin one trial --------------------------------------#
    for(cohort in 1:n_cohort) {
      
      # check the operational stopping rule before enrolling a new cohort
      if (n[d] >= n_earlystop) {
        break
      }
      
      current_cohort_index = ((cohort-1)*cohort_size+1) : (cohort*cohort_size)
      
      # generate data for the new patient
      obs_cohort = gen_tite(n = cohort_size, pi = tox_prob[d], 
                            dist = dist_DLT, alpha = alpha, tau = tau)
      y[d] = y[d] + sum(obs_cohort$DLT)
      n[d] = n[d] + cohort_size
      
      ## record the dose and DLT path
      if (!light_return) {
        DLT_Paths[trial, current_cohort_index] = obs_cohort$DLT
        dose_Paths[trial, current_cohort_index] = rep(d, cohort_size)
      }else{
        DLT_Paths[current_cohort_index] = obs_cohort$DLT
        dose_Paths[current_cohort_index] = rep(d, cohort_size)
      }
      
      # record the times
      if(dist_enter == "exp"){
        time_enroll[current_cohort_index] = time_decision +
          cumsum(c(0, rexp(n = cohort_size - 1, rate = accrual)))
      } else if(dist_enter == "uniform"){
        time_enroll[current_cohort_index] = time_decision + 
          cumsum(c(0, runif(n = cohort_size - 1, min = 0, max = 2 / accrual)))
      }
      # record the enrollment and DLT times
      time_decision = max(time_enroll, na.rm = TRUE)
      time_DLT[current_cohort_index] = time_enroll[current_cohort_index] +
        obs_cohort$time_DLT
      
      # no further dose assignment is required after the last cohort
      if (cohort == n_cohort) {
        break
      }
      
      # suspension rule: Forpatient safety, we require that dose escalation is not allowed until 
      # at least two patients have completed the DLT assessment at the current dose level. 
      suspension = TRUE
      while (suspension) {
        suspension = FALSE
        if(dist_enter == "exp"){
          time_decision = time_decision + rexp(n = 1, rate = accrual)
        } else if(dist_enter == "uniform"){
          time_decision = time_decision + runif(n = 1, min = 0, max = 2 / accrual)
        } 
        
        # u_i: the observed follow-up time
        time_follow_up = time_decision - time_enroll 
        
        # Determine whether the assessment has been completed.
        delta = (time_DLT <= time_decision) | (time_follow_up >= tau)
        
        # update the effective dataset for all treated doses
        for (d_j in which(n > 0)) {
          if (!light_return) {
            d_j_idx = which(dose_Paths[trial, ] == d_j)
            DLT_j = DLT_Paths[trial, d_j_idx]
          }else{
            d_j_idx = which(dose_Paths == d_j)
            DLT_j = DLT_Paths[d_j_idx]
          }
          
          delta_j = delta[d_j_idx]
          
          y_tilde[d_j] = sum(delta_j * DLT_j)
          m[d_j] = sum(delta_j * (1 - DLT_j))
          n_ascertaining[d_j] = sum(delta_j)
          n_pending[d_j] = n[d_j] - n_ascertaining[d_j]

          omega = rep(1, n[d_j])
          ## uniform distribution
          time_follow_up_j = time_follow_up[d_j_idx]         # u_i
          omega[!delta_j] = time_follow_up_j[!delta_j] / tau # omega_i = u_i / tau
          if(piecewise){
            ## piecewise uniform distribution
            omega[!delta_j] = (3 * prior_p[1] * omega[!delta_j]) * (
              time_follow_up_j[!delta_j] <= tau / 3
              ) + (
                prior_p[1] - prior_p[2] + 3 * prior_p[2] * omega[!delta_j]
                ) * (
                  tau / 3 < time_follow_up_j[!delta_j] & time_follow_up_j[!delta_j] <= 2 / 3 * tau
                  ) + (
                    prior_p[1] + prior_p[2] - 2 * prior_p[3] + 3 * prior_p[3] * omega[!delta_j]
                    ) * (
                      2 / 3 * tau < time_follow_up_j[!delta_j] & time_follow_up_j[!delta_j] <= tau
                      )
          }
          
          m_tilde[d_j] = m[d_j] + sum((1 - delta_j) * omega)
          n_tilde[d_j] = y_tilde[d_j] + m_tilde[d_j]
        }
        
        # # update the posterior parameters for dose transition using effective data
        # obs_idx = which(n_tilde > 0)
        # 
        # post_alpha = pri_alpha
        # post_beta = pri_beta
        # 
        # for (d_j in obs_idx) {
        #   weight = n_tilde[d_j] * ker_vals[d_j, obs_idx] /
        #     sum(ker_vals[d_j, obs_idx] * n_tilde[obs_idx])
        #   
        #   post_alpha[d_j] = pri_alpha[d_j] +
        #     sum(weight * y_tilde[obs_idx])
        #   
        #   post_beta[d_j] = pri_beta[d_j] +
        #     sum(weight * m_tilde[obs_idx])
        # }
        
        # update the posterior parameters for dose transition
        obs_idx = which(n_tilde > 0)
        
        post_alpha = pri_alpha
        post_beta = pri_beta
        
        for (d_j in obs_idx) {
          
          # only borrow ascertained outcomes from other doses
          m_1 = m
          m_1[d_j] = m_tilde[d_j]
          n_1 = y_tilde + m_1
          
          # calibrate the weights to the local effective sample size
          weight = n_tilde[d_j] * ker_vals[d_j, obs_idx] /
            sum(ker_vals[d_j, obs_idx] * n_1[obs_idx])
          
          post_alpha[d_j] = pri_alpha[d_j] +
            sum(weight * y_tilde[obs_idx])
          
          post_beta[d_j] = pri_beta[d_j] +
            sum(weight * m_1[obs_idx])
        }
        
        # determine which dose level should be eliminated
        # use cross-sectional data, treating pending outcomes as non-DLTs
        obs_idx_cs = which(n > 0)
        
        # examine all explored and non-eliminated doses with at least 3 patients
        for (d_j in which(n >= 3 & !eliminate)) {
          
          # kernel weights calibrated to the actual sample size n[d_j]
          weight = n[d_j] * ker_vals[d_j, obs_idx_cs] /
            sum(ker_vals[d_j, obs_idx_cs] * n[obs_idx_cs])
          
          # construct a separate posterior for dose elimination
          alpha_elim = pri_alpha[d_j] +
            sum(weight * y_tilde[obs_idx_cs])
          
          beta_elim = pri_beta[d_j] +
            sum(weight * (n[obs_idx_cs] - y_tilde[obs_idx_cs]))
          
          # posterior probability of excessive toxicity
          overdose_prob = 1 - pbeta(target_prob, alpha_elim, beta_elim)
          
          if(extra_safe){
            is_overdose = overdose_prob > cutoff_elimin - offset
          }else{
            is_overdose = overdose_prob > cutoff_elimin
          }
          
          if (is_overdose) {
            # permanently eliminate the current candidate dose and all higher doses
            eliminate[d_j:n_dose] = TRUE
            
            # terminate the trial if the lowest dose is eliminated
            if (d_j == 1) {
              is_earlystop = TRUE
            }
            break
          }
        }
        
        # check whether the current dose level should be eliminated
        if(eliminate[d]) {
          d = which(eliminate == TRUE)[1] - 1
          if(d == 0){
            is_earlystop = TRUE
          }
          break # Break out of the while loop
        }
        
        ## strongest key based on the effective-data posterior
        strong_key = get_strongKey(
          post_alpha[d], post_beta[d],
          keys, margin_left, margin_right
        )
        
        ## escalation and de-escalation rule
        if (strong_key < target_key && d < n_dose) {
          if (!eliminate[d + 1]) {
            
            # require at least two treated patients before considering escalation
            if (n[d] >= 2) {
              
              # suspend accrual until at least two DLT outcomes are ascertained
              if (n_ascertaining[d] < 2) {
                suspension = TRUE
              } else {
                d = d + 1
              }
            }
          }
        } else if (strong_key > target_key && d > 1) {
          d = d - 1
        }
      } # end while
      
      if(is_earlystop){
        break
      }
    }
    #---------------------------- end one trial -------------------------------------------#
    
    ## trial duration including the final DLT assessment window
    duration[trial] = max(time_enroll, na.rm = TRUE) + tau
    
    ## record data
    Y[trial, ] = y
    N[trial, ] = n
    
    ## final safety assessment using complete DLT outcomes
    obs_idx_final = which(n > 0)
    
    for (d_j in which(n >= 3 & !eliminate)) {
      
      # kernel weights calibrated to the actual sample size
      weight = n[d_j] * ker_vals[d_j, obs_idx_final] /
        sum(ker_vals[d_j, obs_idx_final] * n[obs_idx_final])
      
      # construct the elimination posterior using complete data
      alpha_elim = pri_alpha[d_j] +
        sum(weight * y[obs_idx_final])
      
      beta_elim = pri_beta[d_j] +
        sum(weight * (n[obs_idx_final] - y[obs_idx_final]))
      
      overdose_prob = 1 - pbeta(target_prob, alpha_elim, beta_elim)
      
      if(extra_safe){
        is_overdose = overdose_prob > cutoff_elimin - offset
      }else{
        is_overdose = overdose_prob > cutoff_elimin
      }
      
      if (is_overdose) {
        # permanently eliminate this dose and all higher doses
        eliminate[d_j:n_dose] = TRUE
        break
      }
    }
    
    # record the final dose elimination status
    eliminated[trial, ] = eliminate
    
    ## Maximum Tolerated Dose (MTD) Selection
    admissible_set = (n > 0) & (!eliminate) # adimissble set
    adm_idx = which(admissible_set)
    if (is_earlystop || length(adm_idx) == 0) {
      dose_select[trial] = -1  # no dose should be selected as the MTD
    }else{
      ## posterior parameters for final toxicity estimation
      ## use a Beta(0.01, 0.01) prior and symmetric kernel borrowing
      if (shared) {
        post = post_par_all(
          n_dlt = y, 
          n_treated = n, 
          dose_set = dose_set_std, 
          pri_alpha = 0.01, 
          pri_beta = 0.01, 
          k_left = 0.2,
          k_right = 0.2,
          ref_gap = ref_gap
        )
        
        # restrict MTD candidates to admissible doses
        post_alpha = post$post_alpha[adm_idx]
        post_beta  = post$post_beta[adm_idx]
      } else {
        # same with the original keyboard design
        post_alpha = 0.01 + y[adm_idx]
        post_beta  = 0.01 + (n[adm_idx] - y[adm_idx])
      }
      
      tox_prob_hat = post_alpha / (post_alpha + post_beta)
      # tox_prob_hat_var = tox_prob_hat * (1 - tox_prob_hat) / (post_alpha + post_beta + 1)
      
      # whether or not monotonic of the estimated toxicity probability
      is_monotonic = all(diff(tox_prob_hat) >= -1e-10)
      is_monotonic_trial[trial] = is_monotonic
      
      if (!is_monotonic) {
        tox_prob_hat = pava(tox_prob_hat)
      }
      # tox_prob_hat = pava(tox_prob_hat, wt = tox_prob_hat_var)
      
      # break ties by adding an increasingly small number
      tox_prob_hat = tox_prob_hat + seq_along(tox_prob_hat) * 1e-10 
      
      # select dose closest to the target_prob as the MTD
      dose_select[trial] = adm_idx[ which.min(abs(tox_prob_hat - target_prob)) ]
    }# end MTD selection 
  }
  #------------------------ end trials -------------------------#
  
  #------------------------ begin performance metrics -----------------------#
  ## 1. accuracy
  # 1.1 percentage of correct selection (PCS)
  select_percent = as.vector(table(factor(dose_select, levels = c(1:n_dose, -1)))) / n_trial * 100
  is_all_ovedose = tox_prob[1] > target_prob + margin_right # ref. 18_Zhou_SiM & 18_Zhou_CCR
  if(is_all_ovedose){
    target_dose = n_dose + 1  # no dose should be selected as the MTD
  }else{
    target_dose = which.min(abs(tox_prob - target_prob))
  }
  PCS = select_percent[target_dose]
  
  # 1.2 percentage of correct allocation (PCA)
  n_patient_each_dose = colMeans(N)
  n_patient_mean = sum(N) / n_trial
  if(is_all_ovedose){
    PCA = 0
  }else{
    PCA = n_patient_each_dose[target_dose] / n_patient_mean * 100
  }
  
  ## 2. safety
  # 2.1 percentage of patients treated above the MTD (above_MTD)
  above_MTD = sum(n_patient_each_dose[tox_prob > target_prob] / n_patient_mean * 100)
  
  # 2.2 risk of overdosing (ROD)
  ROD60 = mean(rowSums(N[, tox_prob > target_prob, drop = FALSE]) > 0.6 * rowSums(N)) * 100
  ROD80 = mean(rowSums(N[, tox_prob > target_prob, drop = FALSE]) > 0.8 * rowSums(N)) * 100
  
  # 2.3 the number of DLT
  n_DLT = mean(rowSums(Y))
  
  ## 3. monotonic
  n_admissible_trial = sum(!is.na(is_monotonic_trial))
  if (n_admissible_trial > 0) {
    monotonic_percent = mean(is_monotonic_trial, na.rm = TRUE) * 100
  } else {
    monotonic_percent = NA_real_
  }
  
  ## 4. early termination and dose elimination
  # 4.1 early termination rate (ETR)
  earlystop_percent = mean(rowSums(N) < n_patient) * 100
  
  # 4.2 MTD elimination rate (MER)
  if (is_all_ovedose) {
    MTD_elimination_percent = NA_real_
  } else {
    MTD_elimination_percent = mean(eliminated[, target_dose]) * 100
  }
  
  # 4.3 average elimination rate of doses above the MTD (AER)
  if (is_all_ovedose || target_dose == n_dose) {
    above_MTD_elimination_percent = NA_real_
  } else {
    above_MTD_elimination_percent =
      mean(eliminated[, (target_dose + 1):n_dose, drop = FALSE]) * 100
  }
  
  ## 5. trial duration
  duration_mean = mean(duration)
  #------------------------ end performance metrics -----------------------#
  
  out = list(PCS = PCS, PCA = PCA,
             above_MTD = above_MTD, ROD60 = ROD60, ROD80 = ROD80,
             dose_select = dose_select, select_percent = select_percent,
             n_patient_mean = n_patient_mean, n_DLT = n_DLT,
             duration_mean = duration_mean,
             monotonic_percent = monotonic_percent,
             earlystop_percent = earlystop_percent,
             MTD_elimination_percent = MTD_elimination_percent,
             above_MTD_elimination_percent = above_MTD_elimination_percent,
             Y = Y, N = N)
  if (!light_return) {
    out$dose_Paths <- dose_Paths
    out$DLT_Paths  <- DLT_Paths
  }
  return(out)
}
