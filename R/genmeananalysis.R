# Declare global variables for R CMD check compliance
if (getRversion() >= "2.15.1") {
  utils::globalVariables(c(
    "Trait", "n", "Generation", "Mean", "Variance", "Mean_Variance", "Weighted_Variance",
    "Scaling_Test", "Parameter", "S.E", "T_Value", "Sig", "comment",
    "Genetic_Parameters", "Value", "Standard_Error", "chi_square",
    "xmin", "xmax", "Significance", "label_text", "SE"
  ))
}

#' Generation Summary Statistics for Generation Mean Analysis
#'
#' Computes summary statistics across generations for quantitative traits in Generation Mean Analysis (GMA).
#' Correctly extracts sample vectors across generations,
#' counts the number of sample observations (n), and calculates Mean, Variance, Mean_Variance (Variance / n),
#' and Weighted_Variance (1 / Mean_Variance) for each trait and generation.
#'
#' @param data A \code{data.frame} or \code{tibble} containing the experimental dataset.
#' @param Generation A character string specifying the column name representing generations.
#' @param Trait A character vector specifying the column name(s) of quantitative trait(s) to analyze.
#'
#' @return A \code{data.frame} with columns: \code{Trait}, \code{n}, \code{Generation}, \code{Mean},
#' \code{Variance}, \code{Mean_Variance}, and \code{Weighted_Variance}.
#'
#' @examples
#' {
#' data(data)
#' gen_summary(data = data, Generation = "Gen", Trait = c("PlantHeight", "GrainYield"))
#' }
#' @export
gen_summary <- function(data, Generation, Trait) {
  # Input validations
  if (!is.data.frame(data)) {
    stop("'data' must be a data.frame or tibble.")
  }
  if (!is.character(Generation) || length(Generation) != 1) {
    stop("'Generation' must be a single character string specifying the generation column name.")
  }
  if (!Generation %in% names(data)) {
    stop(paste0("Column '", Generation, "' not found in dataset."))
  }
  if (!is.character(Trait) || length(Trait) < 1) {
    stop("'Trait' must be a character vector of trait column name(s).")
  }

  missing_traits <- setdiff(Trait, names(data))
  if (length(missing_traits) > 0) {
    stop(paste0("Trait column(s) not found in dataset: ", paste(missing_traits, collapse = ", ")))
  }

  # Extract generation column as character vector
  gen_vec <- as.character(data[[Generation]])

  # Preserve generation levels order if factor, else unique values in appearance order
  gen_levels <- if (is.factor(data[[Generation]])) {
    levels(data[[Generation]])
  } else {
    unique(gen_vec)
  }
  gen_levels <- intersect(gen_levels, gen_vec)

  # Initialize results list
  results_list <- list()

  for (t_name in Trait) {
    trait_vec <- data[[t_name]]

    for (g_level in gen_levels) {
      # Extract sample values for the current generation as a 1D vector
      vals <- trait_vec[gen_vec == g_level]
      vals <- stats::na.omit(vals)

      # Sample size n under current generation and trait
      n_obs <- length(vals)

      if (n_obs == 0) {
        m_val  <- NA_real_
        v_val  <- NA_real_
        mv_val <- NA_real_
        wv_val <- NA_real_
      } else {
        m_val  <- mean(vals)
        v_val  <- if (n_obs > 1) stats::var(vals) else 0
        mv_val <- v_val / n_obs
        wv_val <- if (!is.na(mv_val) && mv_val > 0) 1 / mv_val else NA_real_
      }

      results_list[[length(results_list) + 1]] <- data.frame(
        Trait = t_name,
        n = n_obs,
        Generation = g_level,
        Mean = round(m_val, 2),
        Variance = round(v_val, 2),
        Mean_Variance = round(mv_val, 2),
        Weighted_Variance = round(wv_val, 2),
        stringsAsFactors = FALSE
      )
    }
  }

  # Combine all results into a single data frame
  res_df <- do.call(rbind, results_list)
  rownames(res_df) <- NULL

  return(res_df)
}


#' Mather's Scaling Tests for Generation Mean Analysis
#'
#' Performs Mather's scaling tests (A, B, C, and D) to evaluate the adequacy of the
#' simple additive-dominance model. Automatically identifies available generations
#' (P1, P2, F1, F2, BC1, BC2, and F3) and applies the correct formula for the D scale test
#' depending on whether backcrosses or F3 populations are present in the dataset.
#'
#' @param data A \code{data.frame} containing the experimental dataset.
#' @param Generation A character string specifying the generation column name.
#' @param Trait A character vector of quantitative trait column name(s) to analyze.
#' @param P1 Character string representing Parent 1 label (default = \code{"P1"}).
#' @param P2 Character string representing Parent 2 label (default = \code{"P2"}).
#' @param F1 Character string representing F1 generation label (default = \code{"F1"}).
#' @param F2 Character string representing F2 generation label (default = \code{"F2"}).
#' @param BC1 Character string representing Backcross 1 label (default = \code{"BC1"}).
#' @param BC2 Character string representing Backcross 2 label (default = \code{"BC2"}).
#' @param F3 Character string representing F3 generation label (default = \code{"F3"}).
#' @param alpha Numeric value specifying significance level (default = 0.05).
#'
#' @return A \code{data.frame} containing:
#' \item{Trait}{Name of the trait analyzed.}
#' \item{Scaling_Test}{Scale tested (\code{A}, \code{B}, \code{C}, \code{D}, or \code{D_F3}).}
#' \item{Parameter}{Estimated scale parameter value.}
#' \item{S.E}{Standard error of the scale parameter.}
#' \item{T_Value}{Calculated t-statistic.}
#' \item{Sig}{Significance indicator (\code{"*"} if significant, \code{"ns"} if non-significant).}
#' \item{comment}{Interpretation of model support.}
#' @examples
#' {
#' data(data)
#' scaling_test(data=data, Generation="Gen", Trait=c("PlantHeight", "GrainYield","EffTillers"),
#'  P1 = "P1", P2 = "P2", F1 = "F1", F2 = "F2", BC1 = "BC1", BC2 = "BC2", F3 = "F3",alpha = 0.05)
#' }
#' @export
scaling_test <- function(data, Generation, Trait,
                         P1 = "P1", P2 = "P2", F1 = "F1", F2 = "F2",
                         BC1 = "BC1", BC2 = "BC2", F3 = "F3",
                         alpha = 0.05) {

  # Input Validations
  if (!is.data.frame(data)) stop("'data' must be a data.frame.")
  if (!is.character(Generation) || length(Generation) != 1) {
    stop("'Generation' must be a single character string.")
  }
  if (!Generation %in% names(data)) {
    stop(paste0("Column '", Generation, "' not found in dataset."))
  }
  if (!is.character(Trait) || length(Trait) < 1) {
    stop("'Trait' must be a character vector.")
  }

  missing_traits <- setdiff(Trait, names(data))
  if (length(missing_traits) > 0) {
    stop(paste0("Trait column(s) not found: ", paste(missing_traits, collapse = ", ")))
  }

  avail_gens <- unique(as.character(data[[Generation]]))

  required_base <- c(P1, P2, F1, F2)
  missing_base <- setdiff(required_base, avail_gens)
  if (length(missing_base) > 0) {
    stop(paste0("Required base generation(s) not found in dataset: ", paste(missing_base, collapse = ", ")))
  }

  has_bc <- (BC1 %in% avail_gens) && (BC2 %in% avail_gens)
  has_f3 <- F3 %in% avail_gens

  if (!has_bc && !has_f3) {
    stop("Dataset must contain either Backcross generations (BC1 & BC2) or F3 generation to compute scaling tests.")
  }

  crit_t <- stats::qnorm(1 - alpha / 2)
  results_list <- list()

  for (t_name in Trait) {
    get_stats <- function(g_code) {
      vals <- stats::na.omit(data[[t_name]][as.character(data[[Generation]]) == g_code])
      n_obs <- length(vals)
      if (n_obs == 0) return(list(m = NA_real_, v_m = NA_real_))
      m_val <- mean(vals)
      v_val <- if (n_obs > 1) stats::var(vals) else 0
      return(list(m = m_val, v_m = v_val / n_obs))
    }

    p1_st <- get_stats(P1); p2_st <- get_stats(P2)
    f1_st <- get_stats(F1); f2_st <- get_stats(F2)

    m_p1 <- p1_st$m; vm_p1 <- p1_st$v_m
    m_p2 <- p2_st$m; vm_p2 <- p2_st$v_m
    m_f1 <- f1_st$m; vm_f1 <- f1_st$v_m
    m_f2 <- f2_st$m; vm_f2 <- f2_st$v_m

    scales <- list()

    if (has_bc) {
      bc1_st <- get_stats(BC1); bc2_st <- get_stats(BC2)
      m_bc1 <- bc1_st$m; vm_bc1 <- bc1_st$v_m
      m_bc2 <- bc2_st$m; vm_bc2 <- bc2_st$v_m

      val_A <- 2 * m_bc1 - m_p1 - m_f1
      se_A  <- sqrt(4 * vm_bc1 + vm_p1 + vm_f1)
      scales[[length(scales) + 1]] <- list(name = "A", val = val_A, se = se_A)

      val_B <- 2 * m_bc2 - m_p2 - m_f1
      se_B  <- sqrt(4 * vm_bc2 + vm_p2 + vm_f1)
      scales[[length(scales) + 1]] <- list(name = "B", val = val_B, se = se_B)
    }

    val_C <- 4 * m_f2 - 2 * m_f1 - m_p1 - m_p2
    se_C  <- sqrt(16 * vm_f2 + 4 * vm_f1 + vm_p1 + vm_p2)
    scales[[length(scales) + 1]] <- list(name = "C", val = val_C, se = se_C)

    if (has_bc) {
      bc1_st <- get_stats(BC1); bc2_st <- get_stats(BC2)
      m_bc1 <- bc1_st$m; vm_bc1 <- bc1_st$v_m
      m_bc2 <- bc2_st$m; vm_bc2 <- bc2_st$v_m

      val_D <- 2 * m_f2 - m_bc1 - m_bc2
      se_D  <- sqrt(4 * vm_f2 + vm_bc1 + vm_bc2)
      scales[[length(scales) + 1]] <- list(name = "D", val = val_D, se = se_D)
    }

    if (has_f3) {
      f3_st <- get_stats(F3)
      m_f3 <- f3_st$m; vm_f3 <- f3_st$v_m

      val_D_f3 <- 4 * m_f3 - 2 * m_f2 - m_p1 - m_p2
      se_D_f3  <- sqrt(16 * vm_f3 + 4 * vm_f2 + vm_p1 + vm_p2)

      lbl <- if (has_bc) "D_F3" else "D"
      scales[[length(scales) + 1]] <- list(name = lbl, val = val_D_f3, se = se_D_f3)
    }

    for (s in scales) {
      t_val <- s$val / s$se
      sig_flag <- if (abs(t_val) > crit_t) "*" else "ns"
      comm <- if (sig_flag == "*") "Doesn't support the additive dominance model" else "Supports the additive dominance model"

      results_list[[length(results_list) + 1]] <- data.frame(
        Trait = t_name,
        Scaling_Test = s$name,
        Parameter = round(s$val, 2),
        S.E = round(s$se, 2),
        T_Value = round(t_val, 2),
        Sig = sig_flag,
        comment = comm,
        stringsAsFactors = FALSE
      )
    }
  }

  return(do.call(rbind, results_list))
}



#' Cavalli's Joint Scaling Test for Generation Mean Analysis
#'
#' Fits a 3-parameter model (m, d, h) using Weighted Least Squares (WLS) regression across available generations
#' and performs a Chi-Square goodness-of-fit test.
#'
#' @param data A \code{data.frame} containing the experimental dataset.
#' @param Generation A character string specifying the generation column name.
#' @param Trait A character vector of quantitative trait column name(s).
#' @param P1 Character string representing Parent 1 label (default = \code{"P1"}).
#' @param P2 Character string representing Parent 2 label (default = \code{"P2"}).
#' @param F1 Character string representing F1 generation label (default = \code{"F1"}).
#' @param F2 Character string representing F2 generation label (default = \code{"F2"}).
#' @param BC1 Character string representing Backcross 1 label (default = \code{"BC1"}).
#' @param BC2 Character string representing Backcross 2 label (default = \code{"BC2"}).
#' @param alpha Numeric value specifying significance level (default = 0.05).
#'
#' @return A list containing:
#' \item{parameters}{A \code{data.frame} of estimated genetic parameters (m, d, h), SE, and significance.}
#' \item{goodness_of_fit}{A \code{data.frame} of Chi-Square goodness-of-fit statistic and p-value.}
#' \item{obs_vs_exp}{Detailed \code{data.frame} comparing observed vs expected generation means.}
#'
#' @examples
#' {
#' data(data)
#' res <- joint_scaling(data = data, Generation = "Gen", Trait = c("PlantHeight", "GrainYield"),
#' P1 = "P1", P2 = "P2", F1 = "F1", F2 = "F2", BC1 = "BC1", BC2 = "BC2",alpha = 0.05)
#' print(res)
#' res$parameters
#' res$goodness_of_fit
#' }
#' @export
joint_scaling <- function(data, Generation, Trait,
                          P1 = "P1", P2 = "P2", F1 = "F1", F2 = "F2",
                          BC1 = "BC1", BC2 = "BC2",
                          alpha = 0.05) {
  # Input Validation
  if (!is.data.frame(data)) stop("'data' must be a data.frame.")
  if (!is.character(Generation) || length(Generation) != 1) stop("'Generation' must be a single character string.")
  if (!Generation %in% names(data)) stop(paste0("Column '", Generation, "' not found in dataset."))
  if (!is.character(Trait) || length(Trait) < 1) stop("'Trait' must be a character vector.")

  crit_t <- stats::qnorm(1 - alpha / 2)
  gens <- c(P1, P2, F1, F2, BC1, BC2)

  X <- matrix(c(
    1, 1.0,  0.0,  # P1
    1, -1.0,  0.0,  # P2
    1, 0.0,  1.0,  # F1
    1,  0.0,  0.5,  # F2
    1,  0.5,  0.5,  # BC1
    1, -0.5,  0.5   # BC2
  ), nrow = 6, ncol = 3, byrow = TRUE)
  colnames(X) <- c("m", "d", "h")
  rownames(X) <- gens

  param_list <- list()
  gof_list <- list()
  obs_exp_list <- list()

  for (t_name in Trait) {
    Y <- numeric(6)
    W_diag <- numeric(6)

    for (i in seq_along(gens)) {
      g_code <- gens[i]
      vals <- stats::na.omit(data[[t_name]][as.character(data[[Generation]]) == g_code])
      n_obs <- length(vals)
      if (n_obs == 0) stop(paste0("No observations found for generation ", g_code, " in trait ", t_name))
      m_val <- mean(vals)
      v_val <- if (n_obs > 1) stats::var(vals) else 0
      mv_val <- v_val / n_obs

      Y[i] <- m_val
      W_diag[i] <- 1 / mv_val
    }

    W <- diag(W_diag)

    XtWX <- t(X) %*% W %*% X
    XtWX_inv <- solve(XtWX)
    beta <- XtWX_inv %*% t(X) %*% W %*% Y
    se_beta <- sqrt(diag(XtWX_inv))

    param_names <- c("m", "d", "h")
    for (j in 1:3) {
      val <- beta[j]
      se <- se_beta[j]
      t_val <- val / se
      sig <- if (abs(t_val) > crit_t) "*" else "ns"

      param_list[[length(param_list) + 1]] <- data.frame(
        Trait = t_name,
        Genetic_Parameters = param_names[j],
        Value = round(val, 2),
        Standard_Error = round(se, 2),
        Sig = sig,
        stringsAsFactors = FALSE
      )
    }

    Y_exp <- X %*% beta
    chi2_contrib <- W_diag * (Y - Y_exp)^2
    total_chi2 <- sum(chi2_contrib)
    df_chi <- length(Y) - ncol(X)
    p_val <- 1 - stats::pchisq(total_chi2, df = df_chi)

    gof_list[[length(gof_list) + 1]] <- data.frame(
      Trait = t_name,
      chi_square = round(total_chi2, 2),
      df = df_chi,
      p_value = round(p_val, 4),
      stringsAsFactors = FALSE
    )

    for (i in seq_along(gens)) {
      obs_exp_list[[length(obs_exp_list) + 1]] <- data.frame(
        Trait = t_name,
        Generation = gens[i],
        Observed = round(Y[i], 2),
        Expected = round(Y_exp[i], 2),
        chi_square = round(chi2_contrib[i], 2),
        stringsAsFactors = FALSE
      )
    }
  }

  return(list(
    parameters = do.call(rbind, param_list),
    goodness_of_fit = do.call(rbind, gof_list),
    obs_vs_exp = do.call(rbind, obs_exp_list)
  ))
}




#' Genetic Parameters Fit Model for Generation Mean Analysis
#'
#' Estimates genetic parameters (m, d, h, i, j, l) for quantitative traits in Generation Mean Analysis (GMA)
#' under 3-parameter, 5-parameter, or 6-parameter models. Includes parameter values, variance,
#' standard error, and statistical significance.
#'
#' @param data A \code{data.frame} or \code{tibble} containing the experimental dataset.
#' @param Generation A character string specifying the generation column name (e.g., \code{"Gen"}).
#' @param Trait A character vector specifying the trait column name(s) to analyze.
#' @param model Numeric or character model type: \code{3} (m, d, h), \code{5} (m, d, h, i, l), or \code{6} (m, d, h, i, j, l). Default is \code{6}.
#' @param P1 Character string representing Parent 1 label (default = \code{"P1"}).
#' @param P2 Character string representing Parent 2 label (default = \code{"P2"}).
#' @param F1 Character string representing F1 generation label (default = \code{"F1"}).
#' @param F2 Character string representing F2 generation label (default = \code{"F2"}).
#' @param BC1 Character string representing Backcross 1 label (default = \code{"BC1"}).
#' @param BC2 Character string representing Backcross 2 label (default = \code{"BC2"}).
#' @param F3 Character string representing F3 generation label (default = \code{"F3"}).
#' @param alpha Numeric value specifying significance level (default = 0.05).
#'
#' @return A \code{data.frame} with columns: \code{Trait}, \code{Parameter}, \code{Value}, \code{Variance}, \code{Standard_Error}, and \code{Significance}.
#'
#' @examples
#' {
#' data(data)
#' parameter_fit(data = data, Generation = "Gen", Trait = c("PlantHeight", "GrainYield"), model = 6,
#' P1 = "P1", P2 = "P2", F1 = "F1", F2 = "F2", BC1 = "BC1", BC2 = "BC2",alpha = 0.05)
#' }
#' @export
parameter_fit <- function(data, Generation, Trait, model = 6,
                          P1 = "P1", P2 = "P2", F1 = "F1", F2 = "F2",
                          BC1 = "BC1", BC2 = "BC2", F3 = "F3",
                          alpha = 0.05) {

  # Input Validations
  if (!is.data.frame(data)) stop("'data' must be a data.frame or tibble.")
  if (!is.character(Generation) || length(Generation) != 1) {
    stop("'Generation' must be a single character string specifying the generation column name.")
  }
  if (!Generation %in% names(data)) stop(paste0("Column '", Generation, "' not found in dataset."))
  if (!is.character(Trait) || length(Trait) < 1) stop("'Trait' must be a character vector of trait column name(s).")

  missing_traits <- setdiff(Trait, names(data))
  if (length(missing_traits) > 0) {
    stop(paste0("Trait column(s) not found in dataset: ", paste(missing_traits, collapse = ", ")))
  }

  model_num <- as.numeric(model)
  if (is.na(model_num) || !model_num %in% c(3, 5, 6)) {
    stop("'model' must be 3, 5, or 6.")
  }

  avail_gens <- unique(as.character(data[[Generation]]))

  # Check required generations per model
  if (model_num == 3 || model_num == 6) {
    req_gens <- c(P1, P2, F1, F2, BC1, BC2)
    missing_gens <- setdiff(req_gens, avail_gens)
    if (length(missing_gens) > 0) {
      stop(paste0("Model ", model_num, " requires generations: ", paste(req_gens, collapse = ", "),
                  ". Missing: ", paste(missing_gens, collapse = ", ")))
    }
  } else if (model_num == 5) {
    req_gens <- c(P1, P2, F1, F2, F3)
    missing_gens <- setdiff(req_gens, avail_gens)
    if (length(missing_gens) > 0) {
      stop(paste0("Model 5 requires generations: ", paste(req_gens, collapse = ", "),
                  ". Missing: ", paste(missing_gens, collapse = ", ")))
    }
  }

  crit_t <- stats::qnorm(1 - alpha / 2)
  gen_vec <- as.character(data[[Generation]])
  results_list <- list()

  for (t_name in Trait) {
    trait_vec <- data[[t_name]]

    # Helper to calculate mean and variance of mean (v / n) for a generation
    get_gen_stats <- function(g_code) {
      vals <- stats::na.omit(trait_vec[gen_vec == g_code])
      n_obs <- length(vals)
      if (n_obs == 0) stop(paste0("No observations found for generation ", g_code, " in trait ", t_name))
      m_val <- mean(vals)
      v_val <- if (n_obs > 1) stats::var(vals) else 0
      return(list(m = m_val, vm = v_val / n_obs))
    }

    params <- list()

    if (model_num == 6) {
      # 6-Parameter Model (Hayman 1958 / Jinks & Jones 1958)
      p1_st <- get_gen_stats(P1); m_p1 <- p1_st$m; vm_p1 <- p1_st$vm
      p2_st <- get_gen_stats(P2); m_p2 <- p2_st$m; vm_p2 <- p2_st$vm
      f1_st <- get_gen_stats(F1); m_f1 <- f1_st$m; vm_f1 <- f1_st$vm
      f2_st <- get_gen_stats(F2); m_f2 <- f2_st$m; vm_f2 <- f2_st$vm
      bc1_st <- get_gen_stats(BC1); m_bc1 <- bc1_st$m; vm_bc1 <- bc1_st$vm
      bc2_st <- get_gen_stats(BC2); m_bc2 <- bc2_st$m; vm_bc2 <- bc2_st$vm

      # m = 0.5*P1 + 0.5*P2 + 4*F2 - 2*BC1 - 2*BC2
      v_m <- 0.5 * m_p1 + 0.5 * m_p2 + 4 * m_f2 - 2 * m_bc1 - 2 * m_bc2
      var_m <- 0.25 * vm_p1 + 0.25 * vm_p2 + 16 * vm_f2 + 4 * vm_bc1 + 4 * vm_bc2
      se_m <- sqrt(var_m)

      # d = 0.5*P1 - 0.5*P2
      v_d <- 0.5 * m_p1 - 0.5 * m_p2
      var_d <- 0.25 * vm_p1 + 0.25 * vm_p2
      se_d <- sqrt(var_d)

      # h = 6*BC1 + 6*BC2 - 8*F2 - F1 - 1.5*P1 - 1.5*P2
      v_h <- 6 * m_bc1 + 6 * m_bc2 - 8 * m_f2 - m_f1 - 1.5 * m_p1 - 1.5 * m_p2
      var_h <- 36 * vm_bc1 + 36 * vm_bc2 + 64 * vm_f2 + vm_f1 + 2.25 * vm_p1 + 2.25 * vm_p2
      se_h <- sqrt(var_h)

      # i = 2*BC1 + 2*BC2 - 4*F2
      v_i <- 2 * m_bc1 + 2 * m_bc2 - 4 * m_f2
      var_i <- 4 * vm_bc1 + 4 * vm_bc2 + 16 * vm_f2
      se_i <- sqrt(var_i)

      # j = 2*BC1 - 2*BC2 - P1 + P2
      v_j <- 2 * m_bc1 - 2 * m_bc2 - m_p1 + m_p2
      var_j <- 4 * vm_bc1 + 4 * vm_bc2 + vm_p1 + vm_p2
      se_j <- sqrt(var_j)

      # l = P1 + P2 + 2*F1 + 4*F2 - 4*BC1 - 4*BC2
      v_l <- m_p1 + m_p2 + 2 * m_f1 + 4 * m_f2 - 4 * m_bc1 - 4 * m_bc2
      var_l <- vm_p1 + vm_p2 + 4 * vm_f1 + 16 * vm_f2 + 16 * vm_bc1 + 16 * vm_bc2
      se_l <- sqrt(var_l)

      params <- list(
        list(name = "m", val = v_m, var = var_m, se = se_m),
        list(name = "d", val = v_d, var = var_d, se = se_d),
        list(name = "h", val = v_h, var = var_h, se = se_h),
        list(name = "i", val = v_i, var = var_i, se = se_i),
        list(name = "j", val = v_j, var = var_j, se = se_j),
        list(name = "l", val = v_l, se = se_l, var = var_l)
      )

    } else if (model_num == 5) {
      # 5-Parameter Model (Hayman 1958 with F3 generation)
      p1_st <- get_gen_stats(P1); m_p1 <- p1_st$m; vm_p1 <- p1_st$vm
      p2_st <- get_gen_stats(P2); m_p2 <- p2_st$m; vm_p2 <- p2_st$vm
      f1_st <- get_gen_stats(F1); m_f1 <- f1_st$m; vm_f1 <- f1_st$vm
      f2_st <- get_gen_stats(F2); m_f2 <- f2_st$m; vm_f2 <- f2_st$vm
      f3_st <- get_gen_stats(F3); m_f3 <- f3_st$m; vm_f3 <- f3_st$vm

      # m = F2
      v_m <- m_f2
      var_m <- vm_f2
      se_m <- sqrt(var_m)

      # d = 0.5*P1 - 0.5*P2
      v_d <- 0.5 * m_p1 - 0.5 * m_p2
      var_d <- 0.25 * (vm_p1 + vm_p2)
      se_d <- sqrt(var_d)

      # h = (4*F1 + 12*F2 - 16*F3) / 6
      v_h <- (4 * m_f1 + 12 * m_f2 - 16 * m_f3) / 6
      var_h <- (16 * vm_f1 + 144 * vm_f2 + 256 * vm_f3) / 36
      se_h <- sqrt(var_h)

      # l = (16*F3 - 24*F2 + 8*F1) / 3
      v_l <- (16 * m_f3 - 24 * m_f2 + 8 * m_f1) / 3
      var_l <- (256 * vm_f3 + 576 * vm_f2 + 64 * vm_f1) / 9
      se_l <- sqrt(var_l)

      # i = P1 - F2 + 0.5*(P1 - P2 + h) - 0.25*l
      v_i <- m_p1 - m_f2 + 0.5 * (m_p1 - m_p2 + v_h) - 0.25 * v_l
      var_i <- vm_p1 + vm_f2 + 0.25 * (vm_p1 + vm_p2 + var_h) + 0.0625 * var_l
      se_i <- sqrt(var_i)

      params <- list(
        list(name = "m", val = v_m, var = var_m, se = se_m),
        list(name = "d", val = v_d, var = var_d, se = se_d),
        list(name = "h", val = v_h, var = var_h, se = se_h),
        list(name = "i", val = v_i, var = var_i, se = se_i),
        list(name = "l", val = v_l, var = var_l, se = se_l)
      )

    } else if (model_num == 3) {
      # 3-Parameter Model (Cavalli Joint Scaling WLS or Jinks & Jones)
      p1_st <- get_gen_stats(P1); m_p1 <- p1_st$m; vm_p1 <- p1_st$vm
      p2_st <- get_gen_stats(P2); m_p2 <- p2_st$m; vm_p2 <- p2_st$vm
      f1_st <- get_gen_stats(F1); m_f1 <- f1_st$m; vm_f1 <- f1_st$vm
      f2_st <- get_gen_stats(F2); m_f2 <- f2_st$m; vm_f2 <- f2_st$vm
      bc1_st <- get_gen_stats(BC1); m_bc1 <- bc1_st$m; vm_bc1 <- bc1_st$vm
      bc2_st <- get_gen_stats(BC2); m_bc2 <- bc2_st$m; vm_bc2 <- bc2_st$vm

      X <- matrix(c(
        1,  1.0,  0.0,
        1, -1.0,  0.0,
        1,  0.0,  1.0,
        1,  0.0,  0.5,
        1,  0.5,  0.5,
        1, -0.5,  0.5
      ), nrow = 6, ncol = 3, byrow = TRUE)

      Y <- c(m_p1, m_p2, m_f1, m_f2, m_bc1, m_bc2)
      W_diag <- c(1/vm_p1, 1/vm_p2, 1/vm_f1, 1/vm_f2, 1/vm_bc1, 1/vm_bc2)
      W <- diag(W_diag)

      XtWX_inv <- solve(t(X) %*% W %*% X)
      beta <- XtWX_inv %*% t(X) %*% W %*% Y
      var_beta <- diag(XtWX_inv)
      se_beta <- sqrt(var_beta)

      params <- list(
        list(name = "m", val = beta[1], var = var_beta[1], se = se_beta[1]),
        list(name = "d", val = beta[2], var = var_beta[2], se = se_beta[2]),
        list(name = "h", val = beta[3], var = var_beta[3], se = se_beta[3])
      )
    }

    # Store parameter results
    for (p in params) {
      t_val <- p$val / p$se
      sig_flag <- if (!is.na(t_val) && abs(t_val) > crit_t) "*" else "ns"

      results_list[[length(results_list) + 1]] <- data.frame(
        Trait = t_name,
        Parameter = p$name,
        Value = round(p$val, 2),
        Variance = round(p$var, 2),
        Standard_Error = round(p$se, 2),
        Significance = sig_flag,
        stringsAsFactors = FALSE
      )
    }
  }

  res_df <- do.call(rbind, results_list)
  rownames(res_df) <- NULL
  return(res_df)
}




#' Observed vs Expected Generation Means and Goodness of Fit for GMA
#'
#' Calculates the Observed vs Expected Generation Means table and Chi-Square Goodness-of-Fit statistic
#' for Generation Mean Analysis under 3-parameter, 5-parameter, or 6-parameter models.
#'
#' @param data A \code{data.frame} or \code{tibble} containing the experimental dataset.
#' @param Generation A character string specifying the generation column name (e.g., \code{"Gen"}).
#' @param Trait A character vector specifying quantitative trait column name(s) to analyze.
#' @param model Numeric or character model type: \code{3}, \code{5}, or \code{6}. Default is \code{6}.
#' @param P1 Character string representing Parent 1 label (default = \code{"P1"}).
#' @param P2 Character string representing Parent 2 label (default = \code{"P2"}).
#' @param F1 Character string representing F1 generation label (default = \code{"F1"}).
#' @param F2 Character string representing F2 generation label (default = \code{"F2"}).
#' @param BC1 Character string representing Backcross 1 label (default = \code{"BC1"}).
#' @param BC2 Character string representing Backcross 2 label (default = \code{"BC2"}).
#' @param F3 Character string representing F3 generation label (default = \code{"F3"}).
#' @param alpha Numeric value specifying significance level (default = 0.05).
#' @param retain_significant_only Logical value; if \code{TRUE} (default), sets non-significant parameter estimates (t <= critical_t) to 0 when computing expected generation means.
#'
#' @return A list containing two data.frames:
#' \item{obs_vs_exp}{Table of Trait, Generation, Observed Mean, Expected Mean, Weight, and chisqr.}
#' \item{goodness_of_fit}{Table of Trait, Chi-Square, Degrees of Freedom (df), p-value, and comment.}
#'
#' @examples
#' {
#' data(data)
#' result <- generation_mean_fit(data = data, Generation = "Gen",
#' Trait = c("PlantHeight", "GrainYield","EffTillers"), model = 6,
#' P1 = "P1", P2 = "P2", F1 = "F1", F2 = "F2", BC1 = "BC1", BC2 = "BC2", F3 = "F3",
#' alpha = 0.05)
#' result$obs_vs_exp
#' result$goodness_of_fit
#' }
#' @export
generation_mean_fit <- function(data, Generation, Trait, model = 6,
                                P1 = "P1", P2 = "P2", F1 = "F1", F2 = "F2",
                                BC1 = "BC1", BC2 = "BC2", F3 = "F3",
                                alpha = 0.05, retain_significant_only = TRUE) {

  if (!is.data.frame(data)) stop("'data' must be a data.frame or tibble.")
  if (!is.character(Generation) || length(Generation) != 1) {
    stop("'Generation' must be a single character string specifying the generation column name.")
  }
  if (!Generation %in% names(data)) stop(paste0("Column '", Generation, "' not found in dataset."))
  if (!is.character(Trait) || length(Trait) < 1) stop("'Trait' must be a character vector of trait column name(s).")

  missing_traits <- setdiff(Trait, names(data))
  if (length(missing_traits) > 0) {
    stop(paste0("Trait column(s) not found in dataset: ", paste(missing_traits, collapse = ", ")))
  }

  model_num <- as.numeric(model)
  if (is.na(model_num) || !model_num %in% c(3, 5, 6)) {
    stop("'model' must be 3, 5, or 6.")
  }

  crit_t <- stats::qnorm(1 - alpha / 2)
  gen_vec <- as.character(data[[Generation]])

  obs_exp_list <- list()
  gof_list <- list()

  for (t_name in Trait) {
    trait_vec <- data[[t_name]]

    get_gen_stats <- function(g_code) {
      vals <- stats::na.omit(trait_vec[gen_vec == g_code])
      n_obs <- length(vals)
      if (n_obs == 0) stop(paste0("No observations found for generation ", g_code, " in trait ", t_name))
      m_val <- mean(vals)
      v_val <- if (n_obs > 1) stats::var(vals) else 0
      mv_val <- v_val / n_obs
      return(list(m = m_val, vm = mv_val, w = if (!is.na(mv_val) && mv_val > 0) 1/mv_val else 0))
    }

    if (model_num == 6) {
      gens <- c(P1, P2, F1, F2, BC1, BC2)
      st <- lapply(gens, get_gen_stats)
      names(st) <- gens

      p1 <- st[[P1]]; p2 <- st[[P2]]; f1 <- st[[F1]]; f2 <- st[[F2]]; bc1 <- st[[BC1]]; bc2 <- st[[BC2]]

      m_val <- 0.5 * p1$m + 0.5 * p2$m + 4 * f2$m - 2 * bc1$m - 2 * bc2$m
      d_val <- 0.5 * p1$m - 0.5 * p2$m
      h_val <- 6 * bc1$m + 6 * bc2$m - 8 * f2$m - f1$m - 1.5 * p1$m - 1.5 * p2$m
      i_val <- 2 * bc1$m + 2 * bc2$m - 4 * f2$m
      j_val <- 2 * bc1$m - 2 * bc2$m - p1$m + p2$m
      l_val <- p1$m + p2$m + 2 * f1$m + 4 * f2$m - 4 * bc1$m - 4 * bc2$m

      se_m <- sqrt(0.25 * p1$vm + 0.25 * p2$vm + 16 * f2$vm + 4 * bc1$vm + 4 * bc2$vm)
      se_d <- sqrt(0.25 * p1$vm + 0.25 * p2$vm)
      se_h <- sqrt(36 * bc1$vm + 36 * bc2$vm + 64 * f2$vm + f1$vm + 2.25 * p1$vm + 2.25 * p2$vm)
      se_i <- sqrt(4 * bc1$vm + 4 * bc2$vm + 16 * f2$vm)
      se_j <- sqrt(4 * bc1$vm + 4 * bc2$vm + p1$vm + p2$vm)
      se_l <- sqrt(p1$vm + p2$vm + 4 * f1$vm + 16 * f2$vm + 16 * bc1$vm + 16 * bc2$vm)

      vals <- c(m = m_val, d = d_val, h = h_val, i = i_val, j = j_val, l = l_val)
      ses  <- c(m = se_m,  d = se_d,  h = se_h,  i = se_i,  j = se_j,  l = se_l)

      t_vals <- vals / ses
      sig_flags <- abs(t_vals) > crit_t

      if (retain_significant_only) {
        use_vals <- ifelse(sig_flags, vals, 0)
        n_sig <- sum(sig_flags)
      } else {
        use_vals <- vals
        n_sig <- 6
      }

      names(use_vals) <- c("m", "d", "h", "i", "j", "l")

      m_u <- use_vals["m"]; d_u <- use_vals["d"]; h_u <- use_vals["h"]
      i_u <- use_vals["i"]; j_u <- use_vals["j"]; l_u <- use_vals["l"]

      exp_means <- c(
        m_u + d_u + i_u,
        m_u - d_u + i_u,
        m_u + h_u + l_u,
        m_u + 0.5 * h_u + 0.25 * l_u,
        m_u + 0.5 * d_u + 0.5 * h_u + 0.25 * i_u + 0.25 * j_u + 0.25 * l_u,
        m_u - 0.5 * d_u + 0.5 * h_u + 0.25 * i_u - 0.25 * j_u + 0.25 * l_u
      )
      names(exp_means) <- gens

      df_val <- max(0, 6 - n_sig)

    } else if (model_num == 5) {
      gens <- c(P1, P2, F1, F2, F3)
      st <- lapply(gens, get_gen_stats)
      names(st) <- gens

      p1 <- st[[P1]]; p2 <- st[[P2]]; f1 <- st[[F1]]; f2 <- st[[F2]]; f3 <- st[[F3]]

      m_val <- f2$m
      d_val <- 0.5 * p1$m - 0.5 * p2$m
      h_val <- (4 * f1$m + 12 * f2$m - 16 * f3$m) / 6
      l_val <- (16 * f3$m - 24 * f2$m + 8 * f1$m) / 3
      i_val <- p1$m - f2$m + 0.5 * (p1$m - p2$m + h_val) - 0.25 * l_val

      se_m <- sqrt(f2$vm)
      se_d <- sqrt(0.25 * (p1$vm + p2$vm))
      se_h <- sqrt((16 * f1$vm + 144 * f2$vm + 256 * f3$vm) / 36)
      se_l <- sqrt((256 * f3$vm + 576 * f2$vm + 64 * f1$vm) / 9)
      se_i <- sqrt(p1$vm + f2$vm + 0.25 * (p1$vm + p2$vm + se_h^2) + 0.0625 * se_l^2)

      vals <- c(m = m_val, d = d_val, h = h_val, i = i_val, l = l_val)
      ses  <- c(m = se_m,  d = se_d,  h = se_h,  i = se_i,  l = se_l)

      t_vals <- vals / ses
      sig_flags <- abs(t_vals) > crit_t

      if (retain_significant_only) {
        use_vals <- ifelse(sig_flags, vals, 0)
        n_sig <- sum(sig_flags)
      } else {
        use_vals <- vals
        n_sig <- 5
      }
      names(use_vals) <- c("m", "d", "h", "i", "l")

      m_u <- use_vals["m"]; d_u <- use_vals["d"]; h_u <- use_vals["h"]
      i_u <- use_vals["i"]; l_u <- use_vals["l"]

      exp_means <- c(
        m_u + d_u + i_u,
        m_u - d_u + i_u,
        m_u + h_u + l_u,
        m_u + 0.5 * h_u + 0.25 * l_u,
        m_u + 0.25 * h_u + 0.0625 * l_u
      )
      names(exp_means) <- gens

      df_val <- max(0, 5 - n_sig)

    } else if (model_num == 3) {
      gens <- c(P1, P2, F1, F2, BC1, BC2)
      st <- lapply(gens, get_gen_stats)
      names(st) <- gens

      p1 <- st[[P1]]; p2 <- st[[P2]]; f1 <- st[[F1]]; f2 <- st[[F2]]; bc1 <- st[[BC1]]; bc2 <- st[[BC2]]

      X <- matrix(c(
        1,  1.0,  0.0,
        1, -1.0,  0.0,
        1,  0.0,  1.0,
        1,  0.0,  0.5,
        1,  0.5,  0.5,
        1, -0.5,  0.5
      ), nrow = 6, ncol = 3, byrow = TRUE)

      Y <- c(p1$m, p2$m, f1$m, f2$m, bc1$m, bc2$m)
      W_diag <- c(p1$w, p2$w, f1$w, f2$w, bc1$w, bc2$w)
      W <- diag(W_diag)

      XtWX_inv <- solve(t(X) %*% W %*% X)
      beta <- XtWX_inv %*% t(X) %*% W %*% Y

      exp_vec <- as.vector(X %*% beta)
      names(exp_vec) <- gens
      exp_means <- exp_vec
      df_val <- 6 - 3
    }

    tot_chi2 <- 0
    for (g in names(exp_means)) {
      obs <- st[[g]]$m
      exp_m <- exp_means[g]
      w_val <- st[[g]]$w
      chi2_c <- w_val * (obs - exp_m)^2
      tot_chi2 <- tot_chi2 + chi2_c

      obs_exp_list[[length(obs_exp_list) + 1]] <- data.frame(
        Trait = t_name,
        Generation = g,
        Observed = round(obs, 2),
        Expected = round(exp_m, 2),
        Weight = round(w_val, 2),
        chisqr = round(chi2_c, 2),
        stringsAsFactors = FALSE
      )
    }

    p_val <- if (df_val > 0) 1 - stats::pchisq(tot_chi2, df = df_val) else 1.0
    comm <- if (p_val < alpha) "Model does not fit the data" else "Model fits the data"

    gof_list[[length(gof_list) + 1]] <- data.frame(
      Trait = t_name,
      chi_square = round(tot_chi2, 2),
      df = df_val,
      p_value = round(p_val, 4),
      comment = comm,
      stringsAsFactors = FALSE
    )
  }

  res_obs_exp <- do.call(rbind, obs_exp_list)
  res_gof <- do.call(rbind, gof_list)
  rownames(res_obs_exp) <- NULL
  rownames(res_gof) <- NULL

  return(list(
    obs_vs_exp = res_obs_exp,
    goodness_of_fit = res_gof
  ))
}



#' Plot Mather's Scaling Tests
#'
#' @description
#' Generates a horizontal point-range plot of Mather's A, B, C, and D scaling tests
#' for a specified quantitative trait.
#'
#' @param data A \code{data.frame} or \code{tibble} containing the experimental dataset.
#' @param Generation A character string specifying the generation column name (e.g., \code{"Gen"}).
#' @param Trait A character string specifying the single quantitative trait column name to plot.
#' @param alpha Numeric value specifying significance level (default = 0.05).
#' @param P1 Character string representing Parent 1 label (default = \code{"P1"}).
#' @param P2 Character string representing Parent 2 label (default = \code{"P2"}).
#' @param F1 Character string representing F1 generation label (default = \code{"F1"}).
#' @param F2 Character string representing F2 generation label (default = \code{"F2"}).
#' @param BC1 Character string representing Backcross 1 label (default = \code{"BC1"}).
#' @param BC2 Character string representing Backcross 2 label (default = \code{"BC2"}).
#' @param F3 Character string representing F3 generation label (default = \code{"F3"}).
#'
#' @return A \code{ggplot} object representing the scaling test plot.
#' @examples
#' \donttest{
#' data(data)
#' plot_scaling_test(data = data, Generation = "Gen", Trait = "GrainYield")}
#' @export
plot_scaling_test <- function(data, Generation, Trait, alpha = 0.05,
                              P1 = "P1", P2 = "P2", F1 = "F1", F2 = "F2",
                              BC1 = "BC1", BC2 = "BC2", F3 = "F3") {

  if (!is.character(Trait) || length(Trait) != 1) stop("'Trait' must be a single character string.")
  missing_traits <- setdiff(Trait, names(data))
  if (length(missing_traits) > 0) {
    stop(paste0("Trait column(s) not found in dataset: ", paste(missing_traits, collapse = ", ")))
  }

  st_res <- scaling_test(data = data, Generation = Generation, Trait = Trait,
                         P1 = P1, P2 = P2, F1 = F1, F2 = F2, BC1 = BC1, BC2 = BC2, F3 = F3, alpha = alpha)

  st_res$Scaling_Test <- factor(st_res$Scaling_Test, levels = rev(unique(st_res$Scaling_Test)))
  st_res$xmin <- st_res$Parameter - st_res$S.E
  st_res$xmax <- st_res$Parameter + st_res$S.E

  st_res$Significance <- ifelse(st_res$Sig == "*", "Significant", "Not significant")
  st_res$Significance <- factor(st_res$Significance, levels = c("Not significant", "Significant"))

  st_res$label_text <- sprintf(
    "%.2f \u00b1 %.2f %s",
    st_res$Parameter,
    st_res$S.E,
    ifelse(st_res$Sig == "*", "*", "")
  )

  p <- ggplot2::ggplot(st_res, ggplot2::aes(x = Parameter, y = Scaling_Test)) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "grey30", linewidth = 0.8) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = xmin, xmax = xmax, color = Significance), height = 0.2, linewidth = 0.8) +
    ggplot2::geom_point(ggplot2::aes(color = Significance), size = 3.5) +
    ggplot2::geom_text(ggplot2::aes(label = label_text), vjust = -0.7, hjust = 0.5, size = 3.8, show.legend = FALSE) +
    ggplot2::scale_color_manual(values = c("Significant" = "#B22222", "Not significant" = "#555555"), drop = FALSE) +
    ggplot2::labs(
      title = paste0("Scaling Tests: ", Trait),
      x = "Estimate",
      y = "Scaling test",
      color = "Significance"
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold", size = 14, hjust = 0.5),
      axis.title = ggplot2::element_text(size = 12),
      axis.text.y = ggplot2::element_text(face = "bold", size = 11),
      legend.position = "bottom",
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank()
    )

  return(p)
}



#' Plot Generation Means with Standard Error
#'
#' @description
#' Generates a bar plot of generation means with standard error bars for a specified quantitative trait.
#'
#' @param data A \code{data.frame} or \code{tibble} containing the experimental dataset.
#' @param Generation A character string specifying the generation column name (e.g., \code{"Gen"}).
#' @param Trait A character string specifying the single quantitative trait column name to plot.
#'
#' @return A \code{ggplot} object representing the generation means plot.
#' @examples
#' \donttest{
#' plot_gen_summary(data = data, Generation = "Gen", Trait = "GrainYield")}
#' @export
plot_gen_summary <- function(data, Generation, Trait) {

  if (!is.character(Trait) || length(Trait) != 1) stop("'Trait' must be a single character string.")

  sum_res <- gen_summary(data = data, Generation = Generation, Trait = Trait)

  sum_res$SE <- sqrt(sum_res$Mean_Variance)
  gen_vec <- as.character(data[[Generation]])
  gen_levels <- if (is.factor(data[[Generation]])) levels(data[[Generation]]) else unique(gen_vec)
  gen_levels <- intersect(gen_levels, sum_res$Generation)
  sum_res$Generation <- factor(sum_res$Generation, levels = gen_levels)

  # Color palette matching RAISINS_GMA_genmean_plot style
  custom_colors <- c("#1B9E77", "#B8860B", "#B05B48", "#7E57C2", "#D81B60", "#8B5A2B", "#4682B4", "#2E8B57")
  if (nrow(sum_res) > length(custom_colors)) {
    palette_colors <- grDevices::rainbow(nrow(sum_res))
  } else {
    palette_colors <- custom_colors[1:nrow(sum_res)]
  }

  p <- ggplot2::ggplot(sum_res, ggplot2::aes(x = Generation, y = Mean, fill = Generation)) +
    ggplot2::geom_col(color = "black", linewidth = 0.6, width = 0.85) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = Mean - SE, ymax = Mean + SE), width = 0.2, linewidth = 0.6) +
    ggplot2::scale_fill_manual(values = palette_colors) +
    ggplot2::labs(
      title = paste0("Generation Means with Standard Error: ", Trait),
      x = "Generation",
      y = "Mean"
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(size = 14, hjust = 0.5),
      axis.title = ggplot2::element_text(size = 12),
      axis.text.x = ggplot2::element_text(angle = 90, vjust = 0.5, hjust = 1, size = 10),
      legend.position = "none",
      panel.grid.minor = ggplot2::element_blank()
    )

  return(p)
}
