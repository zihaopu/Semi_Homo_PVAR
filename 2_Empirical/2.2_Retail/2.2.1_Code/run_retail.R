# Retail application: full and refined estimates, pooling test, and figures.
# In RStudio: open this saved file and click Source, or select all and click Run.
# Run: Rscript --vanilla run_retail.R [--output-dir PATH]
# Input files are located relative to this script, not to the working directory.

if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]])) {
  suppressWarnings(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
}
if (!requireNamespace("MASS", quietly = TRUE)) {
  stop("Package MASS is required. Install it before running this script.", call. = FALSE)
}
retail_code_dir <- local({
  source_files <- unlist(lapply(sys.frames(), function(frame) frame$ofile),
                         use.names = FALSE)
  candidate_files <- rev(source_files)
  if (interactive()) {
    editor_path <- tryCatch({
      if (requireNamespace("rstudioapi", quietly = TRUE) &&
          rstudioapi::isAvailable()) {
        rstudioapi::getSourceEditorContext()$path
      } else {
        editor_context <- get0(".rs.api.getSourceEditorContext", mode = "function")
        if (is.null(editor_context)) "" else editor_context()$path
      }
    }, error = function(e) "")
    candidate_files <- c(candidate_files, editor_path)
  }
  script_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  candidate_files <- c(candidate_files, sub("^--file=", "", script_argument))
  candidate_files <- candidate_files[!is.na(candidate_files) & nzchar(candidate_files)]
  candidate_dirs <- c(
    dirname(candidate_files),
    getwd(),
    file.path(getwd(), "2.2.1_Code"),
    file.path(getwd(), "2.2_Retail", "2.2.1_Code"),
    file.path(getwd(), "2_Empirical", "2.2_Retail", "2.2.1_Code"),
    file.path(getwd(), "replication_package", "2_Empirical",
              "2.2_Retail", "2.2.1_Code")
  )
  candidate_dirs <- unique(candidate_dirs)
  has_data <- file.exists(file.path(candidate_dirs, "..", "2.2.2_Data",
                                    "retail_model_data.rds"))
  has_script <- file.exists(file.path(candidate_dirs, "run_retail.R"))
  matching_dirs <- candidate_dirs[has_data & has_script]
  if (!length(matching_dirs)) {
    stop(paste(
      "Cannot locate the Retail data beside this script.",
      "Open the saved run_retail.R file in RStudio and click Source,",
      "or set the working directory to its 2.2.1_Code folder and run again."
    ), call. = FALSE)
  }
  normalizePath(matching_dirs[1L], winslash = "/", mustWork = TRUE)
})
case_dir <- dirname(retail_code_dir)

# Only interpret command-line arguments when this file is the Rscript entry point.
script_flag <- grep("^--file=", commandArgs(FALSE), value = TRUE)
direct_rscript <- !interactive() && length(script_flag) == 1L &&
  identical(normalizePath(sub("^--file=", "", script_flag), winslash = "/",
                          mustWork = FALSE), file.path(retail_code_dir, "run_retail.R"))
args <- if (direct_rscript) commandArgs(trailingOnly = TRUE) else character()
retail_output_dir <- Sys.getenv("RETAIL_OUTPUT_DIR", unset = file.path(case_dir, "Output"))
if (length(args) == 2L && identical(args[1L], "--output-dir")) {
  retail_output_dir <- args[2L]
} else if (length(args) == 1L && startsWith(args[1L], "--output-dir=")) {
  retail_output_dir <- sub("^--output-dir=", "", args[1L])
} else if (length(args)) {
  stop("Usage: Rscript --vanilla run_retail.R [--output-dir PATH]", call. = FALSE)
}
dir.create(retail_output_dir, recursive = TRUE, showWarnings = FALSE)
retail_output_dir <- normalizePath(retail_output_dir, winslash = "/", mustWork = TRUE)

# The supplied data are the exact 21-category, 52-week input subset.
preprocessed <- readRDS(file.path(case_dir, "2.2.2_Data", "retail_model_data.rds"))
subarr <- preprocessed$array
Xit_window <- preprocessed$Xit
win_weeks <- 167:218
win_weeks_chr <- as.character(win_weeks)
keep_cats <- dimnames(subarr)[[2L]]
stopifnot(identical(dim(subarr), c(3L, 21L, 52L)),
          identical(dim(Xit_window), c(2L, 21L, 52L)),
          identical(dimnames(subarr)[[1L]], c("move_total", "avg_price", "profit")),
          identical(dimnames(Xit_window)[[1L]], c("promo_S_share", "promo_B_share")),
          identical(dimnames(subarr)[[3L]], win_weeks_chr),
          identical(dimnames(Xit_window)[2:3], dimnames(subarr)[2:3]),
          all(is.finite(subarr)), all(is.finite(Xit_window)),
          all(subarr[c("move_total", "avg_price"), , ] > 0),
          all(Xit_window >= 0 & Xit_window <= 1))

# 01 stores the sales-weighted unit price and total gross profit.
sales_volume <- subarr["move_total", , ]
sales_revenue <- sales_volume * subarr["avg_price", , ]
if (any(!is.finite(sales_revenue) | sales_revenue <= 0)) {
  stop("Sales revenue must be positive and finite.", call. = FALSE)
}
gross_margin <- subarr["profit", , ] / sales_revenue

current <- seq.int(2L, length(win_weeks))
previous <- current - 1L
Y <- array(NA_real_, c(2L, length(keep_cats), length(current)), dimnames = list(
  metric = c("move_total", "gross_margin_change"),
  category = keep_cats, week = win_weeks_chr[current]
))
Y["move_total", , ] <- sales_volume[, current] / sales_volume[, previous] - 1
Y["gross_margin_change", , ] <- gross_margin[, current] - gross_margin[, previous]

# Difference the two coverage shares separately, then align them with Y_t.
Xit_change <- Xit_window[, , current, drop = FALSE] -
  Xit_window[, , previous, drop = FALSE]
promotion_names <- c("promo_S_share_change", "promo_B_share_change")
dimnames(Xit_change)[[1L]] <- promotion_names

T <- dim(Y)[3L] - 1L
n <- dim(Y)[2L]
m <- dim(Y)[1L]
response_weeks <- dimnames(Y)[[3L]][-1L]
Xit <- Xit_change[, , response_weeks, drop = FALSE]
d <- dim(Xit)[1L]
p <- m + d
ar_rows <- seq_len(m)
promo_rows <- m + seq_len(d)
W <- array(NA_real_, c(p, n, T), dimnames = list(
  regressor = c(dimnames(Y)[[1L]], promotion_names),
  category = keep_cats, week = response_weeks
))
W[ar_rows, , ] <- Y[, , seq_len(T), drop = FALSE]
W[promo_rows, , ] <- Xit
stopifnot(all(is.finite(Y)), all(is.finite(W)), T > p + 1L)

# D = [A G], with D[1,1] = 1, so the first unit slope identifies b_i.
fit_retail_step1 <- function(Y, W) {
  m <- dim(Y)[1L]
  n <- dim(Y)[2L]
  p <- dim(W)[1L]
  T <- dim(W)[3L]
  b <- numeric(n)
  C <- matrix(0, m, n)
  D <- array(0, c(m, p, n))
  residual <- array(0, c(m, n, T))
  for (i in seq_len(n)) {
    y <- Y[, i, -1L]
    z <- rbind(1, W[, i, ])
    beta <- y %*% MASS::ginv(z)
    C[, i] <- beta[, 1L]
    D[, , i] <- beta[, -1L]
    b[i] <- D[1L, 1L, i]
    residual[, i, ] <- y - beta %*% z
  }
  list(b = b, C = C, D = D, residual = residual)
}

# Restricted pooled least squares for vec(D'). Both the full and the
# significance-screened models use the same fit and inference routines.
fit_retail_pooled <- function(Y, W, b_hat, C_hat, J, a) {
  m <- dim(Y)[1L]
  p <- dim(W)[1L]
  n <- dim(Y)[2L]
  T <- dim(W)[3L]
  lower <- matrix(0, p, p)
  upper <- matrix(0, p, m)
  for (i in seq_len(n)) {
    x <- b_hat[i] * W[, i, ]
    y <- sweep(Y[, i, -1L], 1L, C_hat[, i], "-")
    lower <- lower + tcrossprod(x)
    upper <- upper + tcrossprod(x, y)
  }
  H <- kronecker(diag(m), lower / (n * T))
  rhs <- as.vector(upper) / (n * T) - drop(H %*% a)
  H_free <- crossprod(J, H %*% J)
  inv_free <- if (ncol(J)) {
    tryCatch(chol2inv(chol(H_free)), error = function(e) {
      stop("The selected pooled design is rank deficient. Check variation in the promotion shares.",
           call. = FALSE)
    })
  } else {
    matrix(numeric(), 0L, 0L)
  }
  theta <- drop(inv_free %*% crossprod(J, rhs))
  D <- matrix(as.vector(a) + drop(J %*% theta), m, p, byrow = TRUE)
  list(D = D, theta = theta, inv_free = inv_free)
}

# Write vec(D') = a + J %*% theta with a = e_1 and J formed from the
# selected columns of the original J. Reuse the original first-stage OLS.
# With the selected units and restrictions treated as fixed, H = mean(X'X)
# on the full coefficient space, H_free = J'HJ, and the score map is
# J H_free^{-1} J'. The original bias correction is evaluated on this
# sample at the restricted LSE, using the first-stage OLS residuals.
# The ASD uses the same projected score covariance with divisor n*T.
# Use the appendix bandwidth K = floor(3*T^(1/5)) and the scripts'
# T-1-k lag normalization. Bias term 4 has the minus sign in the main text.
# These are fixed-restriction plug-in ASDs. The masks are selected from
# the same data, so a post-selection distribution needs separate theory.

fit_step2_refine <- function(Y, W, b_hat, C_hat, residual_OLS, J, a) {
  m <- dim(Y)[1L]
  p <- dim(W)[1L]
  n <- dim(Y)[2L]
  T <- dim(W)[3L]
  q <- m * p
  stopifnot(n > 0L, T >= 2L, length(b_hat) == n, length(a) == q,
            nrow(J) == q, identical(dim(Y), c(m, n, T + 1L)),
            identical(dim(W), c(p, n, T)), identical(dim(C_hat), c(m, n)),
            identical(dim(residual_OLS), c(m, n, T)),
            all(is.finite(Y)), all(is.finite(W)), all(is.finite(b_hat)),
            all(is.finite(C_hat)), all(is.finite(residual_OLS)))
  sample_size <- n * T
  pooled <- fit_retail_pooled(Y, W, b_hat, C_hat, J, a)
  inv_free <- pooled$inv_free
  free_map <- inv_free %*% t(J)
  theta <- pooled$theta
  D <- pooled$D
  from_vec <- function(x) matrix(x, nrow = m, ncol = p, byrow = TRUE)

  # Bartlett weights and the seven bias terms from the original estimator.
  K <- min(floor(3 * T^(1 / 5)), T - 2L)
  bandwidth <- seq.int(0L, K)
  weights <- 1 - bandwidth / (K + 1L)
  bias_terms <- array(0, c(p, m, 7L))
  moments <- vector("list", n)
  for (i in seq_len(n)) {
    w <- W[, i, ]
    z <- rbind(1, w)
    mu <- matrix(rowMeans(w), p, 1L)
    omega <- tcrossprod(w) / T
    eta <- tcrossprod(z) / T
    eta_inv <- MASS::ginv(eta)
    z_eta <- eta_inv %*% z
    moments[[i]] <- list(mu = mu, omega = omega, z_eta = z_eta)
    u <- residual_OLS[, i, ]
    b_score <- z_eta[2L, ] * u[1L, ]
    C_score <- sweep(u, 2L, z_eta[1L, ], "*")
    omega_D <- omega %*% t(D)
    hac1 <- matrix(0, p, p)
    hac2 <- 0
    hac5 <- matrix(0, p, m)
    hac6 <- numeric(m)
    for (k in bandwidth) {
      lag1 <- matrix(0, p, p)
      lag2 <- 0
      lag5 <- matrix(0, p, m)
      lag6 <- numeric(m)
      for (t in seq.int(k + 1L, T - 1L)) {
        s <- t - k
        lag1 <- lag1 + (tcrossprod(w[, t + 1L]) - omega) * b_score[s]
        share <- eta_inv %*% (eta - tcrossprod(z[, t + 1L])) %*% z_eta[, s]
        lag2 <- lag2 + share[2L] * u[1L, s]
        lag5 <- lag5 + tcrossprod(w[, t + 1L] - mu, C_score[, s])
        lag6 <- lag6 + share[1L] * u[, s]
      }
      weight <- weights[k + 1L] / (T - 1L - k)
      hac1 <- hac1 + weight * lag1
      hac2 <- hac2 + weight * lag2
      hac5 <- hac5 + weight * lag5
      hac6 <- hac6 + weight * lag6
    }
    bias_terms[, , 1L] <- bias_terms[, , 1L] - b_hat[i] * (hac1 %*% t(D))
    bias_terms[, , 2L] <- bias_terms[, , 2L] - b_hat[i] * omega_D * hac2
    bias_terms[, , 3L] <- bias_terms[, , 3L] - omega_D * mean(b_score^2)
    bias_terms[, , 4L] <- bias_terms[, , 4L] - mu %*% crossprod(b_score, t(C_score)) / T
    bias_terms[, , 5L] <- bias_terms[, , 5L] - b_hat[i] * hac5
    bias_terms[, , 6L] <- bias_terms[, , 6L] - b_hat[i] * tcrossprod(mu, hac6)
    bias_terms[, , 7L] <- bias_terms[, , 7L] +
      tcrossprod(sweep(w, 2L, b_score, "*"), u) / T
  }
  bias_score <- as.vector(apply(bias_terms, c(1L, 2L), sum)) / sample_size
  bias_theta <- drop(free_map %*% bias_score)
  bias_vec <- drop(J %*% bias_theta)
  theta_bc <- theta - bias_theta
  D_bc <- from_vec(as.vector(a) + drop(J %*% theta_bc))

  # The sandwich uses the raw or corrected second-stage fitted residual.
  # Sum the three score components before taking their outer product.
  calculate_asd <- function(D_fit) {
    meat_free <- matrix(0, ncol(J), ncol(J))
    b_se <- numeric(n)
    C_se <- matrix(0, m, n)
    residual <- array(0, c(m, n, T))
    for (i in seq_len(n)) {
      w <- W[, i, ]
      u <- sweep(Y[, i, 2:(T + 1L)] - b_hat[i] * (D_fit %*% w),
                 1L, C_hat[, i], "-")
      residual[, i, ] <- u
      unit <- moments[[i]]
      b_score <- unit$z_eta[2L, ] * u[1L, ]
      C_score <- sweep(u, 2L, unit$z_eta[1L, ], "*")
      b_se[i] <- sqrt(mean(b_score^2) / T)
      C_se[, i] <- sqrt(rowMeans(C_score^2) / T)
      omega_D <- unit$omega %*% t(D_fit)
      for (t in seq_len(T)) {
        score <- b_hat[i] * as.vector(
          tcrossprod(w[, t], u[, t]) -
            omega_D * b_score[t] - tcrossprod(unit$mu, C_score[, t])
        )
        meat_free <- meat_free + tcrossprod(drop(crossprod(J, score)))
      }
    }
    V_theta <- inv_free %*% (meat_free / sample_size) %*% inv_free / sample_size
    V_D <- J %*% V_theta %*% t(J)
    list(asd = from_vec(sqrt(pmax(diag(V_D), 0))),
         theta_asd = sqrt(pmax(diag(V_theta), 0)), vcov_theta = V_theta,
         b_se = b_se, C_se = C_se, residual = residual)
  }
  raw <- calculate_asd(D)
  corrected <- calculate_asd(D_bc)
  list(D = D, D_bc = D_bc, theta = theta, theta_bc = theta_bc,
       asd = raw$asd, asd_bc = corrected$asd,
       theta_asd = raw$theta_asd, theta_asd_bc = corrected$theta_asd,
       vcov_theta = raw$vcov_theta, vcov_theta_bc = corrected$vcov_theta,
       b_se = corrected$b_se, C_se = corrected$C_se,
       residual = raw$residual, residual_bc = corrected$residual,
       bias_vec = bias_vec, bias_theta = bias_theta)
}

# Full-sample estimation.
fit_step1 <- fit_retail_step1(Y, W)
est_B <- fit_step1$b
est_C <- fit_step1$C
est_Epsilon_step1 <- fit_step1$residual
restriction_a <- matrix(c(1, rep(0, m * p - 1L)), m * p, 1L)
restriction_R <- diag(m * p)[, -1L, drop = FALSE]
fit_original <- fit_step2_refine(Y, W, est_B, est_C, est_Epsilon_step1,
                                restriction_R, restriction_a)
fit_original$b <- est_B
fit_original$C <- est_C
fit_original$units <- dimnames(Y)[[2L]]
est_D_unbias <- fit_original$D_bc
BB <- data.frame(unit = fit_original$units, b_hat = est_B, sd = fit_original$b_se,
                 significant = as.integer(abs(est_B) > 1.64 * fit_original$b_se))
write_retail_coefficients <- function(D_bc, asd_bc, path) {
  out <- rbind(D_bc, asd_bc)
  colnames(out) <- dimnames(W)[[1L]]
  write.csv(out, path, row.names = FALSE)
}
write_retail_coefficients(fit_original$D_bc, fit_original$asd_bc,
                          file.path(retail_output_dir, "full_coefficients.csv"))
write.csv(BB, file.path(retail_output_dir, "full_exposures.csv"), row.names = FALSE)

# Pooling test Q, using the full estimation sample and restricted residuals.
bar_B = mean(est_B)
sigma_b_out2 = local({
  sigma_b = matrix(0,n,1)

  for (i in 1:n) {
    Y_i = Y[,i,2:(T+1)]
    W_i = W[,i,]
    Z_i = rbind(matrix(rep(1,T),1,T),W_i)
    eta_i_inv = MASS::ginv(Z_i %*% t(Z_i) / T)

    est_epsilon = Y_i - est_C[,i] - bar_B * (est_D_unbias %*% W_i)
    Z_i_eta = eta_i_inv %*% Z_i
    Z_i_eta_epsilon = Z_i_eta[2,] * est_epsilon[1,]
    sigma_b[i] = mean(Z_i_eta_epsilon^2)
  }

  sigma_b
})
test_var = 2 * sum(sigma_b_out2^2)

pooling =  sum(T *(est_B-bar_B)^2-sigma_b_out2) / sqrt(test_var) 


pooling_p <- pnorm(pooling, lower.tail = FALSE)
write.csv(data.frame(N = n, T = T, Q = pooling, p_value = pooling_p),
          file.path(retail_output_dir, "pooling_test.csv"), row.names = FALSE)

# Significance screening and selected first-stage estimates ----

critical_refine <- 1.64
D_bc_vec_original <- as.vector(t(fit_original$D_bc))
D_asd_vec_original <- as.vector(t(fit_original$asd_bc))
stopifnot(length(fit_original$units) == n, length(fit_original$b) == n,
          length(fit_original$b_se) == n,
          length(D_bc_vec_original) == ncol(restriction_R) + 1L,
          all(is.finite(D_bc_vec_original)), all(is.finite(D_asd_vec_original[-1L])),
          all(D_asd_vec_original[-1L] >= 0), all(is.finite(fit_original$b)),
          all(is.finite(fit_original$b_se)), all(fit_original$b_se >= 0))

# The first row of vec(D') is the fixed coefficient D[1,1] = 1.
keep_coef_refine <- abs(D_bc_vec_original[-1L]) >
  critical_refine * D_asd_vec_original[-1L]
J_refine <- restriction_R[, keep_coef_refine, drop = FALSE]
D_keep_refine <- matrix(c(TRUE, keep_coef_refine), nrow = nrow(fit_original$D),
                        ncol = ncol(fit_original$D), byrow = TRUE)
keep_units_refine <- abs(fit_original$b) > critical_refine * fit_original$b_se
unit_index_refine <- which(keep_units_refine)
n_refine <- length(unit_index_refine)
if (!n_refine) stop("No unit passes the 1.64 SD screen for b_i.", call. = FALSE)

units_refine <- fit_original$units[unit_index_refine]
est_B_refine <- fit_original$b[unit_index_refine]
est_C_refine <- fit_original$C[, unit_index_refine, drop = FALSE]

# Restricted estimates, bias correction and ASD ----

fit_refine <- fit_step2_refine(
  Y[, unit_index_refine, , drop = FALSE], W[, unit_index_refine, , drop = FALSE],
  est_B_refine, est_C_refine, est_Epsilon_step1[, unit_index_refine, , drop = FALSE],
  J_refine, restriction_a
)

est_D_unbias_refine <- fit_refine$D_bc
asd_D_refine <- fit_refine$asd_bc
est_A_unbias_refine <- est_D_unbias_refine[, ar_rows, drop = FALSE]
est_G_unbias_refine <- est_D_unbias_refine[, promo_rows, drop = FALSE]
colnames(est_G_unbias_refine) <- promotion_names
sigma_b_out_refine <- fit_refine$b_se
est_Epsilon_step2_unbias_refine <- fit_refine$residual_bc
Sigma_epsilon_step2_unbias_refine <- array(0, c(n_refine, m, m))
for (i_refine in seq_len(n_refine)) {
  Sigma_epsilon_step2_unbias_refine[i_refine, , ] <-
    cov(t(est_Epsilon_step2_unbias_refine[, i_refine, ]))
}
BB_refine <- data.frame(unit = units_refine, b_hat = est_B_refine,
                        sd_original = fit_original$b_se[unit_index_refine],
                        sd_refine = sigma_b_out_refine)
output_dir_refine <- retail_output_dir


write_retail_coefficients(est_D_unbias_refine, asd_D_refine,
                          file.path(output_dir_refine, "refined_coefficients.csv"))
write.csv(BB_refine, file.path(output_dir_refine, "refined_exposures.csv"), row.names = FALSE)
cat(sprintf("\nRestricted refit: %d/%d units, %d/%d free coefficients.\n",
            n_refine, n, ncol(J_refine), ncol(restriction_R)))
print(est_D_unbias_refine)
print(asd_D_refine)
# End restricted refit ----

# ===== BEGIN RETAIL IRF: refined model =====

retail_irf_outputs <- local({
  variables <- c("Sales volume growth", "Gross margin change")
  promo_labels <- c("PR", "BB")
  response_symbols <- c("SV", "GM")
  shock_symbols <- c(response_symbols, "PR", "BB")
  
  horizons <- 0:20
  plot_end <- 10L
  plot_at <- horizons <= plot_end
  
  categories <- as.character(units_refine)
  b <- as.numeric(est_B_refine)
  A <- as.matrix(est_A_unbias_refine)
  G <- as.matrix(est_G_unbias_refine)
  sigma_u <- Sigma_epsilon_step2_unbias_refine
  n <- length(categories)
  
  irf <- array(
    NA_real_, c(2L, 2L, length(horizons), n),
    dimnames = list(response = variables, shock = variables,
                    horizon = horizons, category = categories)
  )
  irf_Xit <- array(
    NA_real_, dim(irf),
    dimnames = list(response = variables, shock = promo_labels,
                    horizon = horizons, category = categories)
  )
  
  for (i in seq_len(n)) {
    P <- t(chol(sigma_u[i, , ]))
    Phi <- b[i] * A
    irf[, , 1L, i] <- sweep(P, 2L, diag(P), "/")
    irf_Xit[, , 1L, i] <- b[i] * G
    
    for (h in seq.int(2L, length(horizons))) {
      irf[, , h, i] <- Phi %*% irf[, , h - 1L, i]
      irf_Xit[, , h, i] <- Phi %*% irf_Xit[, , h - 1L, i]
    }
  }
  
  # Keep category styles and sort the legend by decreasing |b_i|.
  ranked <- order(-abs(b), categories)
  full_order <- sort(as.character(fit_original$units))
  style <- match(categories[ranked], full_order)
  labels <- toupper(categories[ranked])
  
  palette <- c(
    "#173C78", "#BB6E1A", "#006E5E", "#3300FF", "#88002A",
    "#80882A", "#3582CC", "#994411", "#F600BB", "#004C08",
    "#AA3CF6", "#FF001A", "#3C9088", "#B2006E", "#5E5508",
    "#006699", "#C46690", "#009900", "#6E00AA", "#2A7708", "#4C332A"
  )
  if (length(full_order) > length(palette)) {
    palette <- grDevices::hcl.colors(length(full_order), "Dark 3")
  }
  cols <- palette[style]
  shapes <- rep_len(
    c(16, 2, 15, 5, 17, 10, 1, 3, 18, 4, 25, 7, 6, 8, 9, 0, 13, 12, 11, 14, 61),
    length(full_order)
  )[style]
  
  legend_cols <- min(n, 7L)
  legend_rows <- ceiling(n / legend_cols)
  
  axis_ticks <- function(y) {
    limits <- range(c(0, y))
    lo <- floor(1000 * limits[1L])
    hi <- ceiling(1000 * limits[2L])
    if (lo == hi) return(c(-1, 0, 1, 2) / 1000)
    
    min_step <- (hi - lo) / 3
    base <- 10^floor(log10(max(1, min_step)))
    steps <- sort(unique(round(
      base * c(1, 2, 2.5, 3, 4, 5, 6, 8, 10, 15, 20)
    )))
    
    for (step in steps[steps >= min_step]) {
      grid <- if (step %% 2 == 0) step / 2 else step
      first <- ceiling((hi - 3 * step) / grid)
      last <- floor(lo / grid)
      
      if (first <= last) {
        center <- round((lo + hi - 3 * step) / (2 * grid))
        start <- grid * max(first, min(last, center))
        return((start + step * (0:3)) / 1000)
      }
    }
  }
  
  draw_irf <- function() {
    old_par <- graphics::par(no.readonly = TRUE)
    on.exit({
      graphics::layout(1L)
      graphics::par(old_par)
    })
    
    graphics::layout(
      rbind(matrix(1:8, ncol = 2L, byrow = TRUE), c(9L, 9L)),
      heights = c(rep(1, 4L), 0.16 * legend_rows)
    )
    graphics::par(
      mar = c(2.5, 5.1, 2.7, 0.7),
      oma = c(0.2, 0.15, 0.65, 0.15),
      mgp = c(2.4, 0.65, 0), tcl = -0.25, las = 1,
      cex = 1, cex.axis = 1.75, font.main = 1L
    )
    
    for (j in seq_along(shock_symbols)) {
      endogenous <- j <= length(variables)
      responses <- if (endogenous) irf else irf_Xit
      shock_id <- if (endogenous) j else j - length(variables)
      
      # Set vertical limits from displayed periods after impact for endogenous
      # shocks and including impact for promotion shocks.
      scale_at <- plot_at & (!endogenous | horizons > 0L)
      
      for (r in seq_along(variables)) {
        curves <- matrix(
          responses[r, shock_id, , ranked, drop = FALSE],
          nrow = length(horizons), ncol = n
        )
        ticks <- axis_ticks(curves[scale_at, , drop = FALSE])
        ylim <- range(ticks) + c(-1, 1) * 0.025 * diff(range(ticks))
        
        graphics::plot(
          horizons, curves[, 1L], type = "n", axes = FALSE,
          xlab = "", ylab = "", xlim = c(0, plot_end),
          ylim = ylim, xaxs = "i", yaxs = "i"
        )
        graphics::abline(h = ticks, col = "grey92")
        graphics::abline(h = 0, col = "grey55", lty = 2)
        graphics::matlines(
          horizons[plot_at], curves[plot_at, , drop = FALSE],
          col = cols, lty = 1, lwd = 1.25
        )
        
        for (i in seq_len(n)) {
          mark <- which(
            plot_at & curves[, i] >= ylim[1L] & curves[, i] <= ylim[2L] &
              abs(curves[, i]) > 0.012 * diff(ylim) &
              horizons %% 4L == (style[i] - 1L) %% 4L
          )
          graphics::points(
            horizons[mark], curves[mark, i], pch = shapes[i],
            col = cols[i], bg = cols[i], cex = 0.72
          )
        }
        
        graphics::axis(1L, at = seq.int(0L, plot_end, 5L))
        graphics::axis(
          2L, at = ticks, labels = sprintf("%.3f", ticks),
          las = 1, gap.axis = -1
        )
        graphics::box(bty = "l")
        
        panel <- (j - 1L) * length(response_symbols) + r
        panel_tag <- paste0("(", letters[panel], ")")
        subtitle <- bquote(
          plain(.(panel_tag)) ~ plain(.(shock_symbols[j])) ~ plain("shock") %->%
            plain(.(response_symbols[r]))
        )
        graphics::mtext(subtitle, side = 3L, line = 0.75, font = 1L, cex = 1.75)
      }
    }
    
    # Spread the legend across the full width in row order.
    graphics::par(mar = rep(0, 4L))
    graphics::plot.new()
    graphics::plot.window(
      xlim = c(0, 1), ylim = c(0, 1), xaxs = "i", yaxs = "i"
    )
    
    slot <- seq_len(n) - 1L
    cell_width <- 0.96 / legend_cols
    x <- 0.02 + (slot %% legend_cols) * cell_width
    y <- 1 - (slot %/% legend_cols + 0.5) / legend_rows
    
    graphics::segments(x, y, x + 0.36 * cell_width, y, col = cols, lwd = 1.8)
    graphics::points(
      x + 0.18 * cell_width, y, pch = shapes, col = cols, bg = cols, cex = 1.3
    )
    graphics::text(
      x + 0.43 * cell_width, y, labels = labels,
      adj = c(0, 0.5), cex = 1.55, font = 1L
    )
  }
  
  dir.create(output_dir_refine, recursive = TRUE, showWarnings = FALSE)
  stem <- file.path(output_dir_refine, "IRF_Retail")
  width <- 13
  height <- 15.2 + 0.35 * legend_rows
  
  grDevices::pdf(paste0(stem, ".pdf"), width = width, height = height,
                 useDingbats = FALSE)
  tryCatch(draw_irf(), finally = grDevices::dev.off())
  
  grDevices::png(paste0(stem, ".png"), width = width, height = height,
                 units = "in", res = 220)
  tryCatch(draw_irf(), finally = grDevices::dev.off())
  
  list(endogenous = irf, exogenous = irf_Xit)
})

retail_irfs_refine <- retail_irf_outputs$endogenous
retail_irfs_Xit_refine <- retail_irf_outputs$exogenous
rm(retail_irf_outputs)

# ===== END RETAIL IRF =====

# ===== BEGIN RETAIL HISTOGRAM: all original b_i =====

local({
  b_hat <- as.numeric(fit_original$b)
  stopifnot(length(b_hat) > 0L, all(is.finite(b_hat)))
  
  breaks <- seq(min(b_hat), max(b_hat), length.out = 20L)
  h <- graphics::hist(b_hat, breaks = breaks, plot = FALSE)
  gap <- 0.05 * diff(h$breaks)
  filled <- h$counts > 0L
  
  draw_histogram <- function() {
    old_par <- graphics::par(
      mar = c(5.2, 5.8, 1.2, 1.2), mgp = c(3.2, 0.9, 0),
      fg = "black", col.axis = "black", col.lab = "black"
    )
    on.exit(graphics::par(old_par), add = TRUE)
    
    graphics::plot(
      NA_real_, NA_real_, type = "n",
      xlim = range(h$breaks), ylim = c(0, max(h$counts) * 1.08),
      xaxs = "i", yaxs = "i", axes = FALSE, main = "",
      xlab = expression(hat(italic(b))[italic(i)]),
      ylab = "Number of categories", cex.lab = 1.6
    )
    graphics::rect(
      head(h$breaks, -1L)[filled] + gap[filled], 0,
      tail(h$breaks, -1L)[filled] - gap[filled], h$counts[filled],
      col = "black", border = NA
    )
    graphics::axis(1L, cex.axis = 1.4)
    graphics::axis(2L, las = 1, cex.axis = 1.4)
    graphics::box(bty = "l")
  }
  
  dir.create(output_dir_refine, recursive = TRUE, showWarnings = FALSE)
  histogram_file <- file.path(output_dir_refine, "Retail_b_histogram.pdf")
  grDevices::pdf(histogram_file, width = 7, height = 5, useDingbats = FALSE)
  tryCatch(draw_histogram(), finally = grDevices::dev.off())
  

})

# ===== END RETAIL HISTOGRAM =====

# Numerical results, without paths, function environments, or machine metadata.
results <- list(
  Y = Y, W = W, units = fit_original$units, n = n, T = T,
  b = est_B, C = est_C,
  D = fit_original$D, D_bc = fit_original$D_bc,
  asd = fit_original$asd, asd_bc = fit_original$asd_bc,
  b_se = fit_original$b_se, C_se = fit_original$C_se,
  bias_vec = fit_original$bias_vec,
  residual_bc = fit_original$residual_bc,
  selected_units = units_refine, selected_coefficients = D_keep_refine,
  refined = fit_refine,
  pooling = pooling, pooling_p = pooling_p,
  irf_endogenous = retail_irfs_refine, irf_exogenous = retail_irfs_Xit_refine,
  histogram = hist(as.numeric(fit_original$b), breaks = seq(min(fit_original$b), max(fit_original$b), length.out = 20L), plot = FALSE)
)
saveRDS(results, file.path(retail_output_dir, "retail_results.rds"), version = 2)
cat(sprintf("Retail replication complete: N=%d, T=%d, refined N=%d, Q=%.10f, p=%.10f.\n",
            n, T, n_refine, pooling, pooling_p))
