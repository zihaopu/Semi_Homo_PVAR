# House application: selected specification C.
# In RStudio: open this saved file and click Source, or select all and click Run.
# Tables are printed in the Console; figures appear in Plots.
# The complete paper figures and numerical results are also saved in ../Output.
# Input data are already transformed and demeaned. Do not transform them again.

if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
}

house_code_dir <- local({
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
    file.path(getwd(), "2.1.1_Code"),
    file.path(getwd(), "2.1_House", "2.1.1_Code"),
    file.path(getwd(), "2_Empirical", "2.1_House", "2.1.1_Code"),
    file.path(getwd(), "replication_package", "2_Empirical",
              "2.1_House", "2.1.1_Code")
  )
  candidate_dirs <- unique(candidate_dirs)
  has_data <- file.exists(file.path(candidate_dirs, "..", "2.1.2_Data",
                                    "house_model_panel.csv"))
  has_script <- file.exists(file.path(candidate_dirs, "run_house.R"))
  matching_dirs <- candidate_dirs[has_data & has_script]
  if (!length(matching_dirs)) {
    stop(paste(
      "Cannot locate the House data beside this script.",
      "Open the saved run_house.R file in RStudio and click Source,",
      "or set the working directory to its 2.1.1_Code folder and run again."
    ), call. = FALSE)
  }
  normalizePath(matching_dirs[1L], winslash = "/", mustWork = TRUE)
})
house_case_dir <- dirname(house_code_dir)

# Estimation, analytical bias correction, standard errors, and pooling test.
# Original two-stage estimator, analytical bias correction and 1.64 refit screen.
# Inputs are already transformed and demeaned; this file does not preprocess data.

.house_score_covariance <- function(D, Y, W, b, C, moments, free_map, J,
                                    residuals = FALSE) {
  m <- dim(Y)[1L]; n <- dim(Y)[2L]; T <- dim(W)[3L]; p <- dim(W)[1L]
  q <- ncol(J)
  meat <- matrix(0, q, q)
  se_b <- numeric(n)
  se_C <- matrix(0, m, n)
  for (i in seq_len(n)) {
    w <- W[, i, ]
    u <- sweep(Y[, i, 2:(T + 1L)] - b[i] * (D %*% w), 1L, C[, i], "-")
    zeta <- moments[[i]]$zeta
    bs <- zeta[2L, ] * u[1L, ]
    cs <- sweep(u, 2L, zeta[1L, ], "*")
    se_b[i] <- sqrt(mean(bs^2) / T)
    se_C[, i] <- sqrt(rowMeans(cs^2) / T)
    wu <- do.call(rbind, lapply(seq_len(m), function(j) sweep(w, 2L, u[j, ], "*")))
    omega_D <- as.vector(moments[[i]]$omega %*% t(D))
    mu_C <- kronecker(diag(m), moments[[i]]$mu) %*% cs
    score <- b[i] * (wu - tcrossprod(omega_D, bs) - mu_C)
    score <- crossprod(J, score)
    meat <- meat + tcrossprod(score)
  }
  inv <- free_map %*% J
  vtheta <- inv %*% (meat / (n * T)) %*% t(inv) / (n * T)
  vD <- J %*% vtheta %*% t(J)
  list(se_D = matrix(sqrt(pmax(diag(vD), 0)), m, p, byrow = TRUE),
       se_b = se_b, se_C = se_C)
}

.house_step2 <- function(Y, W, b, C, ols_u, J, inverse = "ginv", raw_se = FALSE) {
  m <- dim(Y)[1L]; n <- dim(Y)[2L]; T <- dim(W)[3L]; p <- dim(W)[1L]
  np <- n * T
  lower <- matrix(0, p, p)
  upper <- matrix(0, p, m)
  for (i in seq_len(n)) {
    x <- b[i] * W[, i, ]
    y <- sweep(Y[, i, 2:(T + 1L)], 1L, C[, i], "-")
    lower <- lower + tcrossprod(x)
    upper <- upper + tcrossprod(x, y)
  }
  a <- c(1, rep(0, m * p - 1L))
  H <- kronecker(diag(m), lower / np)
  H_free <- crossprod(J, H %*% J)
  inv <- if (!ncol(J)) matrix(numeric(), 0L, 0L) else if (inverse == "chol")
    chol2inv(chol(H_free)) else MASS::ginv(H_free)
  free_map <- inv %*% t(J)
  theta <- drop(free_map %*% (as.vector(upper) / np - drop(H %*% a)))
  D <- matrix(a + drop(J %*% theta), m, p, byrow = TRUE)
  K <- min(floor(3 * T^(1 / 5)), T - 2L)
  bias <- array(0, c(p, m, 7L))
  moments <- vector("list", n)
  for (i in seq_len(n)) {
    w <- W[, i, ]
    z <- rbind(1, w)
    omega <- tcrossprod(w) / T
    mu <- matrix(rowMeans(w), p, 1L)
    eta <- rbind(cbind(1, t(mu)), cbind(mu, omega))
    eta_inv <- MASS::ginv(eta)
    zeta <- eta_inv %*% z
    moments[[i]] <- list(omega = omega, mu = mu, zeta = zeta)
    u <- ols_u[, i, ]
    bs <- zeta[2L, ] * u[1L, ]
    cs <- sweep(u, 2L, zeta[1L, ], "*")
    omega_D <- omega %*% t(D)
    hac1 <- matrix(0, p, p)
    hac2 <- 0
    hac5 <- matrix(0, p, m)
    hac6 <- numeric(m)
    eta_projection <- eta_inv %*% eta
    for (k in 0:K) {
      future <- seq.int(k + 2L, T)
      past <- seq_len(T - k - 1L)
      wf <- w[, future, drop = FALSE]
      zl <- zeta[, past, drop = FALSE]
      zf <- z[, future, drop = FALSE]
      sf <- zeta[, future, drop = FALSE]
      share <- eta_projection %*% zl - sweep(sf, 2L, colSums(zf * zl), "*")
      weight <- (1 - k / (K + 1L)) / (T - k - 1L)
      hac1 <- hac1 + weight * (tcrossprod(sweep(wf, 2L, bs[past], "*"), wf) -
                                 omega * sum(bs[past]))
      hac2 <- hac2 + weight * sum(share[2L, ] * u[1L, past])
      hac5 <- hac5 + weight * tcrossprod(sweep(wf, 1L, mu[, 1L], "-"), cs[, past, drop = FALSE])
      hac6 <- hac6 + weight * rowSums(sweep(u[, past, drop = FALSE], 2L, share[1L, ], "*"))
    }
    bias[, , 1L] <- bias[, , 1L] - b[i] * (hac1 %*% t(D))
    bias[, , 2L] <- bias[, , 2L] - b[i] * omega_D * hac2
    bias[, , 3L] <- bias[, , 3L] - omega_D * mean(bs^2)
    bias[, , 4L] <- bias[, , 4L] - mu %*% crossprod(bs, t(cs)) / T
    bias[, , 5L] <- bias[, , 5L] - b[i] * hac5
    bias[, , 6L] <- bias[, , 6L] - b[i] * tcrossprod(mu, hac6)
    bias[, , 7L] <- bias[, , 7L] + tcrossprod(sweep(w, 2L, bs, "*"), u) / T
  }
  bias_theta <- drop(free_map %*% (as.vector(apply(bias, c(1L, 2L), sum)) / np))
  D_bc <- matrix(a + drop(J %*% (theta - bias_theta)), m, p, byrow = TRUE)
  corrected <- .house_score_covariance(D_bc, Y, W, b, C, moments, free_map, J)
  raw <- if (raw_se) .house_score_covariance(D, Y, W, b, C, moments, free_map, J) else NULL
  list(b = b, C = C, D = D, D_bc = D_bc, se_D = raw$se_D,
       se_D_bc = corrected$se_D, se_b = corrected$se_b, se_C = corrected$se_C,
       K = K)
}

fit_house_model <- function(Y, W, refine = TRUE, raw_se = FALSE) {
  if (!requireNamespace("MASS", quietly = TRUE)) stop("The MASS package is required.")
  stopifnot(length(dim(Y)) == 3L, length(dim(W)) == 3L,
            dim(Y)[1L] == 2L, dim(W)[1L] >= 3L,
            dim(Y)[2L] == dim(W)[2L], dim(Y)[3L] == dim(W)[3L] + 1L,
            all(is.finite(Y)), all(is.finite(W)))
  m <- dim(Y)[1L]; n <- dim(Y)[2L]; T <- dim(W)[3L]; p <- dim(W)[1L]
  b <- numeric(n)
  C <- matrix(0, m, n)
  ols_u <- array(0, c(m, n, T))
  for (i in seq_len(n)) {
    z <- rbind(1, W[, i, ])
    y <- Y[, i, 2:(T + 1L)]
    zsolve <- MASS::ginv(tcrossprod(z)) %*% z
    beta <- y %*% t(zsolve)
    b[i] <- beta[1L, 2L]
    C[, i] <- beta[, 1L]
    ols_u[, i, ] <- y - beta %*% z
  }
  J <- rbind(rep(0, m * p - 1L), diag(m * p - 1L))
  full <- .house_step2(Y, W, b, C, ols_u, J, "ginv", raw_se)
  bar_b <- mean(b)
  sigma_pool <- numeric(n)
  for (i in seq_len(n)) {
    w <- W[, i, ]; z <- rbind(1, w)
    u <- Y[, i, 2:(T + 1L)] - C[, i] - bar_b * (full$D_bc %*% w)
    zeta <- MASS::ginv(tcrossprod(z) / T) %*% z
    sigma_pool[i] <- mean((zeta[2L, ] * u[1L, ])^2)
  }
  Q <- sum(T * (b - bar_b)^2 - sigma_pool) / sqrt(2 * sum(sigma_pool^2))
  keep_units <- abs(b) > 1.64 * full$se_b
  keep_coefficients <- abs(as.vector(t(full$D_bc))[-1L]) >
    1.64 * as.vector(t(full$se_D_bc))[-1L]
  refined <- NULL
  if (refine && any(keep_units)) {
    refined <- .house_step2(Y[, keep_units, , drop = FALSE],
                           W[, keep_units, , drop = FALSE], b[keep_units],
                           C[, keep_units, drop = FALSE], ols_u[, keep_units, , drop = FALSE],
                           J[, keep_coefficients, drop = FALSE], "chol", raw_se)
  }
  list(full = full, pooling = list(Q = Q, p_value = 1 - pnorm(Q)),
       refined = refined, keep_units = keep_units,
       keep_coefficients = keep_coefficients, K = full$K, N = n, T = T)
}

# Figures and export tables.
# Tables and figures for the selected House model.
# Cholesky normalization, active X panels, layout and plotting scales are unchanged.

.house_irf <- function(Y, W, fit, countries, x_names, output_file, show_plots = FALSE) {
  n_units <- length(countries)
  sigma_u <- array(0, c(n_units, 2L, 2L))
  T <- dim(W)[3L]
  for (i in seq_len(n_units)) {
    u <- sweep(Y[,i,2:(T+1L)] - fit$b[i] * (fit$D_bc %*% W[,i,]),
               1L, fit$C[,i], "-")
    sigma_u[i,,] <- cov(t(u))
  }
  active_x <- which(colSums(abs(fit$D_bc[, -(1:2), drop=FALSE])) > 0)

  horizons <- 0:20
  responses <- c("HP", "RP")
  shocks <- c("HP", "RP", x_names[active_x])
  n_shocks <- length(shocks)
  countries <- as.character(countries)
  b_hat <- as.numeric(fit$b)
  D_hat <- as.matrix(fit$D_bc)
  stopifnot(
    length(countries) > 0L, length(countries) == length(b_hat),
    !anyNA(countries), !anyDuplicated(countries),
    identical(dim(D_hat), c(2L, 2L + length(x_names))),
    identical(dim(sigma_u), c(length(countries), 2L, 2L)),
    all(is.finite(D_hat)), all(is.finite(b_hat))
  )
  A_hat <- D_hat[, 1:2, drop = FALSE]
  G_shocks <- D_hat[, 2L + active_x, drop = FALSE]
  irf <- array(
    NA_real_, c(2L, n_shocks, length(horizons), length(countries)),
    dimnames = list(
      response = responses, shock = shocks,
      horizon = horizons, country = countries
    )
  )
  radius <- setNames(rep(NA_real_, length(countries)), countries)
  for (i in seq_along(countries)) {
    S <- sigma_u[i, , ]
    P <- tryCatch(t(chol((S + t(S)) / 2)), error = function(e) NULL)
    if (is.null(P) || any(!is.finite(P))) next
    Phi <- b_hat[i] * A_hat
    radius[i] <- max(Mod(eigen(Phi, only.values = TRUE)$values))
    impact <- cbind(sweep(P, 2L, diag(P), "/"), b_hat[i] * G_shocks)
    for (h in seq_along(horizons)) {
      irf[, , h, i] <- impact
      if (h < length(horizons)) impact <- Phi %*% impact
    }
  }
  valid <- apply(is.finite(irf), 4L, all)
  if (!any(valid)) {
    stop("No country has a finite IRF and positive definite residual covariance.")
  }
  if (any(!valid)) {
    warning("IRF unavailable for: ", paste(countries[!valid], collapse = ", "),
            call. = FALSE)
  }
  unstable <- valid & radius >= 1
  if (any(unstable)) {
    warning("Unstable dynamics for: ", paste(countries[unstable], collapse = ", "),
            call. = FALSE)
  }
  palette <- c(
    USA = "#173C78", GBR = "#3582CC", FRA = "#3300FF", ITA = "#AA3CF6",
    ESP = "#FF001A", NLD = "#6E00AA", POL = "#B2006E", BEL = "#BB6E1A",
    SWE = "#5E5508", IRL = "#F600BB", ISR = "#88002A", NOR = "#4C332A",
    COL = "#C46690", CZE = "#2A7708", PRT = "#3C9088", FIN = "#004C08",
    GRC = "#80882A", HUN = "#994411", SVK = "#006E5E", EST = "#009900",
    LVA = "#006699"
  )
  symbols <- c(16L, 2L, 15L, 5L, 17L, 10L, 1L, 3L, 18L, 4L, 25L,
               7L, 6L, 8L, 9L, 0L, 13L, 12L, 11L, 14L, 61L,
               35L, 124L, 126L, 21L, 22L, 24L)
  extras <- sort(setdiff(countries, names(palette)))
  if (length(extras)) {
    palette <- c(palette, setNames(grDevices::hcl.colors(length(extras), "Dark 3"),
                                   extras))
  }
  plotted <- intersect(names(palette), countries[valid])
  style <- match(plotted, names(palette))
  colors <- unname(palette[style])
  pch <- rep_len(symbols, length(palette))[style]
  irf <- irf[, , , plotted, drop = FALSE]
  n_plot <- length(plotted)
  legend_rows <- ceiling(n_plot / 7L)
  legend_cols <- ceiling(n_plot / legend_rows)
  legend_b <- b_hat[match(plotted, countries)]
  legend_order <- order(-legend_b, plotted)
  legend_index <- as.vector(matrix(
    c(legend_order, rep(NA_integer_, legend_rows * legend_cols - n_plot)),
    nrow = legend_rows, ncol = legend_cols, byrow = TRUE
  ))
  legend_labels <- plotted[legend_index]
  legend_labels[is.na(legend_labels)] <- ""
  draw_irf <- function(shock_indices = seq_along(shocks), preview = FALSE) {
    n_display <- length(shock_indices)
    old_par <- graphics::par(no.readonly = TRUE)
    on.exit({
      graphics::layout(1L)
      graphics::par(old_par)
    }, add = TRUE)
    graphics::layout(
      rbind(matrix(seq_len(2L*n_display), nrow = n_display, byrow = TRUE),
            rep(2L*n_display+1L, 2L)),
      heights = c(rep(1, n_display), max(0.28, 0.12 * legend_rows))
    )
    graphics::par(mar = c(3.2, 5.9, 3.15, 1.05), mgp = c(2.5, 0.8, 0),
                  tcl = -0.25, las = 1, cex = 1,
                  cex.axis = 1.75, cex.main = 1.90, font.main = 1)
    if (preview) {
      graphics::par(mar = c(2.7, 4.1, 2.4, 0.6), mgp = c(2, 0.6, 0),
                    cex.axis = 0.85, cex.main = 1)
    }
    for (j in shock_indices) {
      for (r in seq_along(responses)) {
        curves <- matrix(irf[r, j, , ], nrow = length(horizons), ncol = n_plot)
        scale_at <- if (j <= 2L && j == r && any(curves[-1L, ] != 0)) {
          horizons > 0L
        } else {
          rep(TRUE, length(horizons))
        }
        y_range <- range(c(0, curves[scale_at, , drop = FALSE]))
        ideal_step <- max(1, 1000 * diff(y_range) / 3)
        nice_steps <- ceiling(
          c(1, 1.5, 2, 2.5, 3, 4, 5, 6, 8, 10) *
            10^floor(log10(ideal_step))
        )
        step_milli <- max(nice_steps[nice_steps <= ideal_step * (1 + 1e-12)])
        first_tick <- round(1000 * mean(y_range) / step_milli - 1.5)
        ticks <- (first_tick + 0:3) * step_milli / 1000
        y_extent <- range(y_range, ticks)
        padding <- 0.025 * diff(y_extent)
        ylim <- y_extent + c(-padding, padding)
        tick_labels <- sprintf("%.3f", ticks)
        graphics::plot(horizons, curves[, 1L], type = "n", axes = FALSE,
                       xlim = range(horizons), ylim = ylim, yaxs = "i",
                       xlab = "", ylab = "")
        panel_index <- (j - 1L) * length(responses) + r
        panel_label <- paste0("(", letters[panel_index], ")")
        graphics::title(main = paste(panel_label, shocks[j], "shock ->", responses[r]))
        graphics::axis(1L, at = seq.int(0L, 20L, 5L))
        graphics::axis(2L, at = ticks, labels = tick_labels,
                       las = 1, gap.axis = -1)
        graphics::box(bty = "l")
        graphics::abline(h = ticks, col = "grey92", lwd = 0.7)
        graphics::abline(h = 0, col = "grey45", lty = 2, lwd = 0.9)
        if (all(curves == 0)) next
        graphics::matlines(horizons, curves, col = colors, lty = 1, lwd = 1.35)
        for (i in seq_len(n_plot)) {
          y <- curves[, i]
          visible <- y >= ylim[1L] & y <= ylim[2L] & y != 0
          at <- which(visible & horizons %% 4L == (style[i] - 1L) %% 4L &
                        abs(y) > 0.012 * diff(ylim))
          if (!length(at)) {
            candidates <- which(visible)
            at <- candidates[which.max(abs(y[candidates]))]
          }
          graphics::points(horizons[at], y[at], pch = pch[i], col = colors[i],
                           bg = colors[i], cex = 0.83, lwd = 1.1)
        }
      }
    }
    graphics::par(mar = rep(0.2, 4L))
    graphics::plot.new()
    graphics::legend("center", legend = legend_labels,
                     col = colors[legend_index], pch = pch[legend_index],
                     pt.bg = colors[legend_index], lty = 1, lwd = 1.35,
                     ncol = legend_cols, cex = if (preview) 0.8 else 1.75, bty = "n")
  }
  width <- 13
  height <- 3.8*n_shocks + 0.35*legend_rows
  grDevices::pdf(output_file, width=width, height=height, useDingbats=FALSE)
  tryCatch(draw_irf(), finally=grDevices::dev.off())
  if (show_plots) {
    for (j in seq_along(shocks)) draw_irf(j, preview = TRUE)
  }
  invisible(list(irf=irf, spectral_radius=radius[plotted],
                 omitted_zero_X=setdiff(x_names,x_names[active_x]),
                 unavailable_countries=countries[!valid]))
}

.house_histogram <- function(b, output_file, show_plot = FALSE) {
  b_hat <- as.numeric(b)
  stopifnot(length(b_hat) > 0L, all(is.finite(b_hat)))
  breaks <- seq(min(b_hat), max(b_hat), length.out = 20L)
  h <- graphics::hist(b_hat, breaks = breaks, plot = FALSE)
  gap <- 0.05 * diff(h$breaks)
  filled <- h$counts > 0
  draw_histogram <- function() {
    old_par <- graphics::par(
      mar = c(5.2, 5.8, 1.2, 1.2),
      mgp = c(3.2, 0.9, 0),
      fg = "black", col.axis = "black", col.lab = "black"
    )
    on.exit(graphics::par(old_par), add = TRUE)
    graphics::plot(
      NA_real_, NA_real_, type = "n",
      xlim = range(h$breaks),
      ylim = c(0, max(h$counts) * 1.08),
      xaxs = "i", yaxs = "i", axes = FALSE, main = "",
      xlab = expression(hat(italic(b))[italic(i)]),
      ylab = "Number of countries",
      cex.lab = 1.6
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
  grDevices::pdf(output_file,width=7,height=5,useDingbats=FALSE)
  tryCatch(draw_histogram(),finally=grDevices::dev.off())
  if (show_plot) draw_histogram()
  invisible(h)
}

.house_coefficient_table <- function(fit, x_names, model) {
  regressors <- c("lag_HP","lag_RP",x_names)
  grid <- expand.grid(response=c("HP","RP"),regressor=regressors,
                      KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE)
  grid$model <- model
  grid$estimate_unadjusted <- as.vector(fit$D)
  grid$se_unadjusted <- as.vector(fit$se_D)
  grid$estimate_bias_corrected <- as.vector(fit$D_bc)
  grid$se_bias_corrected <- as.vector(fit$se_D_bc)
  grid$fixed_by_normalization <- grid$response=="HP" & grid$regressor=="lag_HP"
  grid$restricted_zero <- !grid$fixed_by_normalization &
    grid$estimate_bias_corrected==0 & grid$se_bias_corrected==0
  grid$t_value <- ifelse(grid$se_bias_corrected>0,
                        grid$estimate_bias_corrected/grid$se_bias_corrected,NA_real_)
  grid$significant_at_1_64 <- !is.na(grid$t_value) & abs(grid$t_value)>1.64
  grid
}

.house_b_table <- function(fit,countries,retained) {
  data.frame(country=countries,b_hat=fit$b,se_b=fit$se_b,
             t_value=fit$b/fit$se_b,retained_in_refit=retained)
}

.house_C_table <- function(fit,countries) {
  x <- expand.grid(response=c("HP","RP"),country=countries,
                   KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE)
  x$estimate <- as.vector(fit$C)
  x$standard_error <- as.vector(fit$se_C)
  x
}


# Run the selected model from the packaged data.
run_house <- function(data_dir, output_dir, show_plots = interactive()) {
  panel <- read.csv(file.path(data_dir, "house_model_panel.csv"),
                    stringsAsFactors=FALSE, check.names=FALSE)
  responses <- c("HP", "RP")
  regressors <- c("lag_HP", "lag_RP", "POP", "ER", "CPI", "GDP")
  required <- c("country", "quarter", "lag_quarter", responses, regressors)
  stopifnot(identical(names(panel), required), !anyNA(panel))
  countries <- unique(panel$country)
  periods <- unique(panel$quarter)
  all_periods <- unlist(lapply(2007:2024, function(y) paste0(y, "-Q", 1:4)))
  expected_periods <- all_periods[-(1:2)]
  lag_periods <- all_periods[-c(1L, length(all_periods))]
  stopifnot(length(countries)==20L, identical(periods, expected_periods),
            nrow(panel)==20L*70L, !anyDuplicated(paste(panel$country,panel$quarter)))
  keys <- paste(panel$country, panel$quarter)
  at <- match(paste(rep(countries, times=70L), rep(periods, each=20L)), keys)
  stopifnot(!anyNA(at))
  panel <- panel[at, , drop=FALSE]
  stopifnot(identical(panel$lag_quarter, rep(lag_periods, each=20L)),
            all(is.finite(as.matrix(panel[, c(responses,regressors)]))))
  n <- length(countries); T <- length(periods)
  Y <- array(0, c(2L,n,T+1L)); W <- array(0,c(6L,n,T))
  for (j in seq_along(regressors)) W[j,,] <- matrix(panel[[regressors[j]]],n,T)
  for (j in seq_along(responses)) {
    Y[j,,1L] <- W[j,,1L]
    Y[j,,2:(T+1L)] <- matrix(panel[[responses[j]]],n,T)
    stopifnot(identical(unname(W[j,,]),unname(Y[j,,1:T])))
  }
  # Validate centering; never re-center on the full or refined sample.
  stopifnot(max(abs(apply(Y,c(1L,3L),mean)))<1e-10,
            max(abs(apply(W,c(1L,3L),mean)))<1e-10)
  fit <- fit_house_model(Y,W,refine=TRUE,raw_se=TRUE)
  stopifnot(fit$N==20L,fit$T==70L,fit$K==7L,sum(fit$keep_units)==16L,
            !is.null(fit$refined))
  dir.create(output_dir,recursive=TRUE,showWarnings=FALSE)
  x_names <- c("POP","ER","CPI","GDP")
  retained <- countries[fit$keep_units]
  write.csv(.house_coefficient_table(fit$full,x_names,"full"),
            file.path(output_dir,"coefficients_full.csv"),row.names=FALSE)
  write.csv(.house_coefficient_table(fit$refined,x_names,"refined"),
            file.path(output_dir,"coefficients_refined.csv"),row.names=FALSE)
  write.csv(.house_b_table(fit$full,countries,fit$keep_units),
            file.path(output_dir,"exposures_full.csv"),row.names=FALSE)
  write.csv(.house_b_table(fit$refined,retained,rep(TRUE,length(retained))),
            file.path(output_dir,"exposures_refined.csv"),row.names=FALSE)
  write.csv(.house_C_table(fit$full,countries),
            file.path(output_dir,"fixed_effects_full.csv"),row.names=FALSE)
  write.csv(.house_C_table(fit$refined,retained),
            file.path(output_dir,"fixed_effects_refined.csv"),row.names=FALSE)
  pooling <- data.frame(Q=fit$pooling$Q,p_value_original_formula=fit$pooling$p_value,
                        p_value_upper_tail=pnorm(fit$pooling$Q,lower.tail=FALSE))
  write.csv(pooling,file.path(output_dir,"pooling_test.csv"),row.names=FALSE)
  inputs <- list(Y=Y,W=W,countries=countries,x_names=x_names,
                 raw_periods=all_periods,response_periods=periods,
                 lag_periods=lag_periods,input_state="already_transformed_and_demeaned")
  saveRDS(inputs,file.path(output_dir,"model_inputs.rds"))
  saveRDS(fit,file.path(output_dir,"estimates.rds"))
  .house_histogram(fit$full$b, file.path(output_dir, "exposure_histogram.pdf"),
                   show_plot = show_plots)
  irf <- .house_irf(Y[,fit$keep_units,,drop=FALSE],W[,fit$keep_units,,drop=FALSE],
                    fit$refined,retained,x_names,file.path(output_dir,"irf_refined.pdf"),
                    show_plots = show_plots)
  saveRDS(irf,file.path(output_dir,"irf_refined.rds"))
  write.csv(as.data.frame.table(irf$irf,responseName="response_value",stringsAsFactors=FALSE),
            file.path(output_dir,"irf_values.csv"),row.names=FALSE)
  write.csv(data.frame(country=names(irf$spectral_radius),spectral_radius=irf$spectral_radius),
            file.path(output_dir,"dynamic_roots.csv"),row.names=FALSE)
  writeLines(capture.output(sessionInfo()),file.path(output_dir,"session_info.txt"))
  cat(sprintf("House: N=%d, effective T=%d, K=%d, retained N=%d; Q=%.10f, p=%.10g\n",
              fit$N,fit$T,fit$K,length(retained),fit$pooling$Q,pooling$p_value_upper_tail))
  invisible(list(inputs=inputs,fit=fit,irf=irf,output_dir=output_dir))
}

# Console output corresponding to the reported model results.
show_house_results <- function(result) {
  fit <- result$fit
  countries <- result$inputs$countries
  x_names <- result$inputs$x_names
  model_names <- c("Full model", "Refined model")
  models <- list(fit$full, fit$refined)
  country_sets <- list(countries, countries[fit$keep_units])
  tables <- vector("list", length(models))
  names(tables) <- c("full", "refined")

  cat("\nHouse application - selected specification C\n")
  cat("Raw data: 2007 Q1 to 2024 Q4\n")
  cat("Regression responses: 2007 Q3 to 2024 Q4\n")
  cat(sprintf("Full N = %d; refined N = %d; T = %d; HAC K = %d\n",
              fit$N, sum(fit$keep_units), fit$T, fit$K))
  cat("Significant means abs(t) > 1.64. A11 is fixed at 1.\n")
  cat("Refined coefficients with estimate and SE both zero are restricted to zero.\n")

  for (j in seq_along(models)) {
    model <- models[[j]]
    coefficients <- .house_coefficient_table(model, x_names, names(tables)[j])
    shown_coefficients <- coefficients[, c(
      "response", "regressor", "estimate_bias_corrected", "se_bias_corrected",
      "t_value", "significant_at_1_64"
    )]
    names(shown_coefficients) <- c("Response", "Regressor", "Estimate", "SE",
                                  "t", "Significant")
    retained <- if (j == 1L) fit$keep_units else rep(TRUE, length(country_sets[[j]]))
    exposures <- .house_b_table(model, country_sets[[j]], retained)

    cat("\n", model_names[j], " - bias-corrected coefficients\n", sep = "")
    print(shown_coefficients, row.names = FALSE, digits = 6)
    cat("\n", model_names[j], " - country exposures\n", sep = "")
    print(exposures, row.names = FALSE, digits = 6)
    tables[[j]] <- list(coefficients = coefficients, exposures = exposures)
  }

  cat("\nCountries excluded from the refined model: ",
      paste(countries[!fit$keep_units], collapse = ", "), "\n", sep = "")
  cat("\nPooling test (full sample)\n")
  print(data.frame(Q = fit$pooling$Q,
                   p_value = pnorm(fit$pooling$Q, lower.tail = FALSE)),
        row.names = FALSE, digits = 10)
  cat("\nSaved outputs: ",
      normalizePath(result$output_dir, winslash = "/", mustWork = TRUE), "\n",
      sep = "")
  cat("Complete IRF figure: irf_refined.pdf\n")
  cat("Exposure histogram: exposure_histogram.pdf\n")
  if (interactive()) {
    cat("Plots contains the histogram and five IRF pages, one shock per page.\n")
    cat("Use the Plots back/forward arrows or Zoom to inspect the figures.\n")
  }
  cat("All estimates are in house_results$fit.\n")
  cat("Display tables are in house_results$tables; IRF values are in house_results$irf.\n")
  invisible(tables)
}

house_output_dir <- Sys.getenv("HOUSE_OUTPUT_DIR",unset="")
house_args <- commandArgs(trailingOnly=TRUE)
for (j in seq_along(house_args)) {
  if (grepl("^--output-dir=",house_args[j]))
    house_output_dir <- sub("^--output-dir=","",house_args[j])
  if (house_args[j]=="--output-dir") {
    if (j==length(house_args)) stop("--output-dir requires a directory.")
    house_output_dir <- house_args[j+1L]
  }
}
if (!nzchar(house_output_dir)) house_output_dir <- file.path(house_case_dir,"Output")
house_results <- run_house(file.path(house_case_dir,"2.1.2_Data"),house_output_dir)

house_results$tables <- show_house_results(house_results)
