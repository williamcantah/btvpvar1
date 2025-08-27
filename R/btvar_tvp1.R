#' Mixture-Innovation TVP-VAR with Stochastic Volatility (KLS, 2009)
#'
#' @description
#' Works directly with a data.frame. Supports weekly, monthly, quarterly, annual (or "auto").
#' Lets the user pick impulse & response variables. Provides IRFs, FEVDs (Cholesky &
#' Generalized), and time-varying FEVD plots. Includes numeric-stability guards that
#' force covariance matrices to be symmetric positive-definite to avoid crashes.
#'
#' @keywords TVP-VAR Stochastic-Volatility FEVD IRF Koop-Leon-Gonzalez-Strachan
#' @name mixtvpvar
NULL

# ============================ Utilities ============================

sym <- function(S) (S + t(S)) / 2

# Robust SPD projection: handles 1x1 and near-singular cases
make_spd <- function(S, tol = 1e-10) {
  S <- as.matrix(sym(S))
  d <- nrow(S)
  if (d == 1L) return(matrix(max(S[1,1], tol), 1, 1))
  ee   <- eigen(S, symmetric = TRUE)
  vals <- pmax(Re(ee$values), tol)
  V    <- Re(ee$vectors)
  VDh  <- V %*% diag(sqrt(vals), d, d)
  tcrossprod(VDh)
}

make_spd_nearPD <- function(S) as.matrix(Matrix::nearPD(sym(as.matrix(S)), corr = FALSE)$mat)

lag_matrix <- function(Y, p) {
  T <- nrow(Y); k <- ncol(Y)
  if (T <= p)
    stop(sprintf("After aggregation there are only %d usable rows but lags = %d. ",
                 T, p),
         "Check date parsing/frequency, aggregation, missing values, or reduce 'lags'.")
  L <- do.call(cbind, lapply(1:p, function(i)
    rbind(matrix(NA_real_, i, k), Y[1:(T - i), , drop = FALSE])
  ))
  colnames(L) <- as.vector(sapply(1:p, function(i) paste0(colnames(Y), "_L", i)))
  L
}

A_from_a <- function(a_vec, p) {
  A <- diag(p); idx <- 1
  for (j in 2:p) { len <- j - 1; A[j, 1:(j-1)] <- a_vec[idx:(idx + len - 1)]; idx <- idx + len }
  A
}

a_from_A <- function(A) { p <- nrow(A); unlist(lapply(2:p, function(j) A[j, 1:(j-1)])) }

# Carter–Kohn simulation smoother (random-walk state, numerically stabilized)
ck_smoother <- function(y, Zt, Ht, Qt, a0, P0, keep_mask = NULL) {
  p <- nrow(y); T <- ncol(y); m <- length(a0)
  a_filt <- matrix(0, m, T); P_filt <- array(0, c(m, m, T))

  at <- as.numeric(a0)
  Pt <- make_spd(P0)
  Qt <- make_spd(Qt)

  for (t in seq_len(T)) {
    Pt <- if (!is.null(keep_mask) && !keep_mask[t]) sym(Pt) else make_spd(Pt + Qt)
    Z <- Zt[[t]]; H <- make_spd(Ht[[t]])
    Ft <- make_spd(Z %*% Pt %*% t(Z) + H)
    Kt <- Pt %*% t(Z) %*% solve(Ft)
    vt <- y[, t, drop = FALSE] - Z %*% at
    at <- as.numeric(at + Kt %*% vt)
    Pt <- sym(Pt - Kt %*% Z %*% Pt)
    a_filt[, t]  <- at
    P_filt[, , t] <- Pt
  }

  x_smooth <- matrix(0, m, T)
  x <- a_filt[, T]; x_smooth[, T] <- x
  if (T >= 2) {
    for (t in (T-1):1) {
      Ptt  <- P_filt[, , t]
      Ptt1 <- make_spd(Ptt + Qt)
      Jt   <- Ptt %*% solve(Ptt1)
      x    <- a_filt[, t] + Jt %*% (x - a_filt[, t])
      x_smooth[, t] <- x
    }
  }
  list(x = x_smooth, a_filt = a_filt, P_filt = P_filt)
}

# Kim–Shephard–Chib 7-component mixture for log(chi^2)
ksc_params <- list(
  q = c(0.00730, 0.10556, 0.00002, 0.04395, 0.34001, 0.24566, 0.25750),
  m = c(-11.40039, -5.24321, -9.83726, 1.50746, -0.65098, 0.52478, -2.35859),
  v = c(5.79596, 2.61369, 5.17950, 0.16735, 0.64009, 0.34023, 1.26261)
)

sample_ksc_states <- function(e2_log) {
  T <- nrow(e2_log); k <- ncol(e2_log); comp <- matrix(1L, T, k)
  for (j in seq_len(k)) for (t in seq_len(T)) {
    w <- ksc_params$q * stats::dnorm(e2_log[t, j], mean = ksc_params$m, sd = sqrt(ksc_params$v))
    comp[t, j] <- sample.int(7, 1, prob = w / sum(w))
  }
  comp
}

# ================== Data-frame interface & frequency handling ==================

.infer_freq <- function(x) {
  if (inherits(x, c("Date","POSIXct","POSIXlt"))) {
    px <- try(xts::periodicity(xts::xts(rep(1, length(x)), order.by = as.Date(x))), silent = TRUE)
    if (!inherits(px, "try-error")) {
      sc <- px$scale
      if (grepl("weekly", sc, TRUE)) return("weekly")
      if (grepl("monthly", sc, TRUE)) return("monthly")
      if (grepl("quarterly", sc, TRUE)) return("quarterly")
      if (grepl("yearly|annual", sc, TRUE)) return("annual")
      if (grepl("daily", sc, TRUE)) return("daily")
    }
    d <- stats::median(diff(as.integer(as.Date(x))), na.rm = TRUE)
    if (is.finite(d)) {
      if (d <= 10)  return("weekly")
      if (d <= 45)  return("monthly")
      if (d <= 120) return("quarterly")
      return("annual")
    }
  }
  "annual"
}

# robust converter for decimal years, year-quarters, strings, etc.
.to_date <- function(x) {
  if (inherits(x, c("Date","POSIXct","POSIXlt"))) return(as.Date(x))

  if (is.numeric(x)) {
    frac <- abs(x - floor(x))
    if (all(is.finite(x)) && all(x > 1800 & x < 3000) && any(frac > 0))
      return(as.Date(lubridate::date_decimal(x)))
    return(as.Date(x, origin = "1970-01-01"))
  }

  if (is.character(x)) {
    xc <- trimws(x)
    qtry <- suppressWarnings(zoo::as.yearqtr(xc, format = c("%Y Q%q","%YQ%q","%Y-Q%q","%Y/%q")))
    if (!all(is.na(qtry))) return(as.Date(qtry))
    dtry <- suppressWarnings(as.Date(xc))
    if (!all(is.na(dtry))) return(dtry)
    ntry <- suppressWarnings(as.numeric(xc))
    if (!all(is.na(ntry)))  return(as.Date(lubridate::date_decimal(ntry)))
  }

  stop("Could not parse 'date_col'. Pre-convert (e.g., lubridate::date_decimal or zoo::as.yearqtr).")
}

#' Prepare Y matrix and time labels from a data frame
#'
#' @param df A data.frame containing date/time column and target columns.
#' @param y_cols Character vector of variable names to include in the VAR (order matters).
#' @param date_col Name of the date column in `df`.
#' @param freq Frequency: "weekly", "monthly", "quarterly", "annual", "daily", or "auto".
#' @param agg Aggregation rule within period: "last", "first", "mean", "sum", "median".
#' @param complete Fill in missing periods (TRUE) or keep observed only (FALSE).
#' @param week_start Start of week (1 = Monday).
#'
#' @return list with Y (matrix), yearlab (numeric), period (Date), and freq.
#' @export
prepare_from_df <- function(df, y_cols, date_col, freq = "auto", agg = "last", complete = TRUE, week_start = 1) {
  stopifnot(date_col %in% names(df), all(y_cols %in% names(df)))
  d <- df[, c(date_col, y_cols), drop = FALSE]
  if (!inherits(d[[date_col]], c("Date","POSIXct","POSIXlt"))) d[[date_col]] <- .to_date(d[[date_col]])
  if (identical(freq, "auto")) freq <- .infer_freq(d[[date_col]])
  unit <- switch(freq, weekly = "week", monthly = "month", quarterly = "quarter", annual = "year", daily = "day",
                 stop("Unsupported frequency: ", freq))

  # period index
  d$.__period__ <- if (unit == "week") {
    lubridate::floor_date(d[[date_col]], unit = "week", week_start = week_start)
  } else {
    lubridate::floor_date(d[[date_col]], unit = unit)
  }

  fun <- switch(agg,
                last   = function(z) dplyr::last(z[!is.na(z)]),
                first  = function(z) dplyr::first(z[!is.na(z)]),
                mean   = function(z) mean(z, na.rm = TRUE),
                sum    = function(z) sum(z, na.rm = TRUE),
                median = function(z) stats::median(z, na.rm = TRUE),
                stop("Unknown agg: ", agg))

  d_agg <- d |>
    dplyr::group_by(.__period__) |>
    dplyr::summarise(dplyr::across(dplyr::all_of(y_cols), fun), .groups = "drop")

  if (isTRUE(complete)) {
    seq_by <- switch(freq, weekly = "1 week", monthly = "1 month", quarterly = "3 months", annual = "1 year", daily = "1 day")
    full_idx <- tibble::tibble(.__period__ = seq(min(d_agg$.__period__, na.rm = TRUE),
                                                 max(d_agg$.__period__, na.rm = TRUE),
                                                 by = seq_by))
    d_agg <- dplyr::right_join(full_idx, d_agg, by = ".__period__")
  }

  yearlab <- switch(freq,
                    monthly   = as.numeric(zoo::as.yearmon(d_agg$.__period__)),
                    quarterly = as.numeric(zoo::as.yearqtr(d_agg$.__period__)),
                    weekly    = lubridate::decimal_date(d_agg$.__period__ + lubridate::days(3)),
                    annual    = lubridate::decimal_date(d_agg$.__period__ + lubridate::days(182)),
                    daily     = lubridate::decimal_date(d_agg$.__period__),
                    lubridate::decimal_date(d_agg$.__period__))

  list(Y = as.matrix(d_agg[, y_cols, drop = FALSE]),
       yearlab = as.numeric(yearlab),
       period = d_agg$.__period__,
       freq = freq)
}

# ---------- New helpers for automatic IRF dates & labels ----------
.pretty_label <- function(y, freq) {
  d <- as.Date(lubridate::date_decimal(y))
  switch(freq,
         "monthly"   = format(zoo::as.yearmon(d), "%Y-%m"),
         "quarterly" = format(zoo::as.yearqtr(d), "%Y Q%q"),
         "weekly"    = strftime(d, "%G-W%V"),
         "annual"    = format(d, "%Y"),
         "daily"     = format(d, "%Y-%m-%d"),
         format(d, "%Y-%m-%d"))
}

.auto_irf_dates <- function(keep_year, freq, n = 4L) {
  T <- length(keep_year)
  n <- min(n, T)
  idx <- unique(pmax(1L, pmin(T, round(seq(1, T, length.out = n)))))
  ys  <- keep_year[idx]
  labs <- vapply(ys, function(x) .pretty_label(x, freq), character(1))
  stats::setNames(as.list(ys), labs)
}

# ============================ VAR(p) regressor builder ============================

build_regressors <- function(Y, tau = 40, p = ncol(Y), plag = 2) {
  Tfull <- nrow(Y)
  ylags <- lag_matrix(Y, plag)
  keep  <- (plag + tau + 1):Tfull
  if (length(keep) < 1)
    stop(sprintf("Not enough observations after lags (%d) and tau (%d). Need > %d rows post-aggregation.",
                 plag, tau, plag + tau))
  ylags <- ylags[keep, , drop = FALSE]
  y     <- t(Y[keep, , drop = FALSE])
  T     <- ncol(y)
  m     <- p + plag * (p^2)
  Zt <- vector("list", T)
  for (i in seq_len(T)) {
    z <- diag(p)
    for (L in 1:plag) {
      xL <- ylags[i, ((L-1)*p+1):(L*p)]
      z  <- cbind(z, kronecker(diag(p), matrix(xL, nrow = 1)))
    }
    Zt[[i]] <- z
  }
  list(y = y, Zt = Zt, T = T, p = p, m = m, ylags = ylags, keep_idx = keep)
}

# ============================ MCMC Sampler ============================

mixtvpvar_fit <- function(Y, yearlab, plag = 2, tau = 40,
                          nrep = 15000, nburn = 5000, nthin = 1,
                          print_every = 100, seed = 123) {
  set.seed(seed)
  p <- ncol(Y); R <- build_regressors(Y, tau = tau, p = p, plag = plag)
  y <- R$y; Zt <- R$Zt; T <- R$T; m <- R$m; keep_year <- yearlab[R$keep_idx]

  # Priors
  B0_mean <- rep(0, m); B0_var <- diag(m) * 4
  a0_mean <- rep(0, p*(p-1)/2); a0_var <- diag(p*(p-1)/2) * 4
  h0_mean <- rep(0, p); h0_var <- diag(p) * 4
  k_Q <- 0.01; k_S <- 0.1; k_W <- 0.01
  Q_scale <- diag(m) * (k_Q^2) * tau; Q_df <- m + tau
  W_scale <- diag(p) * (k_W^2) * (1 + p); W_df <- p + 1
  num_a <- p*(p-1)/2
  S_blocks <- lapply(2:p, function(j) diag(j-1) * (k_S^2) * (1 + (j-1)))
  S_dfs    <- sapply(2:p, function(j) (j-1) + 1)

  # Initial values
  B_t <- matrix(0, m, T); a_t <- matrix(0, num_a, T); h_t <- matrix(0, p, T)
  Q <- diag(m) * 1e-4; W <- diag(p) * 1e-3; S_list <- lapply(2:p, function(j) diag(j-1) * 1e-4)
  K1 <- rep(1L, T); K2 <- rep(1L, T)

  ndraw <- length(seq.int(from = nburn + nthin, to = nburn + nrep, by = nthin))
  post <- list(
    B = array(NA_real_, c(m, T, ndraw)), a = array(NA_real_, c(num_a, T, ndraw)),
    h = array(NA_real_, c(p, T, ndraw)), Q = array(NA_real_, c(m, m, ndraw)),
    W = array(NA_real_, c(p, p, ndraw)), S = vector("list", ndraw),
    pB = numeric(ndraw), ph = numeric(ndraw)
  )
  store <- 0L; Ht_list <- vector("list", T)
  message(sprintf("Sampling %d + %d (%s)", nburn, nrep, format(Sys.time())))

  for (itr in 1:(nburn + nrep)) {
    # I) B_{1:T}
    for (t in seq_len(T)) {
      A <- A_from_a(a_t[, t], p); Sdiag <- diag(exp(0.5 * h_t[, t]))
      H <- solve(A) %*% (Sdiag %*% Sdiag) %*% t(solve(A))
      Ht_list[[t]] <- make_spd(H)
    }
    B_out <- ck_smoother(y = y, Zt = Zt, Ht = Ht_list, Qt = make_spd(Q), a0 = B0_mean, P0 = make_spd(B0_var), keep_mask = as.logical(K1))
    B_t <- B_out$x
    if (T >= 2) {
      dB <- t(B_t[, -1, drop = FALSE] - B_t[, -T, drop = FALSE])
      SSe <- crossprod(dB) + Q_scale
      Q <- MCMCpack::riwish(v = Q_df + T - 1, S = SSe)
    }

    # II) a_{1:T} (triangular elements)
    y_hat <- matrix(0, p, T)
    for (t in seq_len(T)) y_hat[, t] <- y[, t] - Zt[[t]] %*% B_t[, t]
    sig2_t <- t(exp(h_t))
    idx <- 1
    for (j in 2:p) {
      Zc <- -t(y_hat)[, 1:(j-1), drop = FALSE]
      yj <- y_hat[j, ]; Hj <- matrix(sig2_t[, j], ncol = 1)
      Z_list <- lapply(seq_len(T), function(ti) matrix(Zc[ti, ], nrow = 1))
      H_list <- lapply(seq_len(T), function(ti) matrix(Hj[ti], 1, 1))
      keep <- rep(TRUE, T)
      a_out <- ck_smoother(y = matrix(yj, 1, T), Zt = Z_list, Ht = H_list,
                           Qt = make_spd(as.matrix(S_list[[j - 1]])), a0 = rep(0, j - 1), P0 = diag(j - 1), keep_mask = keep)
      a_t[idx:(idx + j - 2), ] <- a_out$x
      if (T >= 2) {
        da <- t(a_t[idx:(idx + j - 2), -1, drop = FALSE] - a_t[idx:(idx + j - 2), -T, drop = FALSE])
        SSe_a <- crossprod(da) + S_blocks[[j-1]]
        S_list[[j-1]] <- MCMCpack::riwish(v = S_dfs[j-1] + T - 1, S = SSe_a)
      }
      idx <- idx + (j - 1)
    }

    # III) h_{1:T}
    e2 <- matrix(0, T, p)
    for (t in seq_len(T)) { A <- A_from_a(a_t[, t], p); e_t <- A %*% y_hat[, t]; e2[t, ] <- e_t^2 }
    y_star <- log(e2 + 1e-3)
    comp <- sample_ksc_states(y_star)
    y_adj <- v_adj <- matrix(0, T, p)
    for (j in seq_len(p)) for (t in seq_len(T)) { k <- comp[t, j]; y_adj[t, j] <- y_star[t, j] - (ksc_params$m[k] - 1.2704); v_adj[t, j] <- ksc_params$v[k] }
    for (j in seq_len(p)) {
      Z_list <- lapply(seq_len(T), function(ti) matrix(1, 1, 1))
      H_list <- lapply(seq_len(T), function(ti) matrix(v_adj[ti, j], 1, 1))
      h_out <- ck_smoother(y = matrix(y_adj[, j], 1, T), Zt = Z_list, Ht = H_list,
                           Qt = matrix(W[j, j], 1, 1), a0 = 0, P0 = 1, keep_mask = as.logical(K2))
      h_t[j, ] <- h_out$x
    }
    if (T >= 2) {
      dh <- t(h_t[, -1, drop = FALSE] - h_t[, -T, drop = FALSE]); SSe_h <- crossprod(dh) + W_scale
      W <- MCMCpack::riwish(v = W_df + T - 1, S = SSe_h)
    }

    # IV) mixture probabilities/indicators (simple Bernoulli)
    K1 <- as.integer(stats::runif(T) < 0.5); K2 <- as.integer(stats::runif(T) < 0.5)
    pB <- stats::rbeta(1, 1 + sum(K1), 1 + T - sum(K1))
    ph <- stats::rbeta(1, 1 + sum(K2), 1 + T - sum(K2))

    if (itr > nburn && ((itr - nburn) %% nthin == 0)) {
      store <- store + 1L
      post$B[, , store] <- B_t; post$a[, , store] <- a_t; post$h[, , store] <- h_t
      post$Q[, , store] <- Q; post$W[, , store] <- W; post$S[[store]] <- S_list
      post$pB[store] <- pB; post$ph[store] <- ph
    }
    if (itr %% print_every == 0) message(sprintf("iter %d  pB=%.3f  ph=%.3f", itr, pB, ph))
  }
  list(post = post, keep_year = keep_year, p = p, m = m, T = T, plag = plag)
}

# ================= IRFs and FEVD =================

coef_mats_from_B <- function(B_t, p, plag) {
  offset <- p; A1 <- matrix(0, p, p*plag)
  for (L in 1:plag) {
    block <- matrix(B_t[(offset + (L-1)*p^2 + 1):(offset + L*p^2)], nrow = p, byrow = TRUE)
    A1[, ((L-1)*p + 1):(L*p)] <- block
  }
  cbind(diag(p), A1)
}

companion <- function(B_t, p, plag) {
  Phi <- matrix(0, p*plag, p*plag); C <- coef_mats_from_B(B_t, p, plag)
  Phi[1:p, 1:(p*plag)] <- C[, (p+1):(p + p*plag)]
  if (plag > 1) Phi[(p+1):(p*plag), 1:(p*(plag-1))] <- diag(p*(plag-1))
  Phi
}

`%^%` <- function(A, n) { if (n == 0) return(diag(nrow(A))); out <- A; for (i in 2:n) out <- out %*% A; out }

assemble_mats_t <- function(draw, t_idx) {
  p <- nrow(draw$h); a_t <- draw$a[, t_idx]; B_t <- draw$B[, t_idx]
  A <- A_from_a(a_t, p); S <- diag(exp(0.5 * draw$h[, t_idx])); U <- solve(A) %*% S
  sn <- attr(draw, "series_names"); if (!is.null(sn)) { colnames(U) <- sn; rownames(U) <- sn }
  list(A = A, S = S, U = U, B = B_t)
}

irf_at_time <- function(draw, t_idx, impulses, responses, H = 21) {
  sn <- attr(draw, "series_names"); p <- nrow(draw$h); plag <- attr(draw, "plag")
  mats <- assemble_mats_t(draw, t_idx); U <- mats$U; Phi <- companion(mats$B, p, plag); J <- cbind(diag(p), matrix(0, p, p*(plag-1)))
  map <- function(v) { if (is.null(v)) seq_len(p) else if (is.numeric(v)) v else match(v, sn) }
  imp_idx <- map(impulses); res_idx <- map(responses)
  out <- list()
  for (imp in imp_idx) {
    e <- rep(0, p); e[imp] <- 1; d0 <- U %*% e
    irfs <- matrix(NA_real_, H+1, p)
    for (h in 0:H) { Phih <- if (h == 0) diag(p*plag) else Phi %^% h; irfs[h+1, ] <- J %*% Phih %*% t(J) %*% d0 }
    df <- as.data.frame(irfs); if (!is.null(sn)) colnames(df) <- sn; df$h <- 0:H
    df <- tidyr::pivot_longer(df, cols = if (is.null(sn)) dplyr::everything() else dplyr::all_of(sn), names_to = "series", values_to = "resp")
    if (!is.null(res_idx)) { keep <- if (is.null(sn)) colnames(U)[res_idx] else sn[res_idx]; df <- df[df$series %in% keep, , drop = FALSE] }
    df$impulse <- if (is.null(sn)) as.character(imp) else sn[imp]; out[[length(out)+1L]] <- df
  }
  dplyr::bind_rows(out)
}

fevd_at_time <- function(draw, t_idx, H = 20, method = c("cholesky","generalized"), normalize = TRUE) {
  method <- match.arg(method); sn <- attr(draw, "series_names")
  p <- nrow(draw$h); plag <- attr(draw, "plag"); mats <- assemble_mats_t(draw, t_idx)
  U <- mats$U; Phi <- companion(mats$B, p, plag); J <- cbind(diag(p), matrix(0, p, p*(plag-1)))
  Sigma <- U %*% t(U); acc_num <- matrix(0, p, p); acc_den <- rep(0, p); out <- vector("list", H)
  for (h in 0:(H-1)) {
    Phih <- if (h == 0) diag(p*plag) else Phi %^% h; G <- J %*% Phih %*% t(J)
    if (method == "cholesky") { Theta <- G %*% U; inc_num <- Theta^2 } else { GS <- G %*% Sigma; inc_num <- sweep(GS^2, 2, diag(Sigma), "/") }
    acc_num <- acc_num + inc_num; S_h <- G %*% Sigma %*% t(G); acc_den <- acc_den + diag(S_h)
    den <- pmax(acc_den, .Machine$double.eps); fevd_h <- acc_num / matrix(den, nrow = p, ncol = p)
    if (normalize) { rs <- pmax(rowSums(fevd_h), .Machine$double.eps); fevd_h <- fevd_h / rs }
    df <- as.data.frame(fevd_h); colnames(df) <- if (!is.null(sn)) sn else paste0("shock", 1:p)
    df$response <- if (!is.null(sn)) sn else paste0("y", 1:p); df$h <- h + 1
    out[[h+1]] <- tidyr::pivot_longer(df, cols = dplyr::all_of(colnames(df)[1:p]), names_to = "shock", values_to = "share")
  }
  dplyr::bind_rows(out)
}

fevd_timepath <- function(medians, years, H = 20, method = "cholesky", normalize = TRUE, step = 1, responses = NULL, shocks = NULL) {
  p <- nrow(medians$h); T <- ncol(medians$h); plag <- attr(medians, "plag"); sn <- attr(medians, "series_names")
  out <- list()
  for (t in seq.int(1, T, by = max(1L, step))) {
    draw_t <- list(B = medians$B, a = medians$a, h = medians$h); attr(draw_t, "plag") <- plag; attr(draw_t, "series_names") <- sn
    f <- fevd_at_time(draw_t, t_idx = t, H = H, method = method, normalize = normalize)
    f <- f[f$h == H, , drop = FALSE]; f$year <- years[t]; out[[length(out)+1L]] <- f
  }
  d <- dplyr::bind_rows(out); if (!is.null(responses)) d <- d[d$response %in% responses, , drop = FALSE]; if (!is.null(shocks)) d <- d[d$shock %in% shocks, , drop = FALSE]; d
}

# ================= High-level runner =================

#' Fit Mixture-Innovation TVP-VAR from a data frame
#'
#' @param df Data frame with a date column and variables.
#' @param y_cols Character vector of columns to include (ordered).
#' @param date_col Name of the date column.
#' @param lags VAR lag order.
#' @param tau Initial training sample size (for KLS initialization).
#' @param nrep Number of MCMC draws to keep.
#' @param nburn Burn-in draws.
#' @param nthin Thinning interval.
#' @param seed RNG seed.
#' @param irf_dates Optional named vector/list of decimal years or Dates at which to compute IRFs & FEVDs.
#'                  If NULL, a few evenly-spaced in-sample dates are selected automatically.
#' @param impulses Impulse variable(s).
#' @param responses Response variable(s).
#' @param H IRF horizon.
#' @param freq Frequency ("auto","weekly","monthly","quarterly","annual","daily").
#' @param agg Aggregation within period ("last","first","mean","sum","median").
#' @param complete Fill missing periods.
#' @param week_start Start of week (1=Mon).
#' @param fevd_method "cholesky" or "generalized".
#' @param fevd_H Horizon for FEVD.
#' @param tv_fevd Whether to compute time-varying FEVDs across the sample (at horizon `fevd_H`).
#' @param tv_fevd_step Step when sampling time indices for TV FEVD (speed).
#' @return A list with medians, vol, irfs, fevd, fevd_tv, and years.
#' @export
mbtvpvar <- function(
    df, y_cols = c("Inflation","Unemployment","Interest"), date_col = NULL,
    lags = 2, tau = 40, nrep = 15000, nburn = 5000, nthin = 5, seed = 123,
    irf_dates = NULL,                      # <-- auto by default now
    impulses = y_cols[3], responses = y_cols, H = 21,
    freq = "auto", agg = "last", complete = TRUE, week_start = 1,
    fevd_method = "cholesky", fevd_H = H, tv_fevd = TRUE, tv_fevd_step = 1
) {
  D <- prepare_from_df(df, y_cols, date_col, freq, agg, complete, week_start)
  if (anyNA(D$Y)) stop("Missing values remain after aggregation. Please impute or change 'agg'.")
  fit <- mixtvpvar_fit(D$Y, D$yearlab, plag = lags, tau = tau, nrep = nrep, nburn = nburn, nthin = nthin, seed = seed)

  post <- fit$post
  med <- list(B = apply(post$B, c(1,2), stats::median, na.rm = TRUE),
              a = apply(post$a, c(1,2), stats::median, na.rm = TRUE),
              h = apply(post$h, c(1,2), stats::median, na.rm = TRUE))
  attr(med, "plag") <- fit$plag; attr(med, "series_names") <- y_cols; colnames(med$h) <- NULL

  vol_mat <- t(exp(0.5 * med$h)); colnames(vol_mat) <- y_cols
  vol <- cbind.data.frame(year = fit$keep_year, as.data.frame(vol_mat, check.names = FALSE)) |>
    tidyr::pivot_longer(cols = dplyr::all_of(y_cols), names_to = "series", values_to = "sd")

  # ---- Auto-select sensible snapshot dates if none provided ----
  if (is.null(irf_dates) || length(irf_dates) == 0L) {
    irf_dates <- .auto_irf_dates(fit$keep_year, D$freq, n = 4L)
  }
  # --------------------------------------------------------------

  idx_for_date <- function(yvec, y) {
    y_num <- if (inherits(y, c("Date","POSIXct","POSIXlt"))) lubridate::decimal_date(as.Date(y)) else as.numeric(y)
    which.min(abs(yvec - y_num))
  }

  irfs <- {
    if (length(irf_dates) == 0) tibble::tibble(h=integer(), series=character(), resp=double(), impulse=character(), date=character(), panel=character())
    else {
      irf_list <- vector("list", length(irf_dates)); k <- 0L
      for (nm in names(irf_dates)) {
        t0 <- idx_for_date(fit$keep_year, irf_dates[[nm]])
        draw_t <- list(B = med$B, a = med$a, h = med$h); attr(draw_t, "plag") <- fit$plag; attr(draw_t, "series_names") <- y_cols
        irf <- irf_at_time(draw_t, t_idx = t0, impulses = impulses, responses = responses, H = H)
        irf$date <- nm; irf$panel <- paste0(nm, " \u2022 shock=", irf$impulse); k <- k+1L; irf_list[[k]] <- irf
      }
      dplyr::bind_rows(irf_list)
    }
  }

  fevd <- {
    if (length(irf_dates) == 0) tibble::tibble(h=integer(), response=character(), shock=character(), share=double(), date=character(), panel=character())
    else {
      fevd_list <- vector("list", length(irf_dates)); k <- 0L
      for (nm in names(irf_dates)) {
        t0 <- idx_for_date(fit$keep_year, irf_dates[[nm]])
        draw_t <- list(B = med$B, a = med$a, h = med$h); attr(draw_t, "plag") <- fit$plag; attr(draw_t, "series_names") <- y_cols
        fevd_df <- fevd_at_time(draw_t, t_idx = t0, H = fevd_H, method = fevd_method)
        fevd_df$date <- nm; fevd_df$panel <- paste0(nm, " \u2022 FEVD"); k <- k+1L; fevd_list[[k]] <- fevd_df
      }
      dplyr::bind_rows(fevd_list)
    }
  }

  fevd_tv <- if (isTRUE(tv_fevd)) fevd_timepath(med, years = fit$keep_year, H = fevd_H, method = fevd_method, normalize = TRUE, step = tv_fevd_step) else NULL
  if (!is.null(fevd_tv)) attr(fevd_tv, "freq") <- D$freq   # carry frequency for plotting

  list(medians = med, vol = vol, irfs = irfs, fevd = fevd, fevd_tv = fevd_tv, years = fit$keep_year)
}

# ================= Plot helpers =================

#' Plot stochastic volatilities (std dev)
#' @param vol_df Output `vol` from `mbtvpvar()`
#' @export
plot_vol <- function(vol_df) {
  ggplot2::ggplot(vol_df, ggplot2::aes(year, sd)) + ggplot2::geom_line() + ggplot2::facet_wrap(~series, scales = "free_y", ncol = 1) +
    ggplot2::labs(x = "Year", y = "Std. dev.", title = "Estimated standard deviations of structural shocks (SV)") + ggplot2::theme_minimal()
}

#' Plot IRFs (grid)
#' @param irfs_df Output `irfs` from `mbtvpvar()`
#' @export
plot_irfs <- function(irfs_df) {
  ggplot2::ggplot(irfs_df, ggplot2::aes(h, resp)) + ggplot2::geom_line() + ggplot2::facet_grid(series ~ panel, scales = "free_y") +
    ggplot2::labs(x = "Horizon", y = "Response", title = "IRFs (rows = responses; columns = date \u00d7 impulse)") + ggplot2::theme_minimal()
}

#' Plot IRFs (one figure per response)
#' @param irfs_df Output `irfs` from `mbtvpvar()`
#' @param responses Optional character vector to filter responses
#' @param legend_position ggplot legend position
#' @return A named list of ggplot objects
#' @export
mbtvpvar_irf <- function(irfs_df, responses = NULL, legend_position = "top") {
  d <- irfs_df; if (is.null(d$panel)) d$panel <- paste0(d$date, " \u2022 shock=", d$impulse)
  if (!is.null(responses)) d <- d[d$series %in% responses, , drop = FALSE]
  splits <- split(d, d$series)
  plots <- lapply(names(splits), function(s) {
    ggplot2::ggplot(splits[[s]], ggplot2::aes(h, resp, color = panel, linetype = panel)) +
      ggplot2::geom_line(linewidth = 0.7) + ggplot2::labs(title = paste0("IRFs: response = ", s), x = "Horizon", y = "Response", color = NULL, linetype = NULL) +
      ggplot2::theme_minimal(base_size = 11) + ggplot2::theme(legend.position = legend_position)
  })
  names(plots) <- names(splits); plots
}

safe_name <- function(x) {
  # Windows-safe; deliberately no forward-slash in the class; avoids using "/"
  gsub("[\\:*?\"<>|]", "_", x)
}

#' Save IRF plots (one file per response)
#' @param plots Named list from `mbtvpvar_irf()`
#' @param dir Output directory
#' @param width,height,dpi ggsave args
#' @export
save_irfs_each <- function(plots, dir = "irf_plots", width = 6, height = 4, dpi = 300) {
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  for (nm in names(plots)) {
    fn <- file.path(dir, paste0("IRF_", safe_name(nm), ".png"))
    ggplot2::ggsave(filename = fn, plot = plots[[nm]], width = width, height = height, dpi = dpi)
  }
  invisible(dir)
}

#' Plot FEVD (stacked by horizon)
#' @param fevd_df Output `fevd` from `mbtvpvar()`
#' @param responses Optional filter responses
#' @param H show only this horizon (optional)
#' @export
plot_fevd <- function(fevd_df, responses = NULL, H = NULL) {
  d <- fevd_df; if (!is.null(responses)) d <- d[d$response %in% responses, , drop = FALSE]
  if (!is.null(H)) d <- d[d$h == H, , drop = FALSE]
  ggplot2::ggplot(d, ggplot2::aes(x = factor(h), y = share, fill = shock)) + ggplot2::geom_col() + ggplot2::facet_wrap(~response, ncol = 1) +
    ggplot2::labs(x = "Horizon", y = "Share", fill = "Shock", title = "FEVD") +
    ggplot2::scale_y_continuous(labels = scales::percent_format(accuracy = 1)) + ggplot2::theme_minimal()
}

#' Plot FEVD (one figure per response)
#' @param fevd_df Output `fevd` from `mbtvpvar()`
#' @param responses Optional character vector
#' @param H Optional horizon filter
#' @param legend_position Legend position
#' @return A named list of ggplot objects
#' @export
mbtvpvar_fevd <- function(fevd_df, responses = NULL, H = NULL, legend_position = "top") {
  d <- fevd_df; if (!is.null(responses)) d <- d[d$response %in% responses, , drop = FALSE]
  if (!is.null(H)) d <- d[d$h == H, , drop = FALSE]
  splits <- split(d, d$response)
  plots <- lapply(names(splits), function(s) {
    ggplot2::ggplot(splits[[s]], ggplot2::aes(x = factor(h), y = share, fill = shock)) + ggplot2::geom_col() +
      ggplot2::labs(title = paste0("FEVD: response = ", s), x = "Horizon", y = "Share", fill = "Shock") +
      ggplot2::scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
      ggplot2::theme_minimal(base_size = 11) + ggplot2::theme(legend.position = legend_position)
  })
  names(plots) <- names(splits); plots
}

#' Save FEVD plots (one file per response)
#' @param plots Named list from `mbtvpvar_fevd()`
#' @param dir Output directory
#' @param width,height,dpi ggsave args
#' @export
save_fevd_each <- function(plots, dir = "fevd_plots", width = 6, height = 4, dpi = 300) {
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  for (nm in names(plots)) {
    fn <- file.path(dir, paste0("FEVD_", safe_name(nm), ".png"))
    ggplot2::ggsave(filename = fn, plot = plots[[nm]], width = width, height = height, dpi = dpi)
  }
  invisible(dir)
}

#' Plot time-varying FEVD (per response)
#' @param fevd_tv_df Output `fevd_tv` from `mbtvpvar()`
#' @param responses Optional character vector
#' @param type "stack" (area) or "line"
#' @param legend_position Legend position
#' @return A named list of ggplot objects
#' @export
mbtvpvar_fevdtm <- function(fevd_tv_df, responses = NULL,
                            type = c("stack","line"),
                            legend_position = "top") {
  type <- match.arg(type)
  d <- fevd_tv_df
  if (!is.null(responses)) d <- d[d$response %in% responses, , drop = FALSE]

  # Convert decimal years to Date, then align to the start of the period
  freq <- attr(fevd_tv_df, "freq")
  d$time <- as.Date(lubridate::date_decimal(d$year))
  if (identical(freq, "weekly"))    d$time <- lubridate::floor_date(d$time, "week")
  if (identical(freq, "monthly"))   d$time <- lubridate::floor_date(d$time, "month")
  if (identical(freq, "quarterly")) d$time <- lubridate::floor_date(d$time, "quarter")
  if (identical(freq, "annual"))    d$time <- lubridate::floor_date(d$time, "year")

  splits <- split(d, d$response)
  plots <- lapply(names(splits), function(s) {
    dd <- splits[[s]]
    if (type == "stack") {
      ggplot2::ggplot(dd, ggplot2::aes(x = time, y = share, fill = shock)) +
        ggplot2::geom_area(alpha = 0.9) +
        ggplot2::labs(title = paste0("Time-varying FEVD (H=", max(dd$h), ") — response = ", s),
                      x = "Time", y = "Share", fill = "Shock") +
        ggplot2::scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
        ggplot2::theme_minimal(base_size = 11) +
        ggplot2::theme(legend.position = legend_position)
    } else {
      ggplot2::ggplot(dd, ggplot2::aes(x = time, y = share, color = shock, linetype = shock)) +
        ggplot2::geom_line(linewidth = 0.7) +
        ggplot2::labs(title = paste0("Time-varying FEVD (H=", max(dd$h), ") — response = ", s),
                      x = "Time", y = "Share", color = "Shock", linetype = "Shock") +
        ggplot2::scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
        ggplot2::theme_minimal(base_size = 11) +
        ggplot2::theme(legend.position = legend_position)
    }
  })
  names(plots) <- names(splits); plots
}


#' Save time-varying FEVD plots
#' @param plots Named list from `mbtvpvar_fevdtm()`
#' @param dir Output directory
#' @param width,height,dpi ggsave args
#' @export
save_fevd_tv_each <- function(plots, dir = "fevd_tv_plots", width = 7, height = 4, dpi = 300) {
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  for (nm in names(plots)) {
    fn <- file.path(dir, paste0("FEVD_TV_", safe_name(nm), ".png"))
    ggplot2::ggsave(filename = fn, plot = plots[[nm]], width = width, height = height, dpi = dpi)
  }
  invisible(dir)
}
