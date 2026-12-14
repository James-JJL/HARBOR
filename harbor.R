## ============================================================================
## HARBOR: Honest Adaptive Risk-Bounded Borrowing
## Open-source reference implementation for the simulations and the ACTG 175
## illustration. See README.md for the method, setup, usage and reproduction.
##
## Runs on R >= 4.0. Required: quadprog, MASS. Optional: speff2trial, ranger.
##
## REPRODUCTION MAP (all seeds fixed; replications are paired across conflict levels):
##   core <- run_conflict_sweep(nsim = 1000, seed = 2026)  -> Tables 2-5 (main); stored fits
##   run_z_sensitivity(core); run_objectives(core)        -> Tables S2, S3 (stored fits, no new data)
##   run_directional(core); run_misspecified_bound(core)  -> Tables S6, S7 (stored fits)
##   run_small_control_sim(nsim = 500)                    -> Table 6 (main), Tables S5, S8
##   run_overlap_sim(nsim = 300)                          -> Table 7 (main)
##   make_curve_table(seed = 2026)                        -> Table 8 (main)
##   run_dr_grid(nsim = 300); run_ml_check(nsim = 100)    -> Tables S1, S4
##   run_real_data(...); run_actg_compatible(); run_actg_margin()
##                                                        -> Tables 9-10 (main), S9-S10
##   Everything: make_all_outputs(run_sims = TRUE, run_extra = TRUE, run_ml = TRUE,
##                                run_real = TRUE, sim_n = 1000)
##
## OUTPUT FILES (directory tables/):
##   simulation_results.{csv,tex}  extended_results.{csv,tex}  metrics.{csv,tex}
##   testing.{csv,tex}  objectives.{csv,tex}  z_sensitivity.{csv,tex}  directional.{csv,tex}
##   misspecified_bound.{csv,tex}  small_control.{csv,tex}  covariance_perturbation.{csv,tex}
##   testing_by_n0.{csv,tex}  overlap_results.{csv,tex}  dr_grid.{csv,tex}  ml_check.{csv,tex}
##   sensitivity_curve.{csv,tex}  core_records.csv  core_fits.rds
##   guaranteed_sweep.csv  split_sweep.csv  length_sweep.csv   (continuity with version 1)
##   actg175_results.{tex,rds}  actg175_week96.{tex,rds}  actg_compatible.{csv,tex}
##   actg_margin.{csv,tex}  sessionInfo.txt
##   (.tex files contain tabular bodies only; main.tex and supp.tex supply the captions.)
##
## CHANGES FROM THE FIRST VERSION (see Supporting Information, Section S12):
##   * joint estimating-equation sandwich covariance for parametric working models
##     (the fixed-nuisance covariance is inconsistent under a misspecified outcome model);
##   * synchronized cross-fitting for the machine-learning route;
##   * HARBOR (z_b = 1), HARBOR_Budget (full-sample error budget) and HARBOR_Split
##     (control-only pilot; the only procedure carrying the adaptive guarantee) are distinct;
##   * control-MSE, effect-MSE and length objectives; asymmetric / one-sided sets;
##   * bias-aware one-sided superiority bound; trialist metrics (W_H, ESS, VR);
##   * commensurate, elastic test-then-pool and test-then-pool comparators; exact mixture
##     quantiles for the robust MAP and commensurate posteriors;
##   * type I error and power computed from the core replications by translation
##     equivariance (verified in self_test); tuning / objective / directional /
##     misspecified-bound studies reuse the stored fits instead of re-simulating;
##   * failures are logged per replication and never abort a run; no silent fallbacks.
## Approximate runtime of make_all_outputs() at the documented defaults: 1-1.5 hours
## (core ~40 min, small-control ~15 min, checks ~10 min, forests ~20 min, ACTG ~5 min).
## Sourcing this file runs nothing heavy.
## ============================================================================

## ---------- Package checks ---------------------------------------------------
.require_pkg <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop(sprintf("Package '%s' is required. install.packages('%s').", pkg, pkg), call. = FALSE)
}
.require_pkg("quadprog"); .require_pkg("MASS")
`%||%` <- function(a, b) if (is.null(a)) b else a

## ---------- Numerical utilities ----------------------------------------------
symmetrize <- function(A) { A <- as.matrix(A); (A + t(A)) / 2 }
safe_var <- function(x) { x <- as.numeric(x); if (length(x) <= 1L) return(0)
v <- stats::var(x); if (is.finite(v)) v else 0 }
default_formula <- function(response, p)
  stats::as.formula(paste(response, "~", paste0("X", seq_len(p), collapse = " + ")))
with_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had) old <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({ if (had) assign(".Random.seed", old, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      rm(".Random.seed", envir = .GlobalEnv) }, add = TRUE)
  set.seed(seed); force(expr)
}
make_folds <- function(n, V = 5) { V <- max(2L, min(as.integer(V), as.integer(n)))
sample(rep(seq_len(V), length.out = n)) }
check_pd <- function(S, tol = 1e-10) {
  S <- symmetrize(S); if (any(!is.finite(S))) stop("Nonfinite covariance.")
  ev <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
  if (min(ev) <= tol * max(ev)) stop("Covariance is not positive definite.")
  S
}

## ---------- Design matrices and regular parametric fits ----------------------
design_matrix <- function(formula, df) {
  Z <- stats::model.matrix(stats::delete.response(stats::terms(formula)), data = df)
  if (!("(Intercept)" %in% colnames(Z))) Z <- cbind("(Intercept)" = 1, Z)
  Z
}
prepare_basis <- function(Z) {
  Z <- as.matrix(Z); center <- colMeans(Z); scale <- apply(Z, 2, stats::sd)
  center[1] <- 0; scale[1] <- 1; scale[!is.finite(scale) | scale < 1e-12] <- 1
  ZZ <- sweep(sweep(Z, 2, center, "-"), 2, scale, "/")
  qq <- qr(ZZ, tol = 1e-9); keep <- sort(unique(c(1L, qq$pivot[seq_len(qq$rank)])))
  list(center = center, scale = scale, keep = keep, Z = ZZ[, keep, drop = FALSE],
       dropped = ncol(Z) - length(keep))
}
apply_basis <- function(fit, Z) {
  Z <- sweep(sweep(as.matrix(Z), 2, fit$center, "-"), 2, fit$scale, "/"); Z[, fit$keep, drop = FALSE]
}
fit_reg <- function(Z, Y) {
  b <- prepare_basis(Z)
  if (nrow(b$Z) <= ncol(b$Z) + 1L) stop("Insufficient residual degrees of freedom.")
  co <- stats::lm.fit(b$Z, Y)$coefficients
  if (any(!is.finite(co))) stop("Nonfinite regression coefficients.")
  b$coef <- as.numeric(co); b
}
fit_logit <- function(Z, S, clip = 0.01) {
  b <- prepare_basis(Z)
  fit <- suppressWarnings(stats::glm.fit(x = b$Z, y = S, family = stats::binomial(),
                                         control = stats::glm.control(maxit = 100)))
  if (any(!is.finite(fit$coefficients))) stop("Nonfinite sampling-score coefficients.")
  b$coef <- as.numeric(fit$coefficients); b$converged <- isTRUE(fit$converged)
  b$cap <- stats::qlogis(1 - clip); b
}
predict_reg <- function(fit, Z) as.numeric(apply_basis(fit, Z) %*% fit$coef)
## Winsorized linear predictor of the sampling score; the number of winsorized
## predictions is returned as a diagnostic (Supporting Information, Section S12).
predict_eta <- function(fit, Z) {
  eta <- as.numeric(apply_basis(fit, Z) %*% fit$coef)
  list(eta = pmin(pmax(eta, -fit$cap), fit$cap), n_clipped = sum(abs(eta) > fit$cap))
}

## ---------- Doubly robust base layer: joint parametric sandwich --------------
## Returns list(mu, Sigma, K, n, n0, n1, pi_t, route, diagnostics). mu is named
## (mu1, mu0c, mu0_1, ...). For a control-only sample (pilot) mu1 is NA and absent
## from Sigma. Sigma is the base-mean block of the joint estimating-equation
## sandwich of Supporting Information Section S4.3 (route (b) of Assumption 3).
## ---------- Doubly robust base layer: joint parametric sandwich --------------
fit_base <- function(Xc, A, Yc, hist_list = list(), pi_t = NULL,
                     outcome_formula = NULL, samp_formula = NULL, clip = 0.01,
                     crossfit = FALSE, V = 5, learner = "glm") {
  Xc <- as.matrix(Xc); A <- as.integer(A); Yc <- as.numeric(Yc)
  n <- nrow(Xc); p <- ncol(Xc); K <- length(hist_list)
  if (length(A) != n || length(Yc) != n) stop("Lengths of A and Yc must match nrow(Xc).", call. = FALSE)
  if (!all(A %in% c(0L, 1L)) || !any(A == 0L)) stop("A must be 0/1 with at least one control.", call. = FALSE)
  if (any(!is.finite(Xc)) || any(!is.finite(Yc))) stop("Nonfinite concurrent data.", call. = FALSE)
  has_treated <- any(A == 1L)
  if (is.null(pi_t)) pi_t <- mean(A)
  if (!has_treated) pi_t <- 0
  if (has_treated && (pi_t <= 0 || pi_t >= 1)) stop("pi_t must be in (0, 1).", call. = FALSE)
  colnames(Xc) <- paste0("X", seq_len(p)); Xc_df <- as.data.frame(Xc)
  outcome_formula <- outcome_formula %||% default_formula("Y", p)
  samp_formula    <- samp_formula    %||% default_formula("S", p)
  for (k in seq_len(K)) {
    hist_list[[k]]$X <- as.matrix(hist_list[[k]]$X); hist_list[[k]]$Y <- as.numeric(hist_list[[k]]$Y)
    if (ncol(hist_list[[k]]$X) != p || nrow(hist_list[[k]]$X) != length(hist_list[[k]]$Y))
      stop(sprintf("Dimensions of hist_list[[%d]] do not agree.", k), call. = FALSE)
    colnames(hist_list[[k]]$X) <- colnames(Xc)
  }
  if (crossfit) return(fit_base_cf(Xc_df, A, Yc, hist_list, pi_t, outcome_formula,
                                   samp_formula, clip, V, learner))
  
  it <- which(A == 1L); ic <- which(A == 0L); n1 <- length(it); n0 <- length(ic)
  Zc_raw <- design_matrix(outcome_formula, Xc_df); Qc_raw <- design_matrix(samp_formula, Xc_df)
  offsets <- cumsum(c(n, vapply(hist_list, function(h) length(h$Y), numeric(1))))
  N <- offsets[K + 1L]
  maxq <- 0L; allocate <- function(q) { ans <- maxq + seq_len(q); maxq <<- maxq + q; ans }
  dropped <- 0L; n_clipped <- 0L; converged <- TRUE; maxr <- 0
  
  g0 <- fit_reg(Zc_raw[ic, , drop = FALSE], Yc[ic]); Z0 <- apply_basis(g0, Zc_raw)
  gh0 <- as.numeric(Z0 %*% g0$coef); phi0 <- gh0 + (1 - A) / (1 - pi_t) * (Yc - gh0)
  dropped <- dropped + g0$dropped
  if (has_treated) {
    g1 <- fit_reg(Zc_raw[it, , drop = FALSE], Yc[it]); Z1 <- apply_basis(g1, Zc_raw)
    gh1 <- as.numeric(Z1 %*% g1$coef); phi1 <- gh1 + A / pi_t * (Yc - gh1)
    dropped <- dropped + g1$dropped; i_g1 <- allocate(ncol(Z1))
  }
  i_g0 <- allocate(ncol(Z0))
  hs <- vector("list", K)
  for (k in seq_len(K)) {
    h <- hist_list[[k]]; m <- length(h$Y); Xh_df <- as.data.frame(h$X)
    Zh_raw <- design_matrix(outcome_formula, Xh_df); Qh_raw <- design_matrix(samp_formula, Xh_df)
    fm <- fit_reg(Zh_raw, h$Y); Zhc <- apply_basis(fm, Zc_raw); Zhh <- apply_basis(fm, Zh_raw)
    mc <- as.numeric(Zhc %*% fm$coef); mh <- as.numeric(Zhh %*% fm$coef)
    fe <- fit_logit(rbind(Qc_raw, Qh_raw), c(rep(0, n), rep(1, m)), clip)
    Qcc <- apply_basis(fe, Qc_raw); Qhh <- apply_basis(fe, Qh_raw)
    pc <- predict_eta(fe, Qc_raw); ph <- predict_eta(fe, Qh_raw)
    ec <- stats::plogis(pc$eta); eh <- stats::plogis(ph$eta); odds <- exp(-ph$eta)
    n_clipped <- n_clipped + pc$n_clipped + ph$n_clipped; converged <- converged && fe$converged
    dropped <- dropped + fm$dropped + fe$dropped; maxr <- max(maxr, odds * m / n)
    aug <- odds * (h$Y - mh); psi <- mean(mc) + sum(aug) / n
    hs[[k]] <- list(m = m, Y = h$Y, mc = mc, mh = mh, Zc = Zhc, Zh = Zhh, Qc = Qcc, Qh = Qhh,
                    ec = ec, eh = eh, odds = odds, aug = aug, psi = psi,
                    rows = offsets[k] + seq_len(m), i_m = allocate(ncol(Zhh)), i_e = allocate(ncol(Qhh)))
  }
  nmean <- K + 1L + as.integer(has_treated); mean_idx <- maxq + seq_len(nmean); P <- maxq + nmean
  U <- matrix(0, N, P); J <- matrix(0, P, P)
  if (has_treated) {
    U[it, i_g1] <- Z1[it, , drop = FALSE] * (Yc[it] - gh1[it])
    J[i_g1, i_g1] <- crossprod(Z1[it, , drop = FALSE]) / n
  }
  U[ic, i_g0] <- Z0[ic, , drop = FALSE] * (Yc[ic] - gh0[ic]); J[i_g0, i_g0] <- crossprod(Z0[ic, , drop = FALSE]) / n
  mu <- c(mu1 = if (has_treated) mean(phi1) else NA_real_, mu0c = mean(phi0),
          if (K > 0L) stats::setNames(vapply(hs, function(h) h$psi, numeric(1)), paste0("mu0_", seq_len(K))))
  pos <- 0L
  if (has_treated) {
    pos <- pos + 1L; U[seq_len(n), mean_idx[pos]] <- phi1 - mu["mu1"]
    J[mean_idx[pos], i_g1] <- -colSums(Z1 * (1 - A / pi_t)) / n
  }
  pos <- pos + 1L; U[seq_len(n), mean_idx[pos]] <- phi0 - mu["mu0c"]
  J[mean_idx[pos], i_g0] <- -colSums(Z0 * (1 - (1 - A) / (1 - pi_t))) / n
  J[mean_idx, mean_idx] <- diag(nmean)
  for (k in seq_len(K)) {
    h <- hs[[k]]; rr <- h$rows; ip <- mean_idx[pos + k]; res <- h$Y - h$mh
    U[rr, h$i_m] <- h$Zh * res; J[h$i_m, h$i_m] <- crossprod(h$Zh) / n
    U[seq_len(n), h$i_e] <- h$Qc * (-h$ec); U[rr, h$i_e] <- h$Qh * (1 - h$eh)
    J[h$i_e, h$i_e] <- (crossprod(h$Qc, h$Qc * (h$ec * (1 - h$ec))) +
                          crossprod(h$Qh, h$Qh * (h$eh * (1 - h$eh)))) / n
    U[seq_len(n), ip] <- h$mc - h$psi; U[rr, ip] <- h$aug
    J[ip, h$i_m] <- -(colSums(h$Zc) - colSums(h$Zh * h$odds)) / n
    J[ip, h$i_e] <- colSums(h$Qh * (h$odds * res)) / n
  }
  groups <- c(if (has_treated) list(it), list(ic), lapply(hs, function(h) h$rows))
  meat <- matrix(0, P, P)
  for (rr in groups) {
    if (length(rr) < 2L) stop("A variance stratum has fewer than two observations.")
    meat <- meat + length(rr) * as.matrix(stats::cov(U[rr, , drop = FALSE])) / n^2
  }
  Ji <- tryCatch(solve(J), error = function(e) MASS::ginv(J))
  full <- symmetrize(Ji %*% meat %*% t(Ji))
  S <- full[mean_idx, mean_idx, drop = FALSE]
  nm <- c(if (has_treated) "mu1", "mu0c", if (K > 0L) paste0("mu0_", seq_len(K)))
  dimnames(S) <- list(nm, nm)
  list(mu = mu, Sigma = check_pd(S), K = K, n = n, n0 = n0, n1 = n1, pi_t = pi_t,
       n_controls_total = n0 + sum(vapply(hs, function(h) h$m, numeric(1))),
       route = "joint_parametric_sandwich",
       diagnostics = list(dropped_columns = dropped, n_clipped = n_clipped, converged = converged,
                          max_density_ratio = maxr, max_equation_residual = max(abs(colSums(U) / n)),
                          var_y0 = safe_var(Yc[ic])))
}

## ---------- Synchronized cross-fitting (glm or ranger; route (a)) ------------
fit_base_cf <- function(Xc_df, A, Yc, hist_list, pi_t, outcome_formula, samp_formula, clip, V, learner) {
  learner <- match.arg(learner, c("glm", "ranger")); if (learner == "ranger") .require_pkg("ranger")
  n <- nrow(Xc_df); K <- length(hist_list); has_treated <- any(A == 1L)
  it <- which(A == 1L); ic <- which(A == 0L)
  fc <- integer(n); for (a in 0:1) { ii <- which(A == a); if (length(ii)) fc[ii] <- make_folds(length(ii), V) }
  fh <- lapply(hist_list, function(h) make_folds(length(h$Y), V))
  regfit <- function(X, y) if (learner == "glm") fit_reg(design_matrix(outcome_formula, as.data.frame(X)), y) else
    ranger::ranger(x = as.data.frame(X), y = y, num.trees = 200, min.node.size = 5, num.threads = 1)
  regpred <- function(f, X) if (learner == "glm") predict_reg(f, design_matrix(outcome_formula, as.data.frame(X))) else
    as.numeric(stats::predict(f, data = as.data.frame(X))$predictions)
  binfit <- function(X, S) if (learner == "glm") fit_logit(design_matrix(samp_formula, as.data.frame(X)), S, clip) else
    ranger::ranger(x = as.data.frame(X), y = factor(S, levels = 0:1), probability = TRUE,
                   num.trees = 200, min.node.size = 10, num.threads = 1)
  binpred <- function(f, X) {
    if (learner == "glm") return(stats::plogis(predict_eta(f, design_matrix(samp_formula, as.data.frame(X)))$eta))
    pp <- stats::predict(f, data = as.data.frame(X))$predictions
    pmin(pmax(as.numeric(pp[, "1"]), clip), 1 - clip)
  }
  g1 <- g0 <- numeric(n); mc <- matrix(0, n, K)
  aug <- lapply(hist_list, function(h) numeric(length(h$Y))); maxr <- 0
  for (v in seq_len(V)) {
    cv <- which(fc == v); ct <- which(fc != v)
    for (a in 0:1) {
      tr <- ct[A[ct] == a]; if (!length(tr)) next
      pp <- regpred(regfit(Xc_df[tr, , drop = FALSE], Yc[tr]), Xc_df[cv, , drop = FALSE])
      if (a == 1) g1[cv] <- pp else g0[cv] <- pp
    }
    for (k in seq_len(K)) {
      h <- hist_list[[k]]; hv <- which(fh[[k]] == v); ht <- which(fh[[k]] != v)
      fm <- regfit(h$X[ht, , drop = FALSE], h$Y[ht])
      mc[cv, k] <- regpred(fm, Xc_df[cv, , drop = FALSE]); mh <- regpred(fm, h$X[hv, , drop = FALSE])
      fe <- binfit(rbind(as.matrix(Xc_df[ct, , drop = FALSE]), h$X[ht, , drop = FALSE]),
                   c(rep(0, length(ct)), rep(1, length(ht))))
      eh <- binpred(fe, h$X[hv, , drop = FALSE])
      rh <- (length(ht) / length(ct)) * (1 - eh) / eh; maxr <- max(maxr, rh)
      aug[[k]][hv] <- rh * (h$Y[hv] - mh)
    }
  }
  p0 <- g0 + (1 - A) / (1 - pi_t) * (Yc - g0)
  nm <- c(if (has_treated) "mu1", "mu0c", if (K > 0L) paste0("mu0_", seq_len(K)))
  Uc <- cbind(if (has_treated) g1 + A / pi_t * (Yc - g1), p0, if (K > 0L) mc)
  mu <- c(mu1 = if (has_treated) mean(Uc[, 1]) else NA_real_, mu0c = mean(p0),
          if (K > 0L) stats::setNames(colMeans(mc) + vapply(aug, mean, numeric(1)), paste0("mu0_", seq_len(K))))
  S <- matrix(0, length(nm), length(nm))
  for (ii in c(if (has_treated) list(it), list(ic))) {
    if (length(ii) >= 2L) S <- S + length(ii) * as.matrix(stats::cov(Uc[ii, , drop = FALSE])) / n^2
  }
  for (k in seq_len(K)) {
    j <- k + as.integer(has_treated) + 1L
    S[j, j] <- S[j, j] + safe_var(aug[[k]]) / length(aug[[k]])
  }
  dimnames(S) <- list(nm, nm)
  list(mu = mu, Sigma = check_pd(S), K = K, n = n, n0 = length(ic), n1 = length(it), pi_t = pi_t,
       n_controls_total = length(ic) + sum(vapply(hist_list, function(h) length(h$Y), numeric(1))),
       route = paste0("cross_fitted_", learner),
       diagnostics = list(max_density_ratio = maxr, var_y0 = safe_var(Yc[ic])))
}
## ---------- Bias-aware fixed-length critical value ---------------------------
cv_ak <- function(t, alpha = 0.05) { t <- max(as.numeric(t), 0); sqrt(stats::qchisq(1 - alpha, df = 1, ncp = t^2)) }

## ---------- Weights: control-MSE / effect-MSE QP and convex length program ---
harbor_weights <- function(Sigma0, Cvec, nonneg = TRUE, ridge = 1e-8, qvec = NULL) {
  Sigma0 <- symmetrize(Sigma0); K1 <- nrow(Sigma0)
  if (K1 == 1L) return(stats::setNames(1, rownames(Sigma0) %||% "mu0c"))
  Cvec <- as.numeric(Cvec)
  if (length(Cvec) != K1 - 1L || any(!is.finite(Cvec)) || any(Cvec < 0)) stop("Invalid bound vector.", call. = FALSE)
  M <- symmetrize(Sigma0 + tcrossprod(c(0, Cvec))); q <- if (is.null(qvec)) rep(0, K1) else as.numeric(qvec)
  Amat <- if (nonneg) cbind(rep(1, K1), diag(K1)) else matrix(1, K1, 1)
  bvec <- if (nonneg) c(1, rep(0, K1)) else 1
  sol <- quadprog::solve.QP(Dmat = 2 * M + diag(ridge, K1), dvec = 2 * q, Amat = Amat, bvec = bvec, meq = 1)$solution
  if (nonneg) { if (min(sol) < -1e-7) stop("QP returned infeasible weights."); sol <- pmax(sol, 0) }
  w <- sol / sum(sol); names(w) <- rownames(Sigma0); w
}
harbor_halfwidth <- function(SigF, w, Cvec, alpha = 0.05) {
  ell <- c(1, -as.numeric(w)); s <- sqrt(max(as.numeric(t(ell) %*% SigF %*% ell), 1e-14))
  s * cv_ak(sum(as.numeric(w)[-1] * Cvec) / s, alpha)
}
## Analytic gradient of the half-length: cv'(t) = tanh{t cv(t)} (Lemma S1).
length_gradient <- function(SigF, w, Cvec, alpha) {
  ell <- c(1, -w); s <- sqrt(as.numeric(t(ell) %*% SigF %*% ell)); cc <- c(0, Cvec)
  t <- sum(cc * w) / s; cv <- cv_ak(t, alpha); cp <- tanh(t * cv)
  ds <- -as.numeric(SigF[-1, , drop = FALSE] %*% ell) / s
  cp * cc + (cv - t * cp) * ds
}
## Strictly convex length program on the simplex: barrier method from two interior
## starts, Frank-Wolfe polishing with a duality gap, exact comparison with the
## concurrent-only vector and the control-MSE solution (Proposition S4).
harbor_weights_length <- function(SigF, Cvec, alpha = 0.05, tol = 1e-7, maxit = 100L) {
  SigF <- symmetrize(SigF); K1 <- nrow(SigF) - 1L; K <- K1 - 1L
  if (K < 1L) return(list(w = stats::setNames(1, rownames(SigF)[2]), gap = 0))
  f <- function(w) harbor_halfwidth(SigF, w, Cvec, alpha)
  e0 <- c(1, rep(0, K)); wm <- as.numeric(harbor_weights(SigF[-1, -1, drop = FALSE], Cvec))
  cand <- list(e0, wm)
  if (K == 1L) {
    o <- stats::optimize(function(x) f(c(1 - x, x)), c(0, 1), tol = 1e-10)
    cand <- c(cand, list(c(1 - o$minimum, o$minimum)))
  } else {
    fs <- function(x) f(c(1 - sum(x), x))
    gs <- function(x) { g <- length_gradient(SigF, c(1 - sum(x), x), Cvec, alpha); g[-1] - g[1] }
    for (x0 in list(rep(1 / (2 * K), K), 0.9 * pmax(wm[-1], 1e-4))) {
      o <- tryCatch(stats::constrOptim(x0, fs, gs, ui = rbind(diag(K), -rep(1, K)), ci = c(rep(0, K), -1),
                                       mu = 1e-6, control = list(reltol = 1e-12, maxit = 500)),
                    error = function(e) NULL)
      if (!is.null(o)) { w <- pmax(c(1 - sum(o$par), o$par), 0); cand <- c(cand, list(w / sum(w))) }
    }
  }
  w <- cand[[which.min(vapply(cand, f, numeric(1)))]]
  for (it in seq_len(maxit)) {
    g <- length_gradient(SigF, w, Cvec, alpha); j <- which.min(g); gap <- sum(g * w) - g[j]
    if (gap <= tol * max(1, f(w))) break
    d <- as.numeric(seq_len(K1) == j) - w
    a <- stats::optimize(function(a) f(w + a * d), c(0, 1), tol = 1e-10)$minimum
    if (f(w + a * d) < f(w)) w <- w + a * d else break
  }
  allc <- c(cand, list(w)); w <- allc[[which.min(vapply(allc, f, numeric(1)))]]
  g <- length_gradient(SigF, w, Cvec, alpha)
  list(w = stats::setNames(w, rownames(SigF)[-1]), gap = max(0, sum(g * w) - min(g)))
}

## ---------- HARBOR building blocks -------------------------------------------
ctrl_names <- function(K) c("mu0c", if (K > 0L) paste0("mu0_", seq_len(K)))
conflict_stats <- function(base, SB = base$Sigma) {
  K <- base$K; idx0 <- ctrl_names(K); Q <- SB[idx0, idx0, drop = FALSE]; mu0v <- as.numeric(base$mu[idx0])
  vb <- diag(Q)[-1] + Q[1, 1] - 2 * Q[1, -1]
  list(bhat = mu0v[-1] - mu0v[1], seb = sqrt(pmax(vb, 1e-14)))
}
## Data-driven sets: symmetric |b| + z se, or one-sided [min(0, b - z se), 0] / [0, max(0, b + z se)].
harbor_bounds <- function(base, SB, z, one_sided = FALSE, direction = "nonpositive") {
  cs <- conflict_stats(base, SB); K <- base$K
  if (!one_sided) { C <- abs(cs$bhat) + z * cs$seb; L <- -C; U <- C }
  else if (direction == "nonpositive") { L <- pmin(0, cs$bhat - z * cs$seb); U <- rep(0, K) }
  else { L <- rep(0, K); U <- pmax(0, cs$bhat + z * cs$seb) }
  list(L = L, U = U, bhat = cs$bhat, seb = cs$seb, z = z)
}
harbor_solve <- function(SW, radius, objective = "mse", alpha_ci = 0.05, nonneg = TRUE) {
  idx0 <- setdiff(rownames(SW), "mu1"); Q <- SW[idx0, idx0, drop = FALSE]
  if (objective == "mse") return(list(w = harbor_weights(Q, radius, nonneg), gap = NA_real_))
  if (!("mu1" %in% rownames(SW))) stop("Effect and length objectives need the treated coordinate.")
  if (objective == "effect") return(list(w = harbor_weights(Q, radius, nonneg, qvec = SW[idx0, "mu1"]), gap = NA_real_))
  harbor_weights_length(SW[c("mu1", idx0), c("mu1", idx0)], radius, alpha_ci)
}
## Interval for a fixed weight vector and a fixed set [L, U] (recentered by the
## midpoints), with the trialist metrics of Section 3.9 of the main paper.
harbor_interval <- function(base, w, L, U, alpha_ci = 0.05, SI = base$Sigma, t_df = NULL) {
  K <- base$K; idx0 <- ctrl_names(K); fidx <- c("mu1", idx0); w <- as.numeric(w)
  mid <- (L + U) / 2; rad <- (U - L) / 2
  mu0v <- as.numeric(base$mu[idx0]) - c(0, mid)
  Delta <- as.numeric(base$mu["mu1"] - sum(w * mu0v))
  SF <- SI[fidx, fidx, drop = FALSE]; ell <- c(1, -w); v <- as.numeric(t(ell) %*% SF %*% ell)
  if (!is.finite(v) || v <= 0) stop("Nonpositive effect variance.")
  se <- sqrt(v); Bbar <- sum(w[-1] * rad); cv <- cv_ak(Bbar / se, alpha_ci)
  if (!is.null(t_df)) cv <- cv * stats::qt(1 - alpha_ci / 2, t_df) / stats::qnorm(1 - alpha_ci / 2)
  Q <- SI[idx0, idx0, drop = FALSE]; vc <- Q[1, 1]; vw <- as.numeric(t(w) %*% Q %*% w)
  e0 <- c(1, rep(0, K)); vref <- as.numeric(t(c(1, -e0)) %*% SF %*% c(1, -e0))
  list(Delta = Delta, se = se, Bbar = Bbar, cv = cv, lo = Delta - cv * se, hi = Delta + cv * se,
       w = stats::setNames(w, idx0), L = L, U = U, midpoint = mid, radius = rad, Cvec = rad, alpha_ci = alpha_ci,
       W_H = sum(w[-1]), ESS_var = base$n0 * (vc / vw - 1), ESS_risk = base$n0 * (vc / (vw + Bbar^2) - 1),
       VR_work = 1 - v / vref, ref_len_matched = 2 * stats::qnorm(1 - alpha_ci / 2) * sqrt(vref), n0 = base$n0)
}
concurrent_result <- function(base, alpha = 0.05, alpha_test = 0.025, SI = base$Sigma, t_df = NULL) {
  K <- base$K; H <- harbor_interval(base, c(1, rep(0, K)), rep(0, K), rep(0, K), alpha, SI, t_df)
  H$lower_test <- H$Delta - stats::qnorm(1 - alpha_test) * H$se; H$objective <- "none"; H$gap <- NA_real_
  H$bhat <- rep(NA_real_, K); H$seb <- rep(NA_real_, K); H$z <- NA_real_; H
}

## ---------- HARBOR estimator (full sample) -----------------------------------
## Fixed sets: Cvec (symmetric) or Lvec/Uvec (asymmetric). Otherwise data driven:
##   guaranteed = FALSE -> operating-characteristic bound |b| + z se and level 1 - alpha (HARBOR);
##   guaranteed = TRUE  -> error-budget bound z_{1-alpha_b/(2K)} and level 1 - alpha_c (HARBOR_Budget).
##   Both are full-sample procedures evaluated by operating characteristics; the
##   adaptive guarantee belongs to harbor_split().
## objective: "mse" (control MSE, default), "effect" (treatment-effect MSE), "length".
## SB, SW, SI: covariances used for bounds, weights and the interval (perturbation studies).
## lower_test: bias-aware one-sided superiority bound at level alpha_test (Section 3.10).
harbor <- function(base, Cvec = NULL, Lvec = NULL, Uvec = NULL, z = 1.0, alpha = 0.05,
                   guaranteed = FALSE, alpha_bound = NULL, alpha_ci = NULL, nonneg = TRUE,
                   objective = c("mse", "effect", "length"), t_df = NULL, alpha_test = 0.025,
                   one_sided = FALSE, direction = "nonpositive", SB = NULL, SW = NULL, SI = NULL) {
  objective <- match.arg(objective); K <- base$K
  SB <- SB %||% base$Sigma; SW <- SW %||% base$Sigma; SI <- SI %||% base$Sigma
  if (K == 0L) return(concurrent_result(base, alpha, alpha_test, SI, t_df))
  fixed <- !is.null(Cvec) || !is.null(Lvec)
  if (fixed) {
    if (!is.null(Cvec)) { Lvec <- -as.numeric(Cvec); Uvec <- as.numeric(Cvec) }
    if (length(Lvec) != K || length(Uvec) != K || any(Lvec > Uvec)) stop("Invalid conflict set.")
    alpha_ci <- alpha_ci %||% alpha; cs <- conflict_stats(base, SB)
    bd <- list(L = Lvec, U = Uvec, bhat = cs$bhat, seb = cs$seb, z = NA_real_); bdT <- bd; acT <- alpha_test
  } else {
    den <- if (one_sided) K else 2 * K
    if (guaranteed) {
      alpha_bound <- alpha_bound %||% (alpha / 2); alpha_ci <- alpha_ci %||% (alpha - alpha_bound)
      z <- stats::qnorm(1 - alpha_bound / den)
      abt <- alpha_test / 2; acT <- alpha_test - abt; zT <- stats::qnorm(1 - abt / den)
    } else { alpha_ci <- alpha_ci %||% alpha; acT <- alpha_test; zT <- z }
    bd <- harbor_bounds(base, SB, z, one_sided, direction); bdT <- harbor_bounds(base, SB, zT, one_sided, direction)
  }
  sw <- harbor_solve(SW, (bd$U - bd$L) / 2, objective, alpha_ci, nonneg)
  res <- harbor_interval(base, sw$w, bd$L, bd$U, alpha_ci, SI, t_df)
  swT <- if (fixed) sw else harbor_solve(SW, (bdT$U - bdT$L) / 2, objective, alpha_ci, nonneg)
  rT <- harbor_interval(base, swT$w, bdT$L, bdT$U, alpha_ci, SI)
  res$lower_test <- rT$Delta - rT$Bbar - stats::qnorm(1 - acT) * rT$se
  res$bhat <- bd$bhat; res$seb <- bd$seb; res$z <- bd$z; res$objective <- objective
  res$guaranteed <- guaranteed; res$gap <- sw$gap; res
}

## ---------- Sensitivity curve and breakdown ----------------------------------
harbor_curve <- function(base, Cgrid = seq(0, 4, 0.25), alpha = 0.05, true_b = NULL) {
  out <- do.call(rbind, lapply(Cgrid, function(C) {
    r <- harbor(base, Cvec = rep(C, base$K), alpha = alpha)
    data.frame(C = C, Estimate = r$Delta, Lower = r$lo, Upper = r$hi, HalfWidth = r$cv * r$se,
               BoxContainsTruth = if (is.null(true_b)) NA else all(abs(true_b) <= C))
  }))
  rownames(out) <- NULL; out
}
breakdown_conflict <- function(base, target = 0, Cgrid = seq(0, 10, 0.05), alpha = 0.05) {
  for (C in Cgrid) { r <- harbor(base, Cvec = rep(C, base$K), alpha = alpha)
  if (r$lo <= target && target <= r$hi) return(C) }
  NA_real_
}

## ---------- Control-only pilot / inference split (Theorem 4) -----------------
## The pilot takes every round(1/pilot_frac)-th concurrent control and source
## observation by index; the inference sample keeps ALL treated patients.
pilot_index <- function(n, frac) { m <- max(2L, round(1 / frac)); (seq_len(n) - 1L) %% m == 0L }
split_controls <- function(dat, pilot_frac = 1 / 3) {
  A <- as.integer(dat$A); ic <- which(A == 0L); it <- which(A == 1L)
  take <- pilot_index(length(ic), pilot_frac); ic_p <- ic[take]; ic_i <- ic[!take]
  h1 <- h2 <- vector("list", length(dat$hist_list))
  for (k in seq_along(dat$hist_list)) {
    h <- dat$hist_list[[k]]; tk <- pilot_index(length(h$Y), pilot_frac)
    h1[[k]] <- list(X = h$X[tk, , drop = FALSE], Y = h$Y[tk]); h2[[k]] <- list(X = h$X[!tk, , drop = FALSE], Y = h$Y[!tk])
  }
  ii <- c(it, ic_i)
  list(pilot = list(Xc = dat$Xc[ic_p, , drop = FALSE], A = rep(0L, length(ic_p)), Yc = dat$Yc[ic_p],
                    hist_list = h1, pi_t = 0),
       inference = list(Xc = dat$Xc[ii, , drop = FALSE], A = A[ii], Yc = dat$Yc[ii], hist_list = h2,
                        pi_t = length(it) / length(ii), true_tau = dat$true_tau))
}
fit_split <- function(dat, pilot_frac = 1 / 3, outcome_formula = NULL, samp_formula = NULL,
                      crossfit = FALSE, V = 5, learner = "glm") {
  ds <- split_controls(dat, pilot_frac)
  fb <- function(d) fit_base(d$Xc, d$A, d$Yc, d$hist_list, pi_t = d$pi_t, outcome_formula = outcome_formula,
                             samp_formula = samp_formula, crossfit = crossfit, V = V, learner = learner)
  list(b1 = fb(ds$pilot), b2 = fb(ds$inference), pilot_frac = pilot_frac)
}
## Planning covariance for pilot weight selection (pilot-measurable; efficiency only).
planning_covariance <- function(SW, bp, bi) {
  idx0 <- ctrl_names(bp$K); nm <- c("mu1", idx0)
  M <- matrix(0, length(nm), length(nm), dimnames = list(nm, nm))
  M[idx0, idx0] <- SW[idx0, idx0] * (bp$n_controls_total / bi$n_controls_total)
  M["mu1", "mu1"] <- bp$diagnostics$var_y0 / bi$n1
  M
}
## Guaranteed adaptive procedure (HARBOR_Split): bounds and weights on the control-only
## pilot, estimator, covariance and interval on the independent inference sample.
harbor_split <- function(dat, alpha = 0.05, alpha_bound = alpha / 2, alpha_ci = alpha - alpha_bound,
                         objective = "mse", pilot_frac = 1 / 3, alpha_test = 0.025,
                         outcome_formula = NULL, samp_formula = NULL, crossfit = FALSE, V = 5, learner = "glm",
                         parts = NULL, one_sided = FALSE, direction = "nonpositive", SB = NULL, SW = NULL, SI = NULL) {
  parts <- parts %||% fit_split(dat, pilot_frac, outcome_formula, samp_formula, crossfit, V, learner)
  bp <- parts$b1; bi <- parts$b2; K <- bp$K
  SB <- SB %||% bp$Sigma; SW <- SW %||% bp$Sigma; SI <- SI %||% bi$Sigma
  den <- if (one_sided) K else 2 * K
  bd <- harbor_bounds(bp, SB, stats::qnorm(1 - alpha_bound / den), one_sided, direction)
  SWt <- planning_covariance(SW, bp, bi)
  sw <- harbor_solve(SWt, (bd$U - bd$L) / 2, objective, alpha_ci)
  res <- harbor_interval(bi, sw$w, bd$L, bd$U, alpha_ci, SI)
  abt <- alpha_test / 2; acT <- alpha_test - abt
  bdT <- harbor_bounds(bp, SB, stats::qnorm(1 - abt / den), one_sided, direction)
  swT <- harbor_solve(SWt, (bdT$U - bdT$L) / 2, objective, alpha_ci)
  rT <- harbor_interval(bi, swT$w, bdT$L, bdT$U, alpha_ci, SI)
  res$lower_test <- rT$Delta - rT$Bbar - stats::qnorm(1 - acT) * rT$se
  res$bhat <- bd$bhat; res$seb <- bd$seb; res$z <- bd$z; res$objective <- objective
  res$guaranteed <- TRUE; res$gap <- sw$gap; res$pilot_frac <- parts$pilot_frac; res
}

## ---------- Comparators (Supporting Information, Section S12) ----------------
normal_mixture_quantile <- function(p, weights, means, sds) {
  ff <- function(x) sum(weights * stats::pnorm((x - means) / sds)) - p
  lo <- min(means - 12 * sds); hi <- max(means + 12 * sds)
  while (ff(lo) > 0) lo <- lo - max(1, hi - lo); while (ff(hi) < 0) hi <- hi + max(1, hi - lo)
  stats::uniroot(ff, c(lo, hi), tol = 1e-9)$root
}
mixture_summary <- function(pw, md, sd, alpha, alpha_test) {
  est <- sum(pw * md); pv <- sum(pw * (sd^2 + md^2)) - est^2
  list(Delta = est, se = sqrt(max(pv, 0)),
       lo = normal_mixture_quantile(alpha / 2, pw, md, sd), hi = normal_mixture_quantile(1 - alpha / 2, pw, md, sd),
       lower_test = normal_mixture_quantile(alpha_test, pw, md, sd))
}
dl_pool <- function(est, v) {
  est <- as.numeric(est); v <- pmax(as.numeric(v), 1e-12); k <- length(est)
  if (k == 1L) return(list(mean = est, var = v, tau2 = 0))
  w <- 1 / v; mf <- sum(w * est) / sum(w); Q <- sum(w * (est - mf)^2); c1 <- sum(w) - sum(w^2) / sum(w)
  tau2 <- if (c1 > 0) max(0, (Q - (k - 1)) / c1) else 0; ws <- 1 / (v + tau2)
  list(mean = sum(ws * est) / sum(ws), var = 1 / sum(ws), tau2 = tau2)
}
## Robust MAP: analytic two-component normal-mixture approximation (declared as such),
## now summarized by exact equal-tail mixture quantiles.
robust_map_normal <- function(base, w_rob = 0.5, vague_mult = 100, alpha = 0.05, alpha_test = 0.025) {
  K <- base$K; mu <- base$mu; Sig <- base$Sigma
  mu1 <- as.numeric(mu["mu1"]); v1 <- Sig["mu1", "mu1"]; muc <- as.numeric(mu["mu0c"]); vc <- Sig["mu0c", "mu0c"]
  psi <- as.numeric(mu[paste0("mu0_", seq_len(K))]); vk <- diag(Sig)[paste0("mu0_", seq_len(K))]
  dl <- dl_pool(psi, vk); pri_m <- rep(dl$mean, 2); pri_s2 <- c(dl$var + dl$tau2, vague_mult * vc)
  post_s2 <- 1 / (1 / pri_s2 + 1 / vc); post_m <- post_s2 * (pri_m / pri_s2 + muc / vc)
  lw <- log(c(w_rob, 1 - w_rob)) + stats::dnorm(muc, pri_m, sqrt(pri_s2 + vc), log = TRUE)
  pw <- exp(lw - max(lw)); pw <- pw / sum(pw)
  mixture_summary(pw, mu1 - post_m, sqrt(v1 + post_s2), alpha, alpha_test)
}
mac_normal <- function(base, alpha = 0.05, alpha_test = 0.025) {
  K <- base$K; idx <- ctrl_names(K); dl <- dl_pool(base$mu[idx], diag(base$Sigma)[idx])
  D <- as.numeric(base$mu["mu1"]) - dl$mean; s <- sqrt(base$Sigma["mu1", "mu1"] + dl$var)
  list(Delta = D, se = s, lo = D - stats::qnorm(1 - alpha / 2) * s, hi = D + stats::qnorm(1 - alpha / 2) * s,
       lower_test = D - stats::qnorm(1 - alpha_test) * s)
}
ebal_weights <- function(Xh, target_mean, ridge = 1e-6, maxit = 1000) {
  Z <- sweep(as.matrix(Xh), 2, as.numeric(target_mean), "-"); s <- apply(Z, 2, stats::sd)
  s[!is.finite(s) | s < 1e-8] <- 1; Zs <- sweep(Z, 2, s, "/")
  obj <- function(l) { a <- -as.numeric(Zs %*% l); m <- max(a); log(mean(exp(a - m))) + m + 0.5 * ridge * sum(l^2) }
  gr <- function(l) { a <- -as.numeric(Zs %*% l); w <- exp(a - max(a)); w <- w / sum(w)
  -as.numeric(colSums(w * Zs)) + ridge * l }
  opt <- tryCatch(stats::optim(rep(0, ncol(Zs)), obj, gr, method = "BFGS", control = list(maxit = maxit)),
                  error = function(e) NULL)
  if (is.null(opt) || opt$convergence > 1) return(rep(1 / nrow(Zs), nrow(Zs)))
  a <- -as.numeric(Zs %*% opt$par); w <- exp(a - max(a)); w / sum(w)
}
ebal_source <- function(Xc_target, Xh, Yh) {
  w <- ebal_weights(Xh, colMeans(as.matrix(Xc_target))); psi <- sum(w * Yh)
  c(psi = psi, var = sum(w^2 * (Yh - psi)^2))
}
## Commensurate: source-specific Gaussian-summary spike-and-slab model with exact
## mixture quantiles; default scales 0.05 and 1 times the fitted concurrent-control
## outcome standard deviation.
commensurate_normal <- function(base, scales = NULL, prior_compatible = 0.5, alpha = 0.05, alpha_test = 0.025) {
  K <- base$K; z <- as.numeric(base$mu); Sig <- base$Sigma
  sd0 <- sqrt(base$n0 * Sig["mu0c", "mu0c"]); scales <- scales %||% (c(0.05, 1) * sd0)
  D <- matrix(0, K + 2L, 2L); D[1, 1] <- 1; D[-1, 2] <- 1
  states <- as.matrix(expand.grid(rep(list(0:1), K))); J <- nrow(states); lp <- md <- vd <- numeric(J)
  for (j in seq_len(J)) {
    tau <- scales[states[j, ] + 1L]; V <- Sig + diag(c(0, 0, tau^2)); Vi <- solve(V)
    P <- crossprod(D, Vi %*% D); G <- solve(P); m <- as.numeric(G %*% crossprod(D, Vi %*% z)); rr <- z - as.numeric(D %*% m)
    lp[j] <- sum(ifelse(states[j, ] == 0, log(prior_compatible), log(1 - prior_compatible))) -
      0.5 * as.numeric(determinant(V, TRUE)$modulus) - 0.5 * as.numeric(determinant(P, TRUE)$modulus) -
      0.5 * as.numeric(crossprod(rr, Vi %*% rr))
    md[j] <- m[1] - m[2]; vd[j] <- G[1, 1] + G[2, 2] - 2 * G[1, 2]
  }
  pw <- exp(lp - max(lp)); pw <- pw / sum(pw)
  out <- mixture_summary(pw, md, sqrt(vd), alpha, alpha_test)
  out$compatible_probability <- colSums((states == 0) * pw); out$scales <- scales; out
}
## Elastic test-then-pool: control-only adaptation of Yang et al. (2023) with an MSE-
## selected threshold and a Berger-Boos elastic interval over a conflict confidence set.
.harbor_env <- new.env()
cached_draws <- function(R, d) {
  key <- paste(R, d)
  if (is.null(.harbor_env[[key]])) .harbor_env[[key]] <- with_seed(20260101L, matrix(stats::rnorm(R * d), R, d))
  .harbor_env[[key]]
}
elastic_ttp <- function(base, alpha = 0.05, alpha_test = 0.025, R = 2000, gamma0 = 0.01,
                        levels = c(.5, .8, .9, .95, .99)) {
  K <- base$K; idx0 <- ctrl_names(K); fidx <- c("mu1", idx0); mu <- base$mu; Sig <- base$Sigma[fidx, fidx]
  Dc <- rbind(-1, diag(K)); Sig0 <- Sig[idx0, idx0]; bhat <- as.numeric(t(Dc) %*% mu[idx0])
  Vb <- t(Dc) %*% Sig0 %*% Dc; Vbi <- solve(Vb); Tstat <- as.numeric(t(bhat) %*% Vbi %*% bhat)
  wp <- as.numeric(harbor_weights(Sig0, rep(0, K))); e0 <- c(1, rep(0, K))
  xi <- cached_draws(R, K + 2L) %*% chol(Sig)
  err_pool <- as.numeric(xi %*% c(1, -wp)); err_0 <- as.numeric(xi %*% c(1, -e0))
  bsim <- xi[, -1, drop = FALSE] %*% Dc
  err_dist <- function(b, gam) { bs <- sweep(bsim, 2, b, "+"); pool <- rowSums((bs %*% Vbi) * bs) <= gam
  ifelse(pool, err_pool - sum(wp[-1] * b), err_0) }
  gams <- stats::qchisq(levels, K)
  gam <- gams[which.min(vapply(gams, function(g) mean(err_dist(bhat, g)^2), numeric(1)))]
  pooled <- Tstat <= gam; w_used <- if (pooled) wp else e0; est <- as.numeric(mu["mu1"] - sum(w_used * mu[idx0]))
  q <- stats::qchisq(1 - gamma0, K); Vh <- chol(Vb)
  dirs <- if (K == 1L) matrix(c(-1, -.5, 0, .5, 1), ncol = 1) else {
    Ud <- cached_draws(24, K); Ud <- Ud / sqrt(rowSums(Ud^2)); rbind(0, 0.5 * Ud, Ud) }
  grid <- sweep(dirs %*% (sqrt(q) * Vh), 2, bhat, "+")
  ap <- alpha - gamma0; apT <- alpha_test - gamma0
  qs <- t(apply(grid, 1, function(b) stats::quantile(err_dist(b, gam), c(ap / 2, 1 - ap / 2, 1 - apT), names = FALSE)))
  list(Delta = est, se = NA_real_, lo = est - max(qs[, 2]), hi = est - min(qs[, 1]), lower_test = est - max(qs[, 3]),
       pooled = pooled, threshold = gam, W_H = if (pooled) sum(wp[-1]) else 0)
}
test_then_pool <- function(base, alpha = 0.05, alpha_test = 0.025) {
  K <- base$K; idx0 <- ctrl_names(K); Sig0 <- base$Sigma[idx0, idx0]; Dc <- rbind(-1, diag(K))
  bhat <- as.numeric(t(Dc) %*% base$mu[idx0]); Vb <- t(Dc) %*% Sig0 %*% Dc
  pool <- as.numeric(t(bhat) %*% solve(Vb) %*% bhat) <= stats::qchisq(0.95, K)
  w <- if (pool) as.numeric(harbor_weights(Sig0, rep(0, K))) else c(1, rep(0, K))
  H <- harbor_interval(base, w, rep(0, K), rep(0, K), alpha)
  H$lower_test <- H$Delta - stats::qnorm(1 - alpha_test) * H$se; H$pooled <- pool; H
}

## ---------- Method comparison from a fitted base object ----------------------
as_result <- function(H) list(Estimate = H$Delta, Lower = H$lo, Upper = H$hi, LowerTest = H$lower_test %||% NA_real_,
                              W_H = H$W_H %||% NA_real_, w = H$w %||% NULL, ESS_var = H$ESS_var %||% NA_real_,
                              ESS_risk = H$ESS_risk %||% NA_real_, VR_work = H$VR_work %||% NA_real_,
                              Radius = H$radius %||% NULL, SeB = H$seb %||% NULL, Gap = H$gap %||% NA_real_,
                              details = H)
methods_from_base <- function(base, dat = NULL, parts = NULL, z = 1.0, alpha = 0.05, alpha_test = 0.025,
                              ext = TRUE, map = TRUE, mac = TRUE, comm = TRUE, elastic = TRUE, ttp = TRUE,
                              include_length = TRUE, include_effect = TRUE, comm_scales = NULL, pilot_frac = 1 / 3) {
  K <- base$K; idx0 <- ctrl_names(K); Sig0 <- base$Sigma[idx0, idx0, drop = FALSE]
  out <- list(Concurrent = as_result(concurrent_result(base, alpha, alpha_test)))
  if (K == 0L) return(out)
  wald <- function(w) { H <- harbor_interval(base, w, rep(0, K), rep(0, K), alpha)
  H$lower_test <- H$Delta - stats::qnorm(1 - alpha_test) * H$se; as_result(H) }
  out$NaivePool <- wald(harbor_weights(Sig0, rep(0, K)))
  cs <- conflict_stats(base); out$PlugInShrink <- wald(harbor_weights(Sig0, sqrt(pmax(cs$bhat^2 - cs$seb^2, 0))))
  out$HARBOR <- as_result(harbor(base, z = z, alpha = alpha, alpha_test = alpha_test))
  out$HARBOR_Budget <- as_result(harbor(base, alpha = alpha, guaranteed = TRUE, alpha_test = alpha_test))
  if (include_length) out$HARBOR_Length <- as_result(harbor(base, z = z, alpha = alpha, objective = "length", alpha_test = alpha_test))
  if (include_effect) out$HARBOR_Effect <- as_result(harbor(base, z = z, alpha = alpha, objective = "effect", alpha_test = alpha_test))
  if (!is.null(parts)) {
    out$HARBOR_Split <- as_result(harbor_split(dat, alpha = alpha, alpha_test = alpha_test, parts = parts, pilot_frac = pilot_frac))
    out$Concurrent_Infer <- as_result(concurrent_result(parts$b2, alpha, alpha_test))
  }
  if (map) out$RobustMAP <- as_result(robust_map_normal(base, alpha = alpha, alpha_test = alpha_test))
  if (mac) out$MAC <- as_result(mac_normal(base, alpha, alpha_test))
  if (ext && !is.null(dat)) {
    psis <- vs <- numeric(K)
    for (k in seq_len(K)) { er <- ebal_source(dat$Xc, dat$hist_list[[k]]$X, dat$hist_list[[k]]$Y)
    psis[k] <- er["psi"]; vs[k] <- max(er["var"], 1e-12) }
    m0 <- c(base$mu["mu0c"], psis); v0 <- c(max(Sig0[1, 1], 1e-12), vs); wb <- (1 / v0) / sum(1 / v0)
    D <- as.numeric(base$mu["mu1"] - sum(wb * m0)); s <- sqrt(base$Sigma["mu1", "mu1"] + sum(wb^2 * v0))
    out$BalanceWeight <- as_result(list(Delta = D, lo = D - stats::qnorm(1 - alpha / 2) * s, hi = D + stats::qnorm(1 - alpha / 2) * s,
                                        lower_test = D - stats::qnorm(1 - alpha_test) * s, W_H = sum(wb[-1])))
  }
  if (comm) out$Commensurate <- as_result(commensurate_normal(base, comm_scales, alpha = alpha, alpha_test = alpha_test))
  if (elastic) out$Elastic <- as_result(elastic_ttp(base, alpha, alpha_test))
  if (ttp) out$TTP <- as_result(test_then_pool(base, alpha, alpha_test))
  out
}
analyze_all <- function(dat, z = 1.0, alpha = 0.05, alpha_test = 0.025, outcome_formula = NULL, samp_formula = NULL,
                        crossfit = FALSE, V = 5, learner = "glm", include_split = TRUE, pilot_frac = 1 / 3,
                        competitors = TRUE, include_length = TRUE, include_effect = TRUE, comm_scales = NULL) {
  base <- fit_base(dat$Xc, dat$A, dat$Yc, dat$hist_list, pi_t = dat$pi_t %||% mean(dat$A),
                   outcome_formula = outcome_formula, samp_formula = samp_formula, crossfit = crossfit, V = V, learner = learner)
  parts <- if (include_split && base$K > 0L) fit_split(dat, pilot_frac, outcome_formula, samp_formula, crossfit, V, learner) else NULL
  res <- methods_from_base(base, dat, parts, z, alpha, alpha_test, ext = competitors, map = competitors, mac = competitors,
                           comm = competitors, elastic = competitors, ttp = competitors, include_length = include_length,
                           include_effect = include_effect, comm_scales = comm_scales, pilot_frac = pilot_frac)
  list(results = res, base = base, parts = parts)
}

## ---------- Simulation data generator (unchanged Gaussian design) ------------
gen_data <- function(n_t = 150, n_c = 150, m = c(300, 300), true_tau = 2.5, b_src = c(0, 1.5),
                     shift = list(c(.5, .5, .2, -.2), c(0, 0, 0, 0)), mu_conc = c(0, 0, 0, 0), sigma_y = 1) {
  p <- length(mu_conc); f <- function(X) 1.5 * X[, 1] + 1.2 * X[, 2]^2 - X[, 3] + 0.8 * exp(X[, 4])
  Xt <- MASS::mvrnorm(n_t, mu_conc, diag(p)); Xc0 <- MASS::mvrnorm(n_c, mu_conc, diag(p))
  Yt <- 2 + f(Xt) + true_tau + stats::rnorm(n_t, sd = sigma_y); Yc0 <- 2 + f(Xc0) + stats::rnorm(n_c, sd = sigma_y)
  Xc <- rbind(Xt, Xc0); A <- c(rep(1L, n_t), rep(0L, n_c)); Yc <- c(Yt, Yc0)
  K <- length(m); if (length(b_src) != K || length(shift) < K) stop("b_src and shift must match m.", call. = FALSE)
  hist_list <- vector("list", K)
  for (k in seq_len(K)) {
    Xh <- MASS::mvrnorm(m[k], shift[[k]], diag(p)); Yh <- 2 + f(Xh) + b_src[k] + stats::rnorm(m[k], sd = sigma_y)
    hist_list[[k]] <- list(X = Xh, Y = Yh)
  }
  list(Xc = Xc, A = A, Yc = Yc, hist_list = hist_list, pi_t = n_t / (n_t + n_c), true_tau = true_tau)
}

## ---------- Replication records and summaries --------------------------------
METHOD_LABELS <- c(Concurrent = "Concurrent", Concurrent_Infer = "Concurrent (inference sample)",
                   NaivePool = "Naive pool", PlugInShrink = "Plug-in shrinkage", HARBOR = "HARBOR", HARBOR_Budget = "HARBOR-Budget",
                   HARBOR_Split = "HARBOR-Split", HARBOR_Length = "HARBOR-Length", HARBOR_Effect = "HARBOR-Effect",
                   RobustMAP = "RobustMAP", MAC = "MAC", BalanceWeight = "BalanceWeight", Commensurate = "Commensurate",
                   Elastic = "Elastic", TTP = "TTP", Reference = "Reference, all naive controls",
                   Symmetric = "symmetric", OneSided = "one-sided", HARBOR_mse = "control MSE", HARBOR_effect = "effect MSE",
                   HARBOR_length = "length")
method_label <- function(x) { x <- as.character(x); y <- METHOD_LABELS[x]; y[is.na(y)] <- x[is.na(y)]; unname(y) }
method_names <- function(competitors = TRUE, include_split = TRUE, include_length = TRUE, include_effect = TRUE) {
  x <- c("Concurrent", "NaivePool", "PlugInShrink", "HARBOR", "HARBOR_Budget")
  if (include_length) x <- c(x, "HARBOR_Length"); if (include_effect) x <- c(x, "HARBOR_Effect")
  if (include_split) x <- c(x, "HARBOR_Split", "Concurrent_Infer")
  if (competitors) x <- c(x, "RobustMAP", "MAC", "BalanceWeight", "Commensurate", "Elastic", "TTP")
  x
}
record_result <- function(res, method, replicate, scenario, n0, b2, tau, ref_length, message = "") {
  fail <- is.null(res)
  g <- function(nm, default = NA_real_) if (fail || is.null(res[[nm]])) default else res[[nm]]
  w <- g("w", NULL); rad <- g("Radius", NULL); sb <- g("SeB", NULL)
  getk <- function(x, k) if (!is.null(x) && length(x) >= k) as.numeric(x[k]) else NA_real_
  lo <- g("Lower"); hi <- g("Upper"); est <- g("Estimate"); len <- hi - lo
  data.frame(Scenario = scenario, Replicate = replicate, n0 = n0, b2 = b2, tau = tau, Method = method,
             Failed = fail, Error = message, Estimate = est, Lower = lo, Upper = hi, LowerTest = g("LowerTest"),
             Length = len, Covered = if (!fail && is.finite(tau)) as.numeric(lo <= tau & tau <= hi) else NA_real_,
             W_H = g("W_H"), w0 = getk(w, 1), w1 = getk(w, 2), w2 = getk(w, 3),
             ESS_var = g("ESS_var"), ESS_risk = g("ESS_risk"), VR_work = g("VR_work"),
             Radius1 = getk(rad, 1), Radius2 = getk(rad, 2), SeB1 = getk(sb, 1), SeB2 = getk(sb, 2),
             LengthRatio = len / ref_length, Gap = g("Gap"), stringsAsFactors = FALSE)
}
summarize_records <- function(raw) {
  gv <- c("Scenario", "n0", "b2", "Method")
  keys <- interaction(raw[gv], drop = TRUE, lex.order = TRUE)
  avg <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
  pm <- function(x) { x <- x[is.finite(x)]; if (!length(x)) return(NA_real_); p <- mean(x); sqrt(p * (1 - p) / length(x)) }
  conc <- raw[raw$Method == "Concurrent" & !raw$Failed, c("Scenario", "n0", "b2", "Replicate", "Estimate")]
  names(conc)[5] <- "Estimate_c"
  out <- lapply(split(raw, keys), function(d) {
    ok <- !d$Failed & is.finite(d$Estimate); tau <- d$tau[1]
    pr <- merge(d[ok, c("Scenario", "n0", "b2", "Replicate", "Estimate")], conc, by = c("Scenario", "n0", "b2", "Replicate"))
    vr <- if (nrow(pr) >= 3 && stats::var(pr$Estimate_c) > 0) 1 - stats::var(pr$Estimate) / stats::var(pr$Estimate_c) else NA_real_
    data.frame(d[1, gv, drop = FALSE], N = nrow(d), Nsuccess = sum(ok), FailureRate = mean(d$Failed),
               Bias = if (is.finite(tau)) avg(d$Estimate) - tau else NA_real_,
               RMSE = if (is.finite(tau)) sqrt(avg((d$Estimate - tau)^2)) else NA_real_,
               Coverage = avg(d$Covered), CoverageMCSE = pm(d$Covered), CI_Length = avg(d$Length),
               W_H = avg(d$W_H), w0 = avg(d$w0), w1 = avg(d$w1), w2 = avg(d$w2),
               ESS_var = avg(d$ESS_var), ESS_risk = avg(d$ESS_risk), VR_work = avg(d$VR_work), VR_empirical = vr,
               Bound1 = avg(d$Radius1), Bound2 = avg(d$Radius2), SeB1 = avg(d$SeB1), SeB2 = avg(d$SeB2),
               LengthRatio = avg(d$LengthRatio), FractionShorter = avg(as.numeric(d$LengthRatio < 1)),
               MaxGap = if (all(is.na(d$Gap))) NA_real_ else max(d$Gap, na.rm = TRUE),
               Estimate_SD = if (sum(ok) >= 2) stats::sd(d$Estimate[ok]) else NA_real_, row.names = NULL)
  })
  do.call(rbind, out)
}
## Type I error and power at any true effect from stored records by translation
## equivariance: shifting the treated mean by d shifts every estimate, limit and
## one-sided bound by d and changes no covariance, weight or bound (Section S12).
testing_from_records <- function(raw, taugrid = c(0, 0.25, 0.5)) {
  ok <- raw[!raw$Failed & is.finite(raw$Estimate), ]
  groups <- split(ok, interaction(ok[c("Scenario", "n0", "b2", "Method")], drop = TRUE, lex.order = TRUE))
  do.call(rbind, lapply(groups, function(d) do.call(rbind, lapply(taugrid, function(tt) {
    sh <- tt - d$tau; lo <- d$Lower + sh; hi <- d$Upper + sh; lt <- d$LowerTest + sh
    r2 <- mean(lo > 0 | hi < 0); rs <- if (all(is.na(lt))) NA_real_ else mean(lt > 0, na.rm = TRUE)
    data.frame(Scenario = d$Scenario[1], n0 = d$n0[1], b2 = d$b2[1], Delta = tt, Method = d$Method[1], N = nrow(d),
               Reject2 = r2, Reject2MCSE = sqrt(r2 * (1 - r2) / nrow(d)),
               RejectSup = rs, RejectSupMCSE = if (is.na(rs)) NA_real_ else sqrt(rs * (1 - rs) / nrow(d)), row.names = NULL)
  }))))
}

## ---------- Main simulation harness ------------------------------------------
run_sim <- function(nsim = 500, b2 = 1.5, z = 1.0, seed = 2026, scenario = "core", n_c = 150,
                    outcome_formula = NULL, samp_formula = NULL, crossfit = FALSE, V = 5, learner = "glm",
                    alpha = 0.05, alpha_test = 0.025, competitors = TRUE, include_split = TRUE,
                    include_length = TRUE, include_effect = TRUE, pilot_frac = 1 / 3, keep_fits = TRUE,
                    gen_args = list(), verbose = TRUE) {
  methods <- method_names(competitors, include_split, include_length, include_effect)
  recs <- vector("list", nsim); fits <- vector("list", nsim)
  for (s in seq_len(nsim)) {
    dat <- with_seed(seed + s, do.call(gen_data, c(list(n_c = n_c, b_src = c(0, b2)), gen_args)))
    zz <- tryCatch(with_seed(seed + 1000000L + s,
                             analyze_all(dat, z = z, alpha = alpha, alpha_test = alpha_test, outcome_formula = outcome_formula,
                                         samp_formula = samp_formula, crossfit = crossfit, V = V, learner = learner,
                                         include_split = include_split, pilot_frac = pilot_frac, competitors = competitors,
                                         include_length = include_length, include_effect = include_effect)), error = function(e) e)
    if (inherits(zz, "error")) {
      recs[[s]] <- do.call(rbind, lapply(methods, function(mm)
        record_result(NULL, mm, s, scenario, n_c, b2, dat$true_tau, NA_real_, conditionMessage(zz))))
    } else {
      ref <- zz$results$Concurrent$Upper - zz$results$Concurrent$Lower
      recs[[s]] <- do.call(rbind, lapply(names(zz$results), function(mm)
        record_result(zz$results[[mm]], mm, s, scenario, n_c, b2, dat$true_tau, ref)))
      if (keep_fits) fits[[s]] <- zz$base
    }
    if (verbose && s %% 100 == 0) message("  ", scenario, " b2 = ", b2, ": ", s, "/", nsim)
  }
  raw <- do.call(rbind, recs)
  list(raw = raw, summary = summarize_records(raw), fits = if (keep_fits) fits else NULL, b2 = b2, n0 = n_c)
}
run_conflict_sweep <- function(nsim = 500, bgrid = c(0, 0.5, 1, 2, 3), seed = 2026, ...) {
  out <- lapply(bgrid, function(b2) { message("Conflict level b2 = ", b2); run_sim(nsim = nsim, b2 = b2, seed = seed, ...) })
  raw <- do.call(rbind, lapply(out, `[[`, "raw"))
  list(raw = raw, summary = summarize_records(raw), fits = stats::setNames(lapply(out, `[[`, "fits"), as.character(bgrid)),
       bgrid = bgrid, seed = seed, nsim = nsim)
}
## Continuity with version 1: the former guaranteed / split / length sweeps are
## subsets of the core sweep.
extract_sweep <- function(core, methods) core$summary[core$summary$Method %in% methods, ]

## ---------- Studies that reuse the stored base fits --------------------------
reanalyze_fits <- function(fits, fun, scenario, b2, n0 = 150, tau = 2.5, alpha = 0.05, alpha_test = 0.025) {
  recs <- lapply(seq_along(fits), function(s) {
    base <- fits[[s]]; if (is.null(base)) return(NULL)
    conc <- concurrent_result(base, alpha, alpha_test); ref <- conc$hi - conc$lo
    zz <- tryCatch(fun(base), error = function(e) e)
    if (inherits(zz, "error")) return(record_result(NULL, "HARBOR", s, scenario, n0, b2, tau, ref, conditionMessage(zz)))
    rr <- c(list(Concurrent = as_result(conc)), lapply(zz, as_result))
    do.call(rbind, lapply(names(rr), function(mm) record_result(rr[[mm]], mm, s, scenario, n0, b2, tau, ref)))
  })
  do.call(rbind, recs)
}
run_z_sensitivity <- function(core, zgrid = c(0, .5, 1, 1.5, 2, 2.5), b2 = 0.5, alpha = 0.05) {
  fits <- core$fits[[as.character(b2)]]
  if (is.null(fits)) stop("Stored fits for b2 = ", b2, " not found (run run_conflict_sweep with keep_fits = TRUE).")
  raw <- do.call(rbind, lapply(zgrid, function(z) reanalyze_fits(fits, function(base)
    list(HARBOR = harbor(base, z = z, alpha = alpha)), paste0("z_", z), b2)))
  s <- summarize_records(raw); s$z <- as.numeric(sub("^z_", "", s$Scenario))
  s <- s[s$Method == "HARBOR", ]; s <- s[order(s$z), ]
  list(raw = raw, summary = s[, c("z", "Bias", "RMSE", "Coverage", "CoverageMCSE", "CI_Length", "W_H", "ESS_var", "LengthRatio", "FailureRate")])
}
run_objectives <- function(core, z = 1.0, alpha = 0.05) {
  raw <- do.call(rbind, lapply(core$bgrid, function(b2) reanalyze_fits(core$fits[[as.character(b2)]], function(base) list(
    HARBOR_mse = harbor(base, z = z, alpha = alpha, objective = "mse"),
    HARBOR_effect = harbor(base, z = z, alpha = alpha, objective = "effect"),
    HARBOR_length = harbor(base, z = z, alpha = alpha, objective = "length")), "objectives", b2)))
  s <- summarize_records(raw); s <- s[s$Method != "Concurrent", ]
  s$Objective <- method_label(s$Method)
  s <- s[order(s$b2, match(s$Method, c("HARBOR_mse", "HARBOR_effect", "HARBOR_length"))), ]
  list(raw = raw, summary = s)
}
run_directional <- function(core, Cgrid = c(0.5, 1, 2), bgrid = c(0, 0.5, 1), alpha = 0.05) {
  recs <- list()
  for (C in Cgrid) for (b2 in bgrid) {
    fits <- core$fits[[as.character(b2)]]; if (b2 > C || is.null(fits)) next
    recs[[length(recs) + 1L]] <- reanalyze_fits(fits, function(base) list(
      Symmetric = harbor(base, Cvec = rep(C, base$K), alpha = alpha),
      OneSided = harbor(base, Lvec = rep(0, base$K), Uvec = rep(C, base$K), alpha = alpha)), paste0("direction_C", C), b2)
  }
  raw <- do.call(rbind, recs); s <- summarize_records(raw)
  s$C <- as.numeric(sub("^direction_C", "", s$Scenario)); s <- s[s$Method %in% c("Symmetric", "OneSided"), ]
  s$Set <- method_label(s$Method); s <- s[order(s$C, s$b2, match(s$Method, c("Symmetric", "OneSided"))), ]
  list(raw = raw, summary = s)
}
run_misspecified_bound <- function(core, Cgrid = c(0.25, 0.5, 0.75), b2 = 1, alpha = 0.05) {
  fits <- core$fits[[as.character(b2)]]
  if (is.null(fits)) stop("Stored fits for b2 = ", b2, " not found.")
  raw <- do.call(rbind, lapply(Cgrid, function(C) reanalyze_fits(fits, function(base)
    list(HARBOR_fixed = harbor(base, Cvec = rep(C, base$K), alpha = alpha)), paste0("outside_C", C), b2)))
  s <- summarize_records(raw); s$C <- as.numeric(sub("^outside_C", "", s$Scenario))
  s <- s[s$Method == "HARBOR_fixed", ]; s <- s[order(s$C), ]
  list(raw = raw, summary = s[, c("C", "Bias", "RMSE", "Coverage", "CoverageMCSE", "CI_Length", "W_H")])
}

## ---------- Small concurrent control arms and covariance perturbation --------
perturb_covariance <- function(S, variance_factor = 1, correlation_shrink = 0) {
  S <- symmetrize(S); j <- match("mu0c", rownames(S)); D <- diag(nrow(S)); D[j, j] <- sqrt(variance_factor)
  T <- D %*% S %*% D; T <- (1 - correlation_shrink) * T + correlation_shrink * diag(diag(T), nrow(T))
  dimnames(T) <- dimnames(S); check_pd(T)
}
perturbation_label <- function(sc) {
  out <- sc; out[sc == "small_control"] <- "none"; out[sc == "cov_oracle"] <- "oracle"
  m <- regmatches(sc, regexec("^cov_([a-z]+)_v([0-9.]+)_r([0-9.]+)$", sc))
  for (i in seq_along(sc)) if (length(m[[i]]) == 4L) {
    out[i] <- if (m[[i]][4] != "0") paste0(m[[i]][2], ", correlations x", 1 - as.numeric(m[[i]][4]))
    else paste0(m[[i]][2], ", control variance x", m[[i]][3]) }
  out
}
run_small_control_sim <- function(nsim = 500, seed = 2026, n0grid = c(40, 70, 150), bgrid = c(0, 0.5, 1),
                                  factors = c(0.5, 1.5), shrink = 0.5, pilot_frac = 1 / 3, alpha = 0.05, alpha_test = 0.025) {
  roles <- c("bounds", "weights", "inference", "coupled")
  configs <- rbind(data.frame(Role = "none", Factor = 1, Shrink = 0, stringsAsFactors = FALSE),
                   expand.grid(Role = roles, Factor = factors, Shrink = 0, stringsAsFactors = FALSE),
                   data.frame(Role = roles, Factor = 1, Shrink = shrink, stringsAsFactors = FALSE),
                   data.frame(Role = "oracle", Factor = 1, Shrink = 0, stringsAsFactors = FALSE))
  configs$Scenario <- ifelse(configs$Role == "none", "small_control", ifelse(configs$Role == "oracle", "cov_oracle",
                                                                             paste0("cov_", configs$Role, "_v", configs$Factor, "_r", configs$Shrink)))
  base_methods <- c("Concurrent", "HARBOR", "HARBOR_Budget", "HARBOR_Split", "Concurrent_Infer")
  all <- list()
  for (n0 in n0grid) for (b2 in bgrid) {
    message("Small-control cell: n0 = ", n0, ", b2 = ", b2)
    store <- vector("list", nsim); tau <- 2.5
    for (s in seq_len(nsim)) {                       # pass 1: fits
      dat <- with_seed(seed + s, gen_data(n_c = n0, b_src = c(0, b2))); tau <- dat$true_tau
      store[[s]] <- tryCatch(list(base = fit_base(dat$Xc, dat$A, dat$Yc, dat$hist_list, pi_t = dat$pi_t),
                                  parts = fit_split(dat, pilot_frac)), error = function(e) e)
    }
    ok <- !vapply(store, inherits, logical(1), "error")
    if (sum(ok) < 10) stop("Too few successful fits in cell n0 = ", n0, ", b2 = ", b2, ".")
    oracle <- check_pd(stats::cov(do.call(rbind, lapply(store[ok], function(x) x$base$mu))))
    dimnames(oracle) <- dimnames(store[[which(ok)[1]]]$base$Sigma)
    for (s in seq_len(nsim)) {                       # pass 2: all configurations on the stored fits
      if (!ok[s]) {
        rr <- do.call(rbind, lapply(base_methods, function(mm)
          record_result(NULL, mm, s, "small_control", n0, b2, tau, NA_real_, conditionMessage(store[[s]]))))
        rr$Role <- "none"; rr$Factor <- 1; rr$Shrink <- 0; all[[length(all) + 1L]] <- rr; next
      }
      base <- store[[s]]$base; parts <- store[[s]]$parts
      conc <- as_result(concurrent_result(base, alpha, alpha_test)); ref <- conc$Upper - conc$Lower
      for (j in seq_len(nrow(configs))) {
        cfg <- configs[j, ]; role <- cfg$Role; res <- list()
        if (role == "none") res$Concurrent <- conc
        if (role == "oracle") { SB <- SW <- SI <- oracle } else {
          PS <- perturb_covariance(base$Sigma, cfg$Factor, cfg$Shrink)
          SB <- if (role %in% c("bounds", "coupled")) PS else base$Sigma
          SW <- if (role %in% c("weights", "coupled")) PS else base$Sigma
          SI <- if (role %in% c("inference", "coupled")) PS else base$Sigma
        }
        res$HARBOR <- as_result(harbor(base, z = 1, alpha = alpha, alpha_test = alpha_test, SB = SB, SW = SW, SI = SI))
        res$HARBOR_Budget <- as_result(harbor(base, alpha = alpha, guaranteed = TRUE, alpha_test = alpha_test, SB = SB, SW = SW, SI = SI))
        if (role != "oracle") {                      # block-wise perturbation of pilot / inference covariances
          P1 <- perturb_covariance(parts$b1$Sigma, cfg$Factor, cfg$Shrink)
          P2 <- perturb_covariance(parts$b2$Sigma, cfg$Factor, cfg$Shrink)
          res$HARBOR_Split <- as_result(harbor_split(NULL, alpha = alpha, alpha_test = alpha_test, parts = parts, pilot_frac = pilot_frac,
                                                     SB = if (role %in% c("bounds", "coupled")) P1 else parts$b1$Sigma,
                                                     SW = if (role %in% c("weights", "coupled")) P1 else parts$b1$Sigma,
                                                     SI = if (role %in% c("inference", "coupled")) P2 else parts$b2$Sigma))
          if (role == "none") res$Concurrent_Infer <- as_result(concurrent_result(parts$b2, alpha, alpha_test))
        }
        rr <- do.call(rbind, lapply(names(res), function(mm) record_result(res[[mm]], mm, s, cfg$Scenario, n0, b2, tau, ref)))
        rr$Role <- role; rr$Factor <- cfg$Factor; rr$Shrink <- cfg$Shrink
        all[[length(all) + 1L]] <- rr
      }
    }
  }
  raw <- do.call(rbind, all); s <- summarize_records(raw); s$Perturbation <- perturbation_label(s$Scenario)
  list(raw = raw, summary = s)
}

## ---------- Overlap / positivity-violation study -----------------------------
run_overlap_sim <- function(nsim = 300, seed = 2026, scenarios = c("overlap_ok", "covariate_gap", "outcome_conflict"), alpha = 0.05) {
  recs <- list()
  for (sc in scenarios) {
    shift_bad <- switch(sc, overlap_ok = c(.3, .2, 0, 0), covariate_gap = c(3, 3, 2, 0), outcome_conflict = c(0, 0, 0, 0))
    b_bad <- switch(sc, overlap_ok = 0, covariate_gap = 0, outcome_conflict = 2)
    r <- run_sim(nsim, b2 = b_bad, seed = seed, scenario = sc, alpha = alpha, competitors = FALSE, include_length = FALSE,
                 include_effect = FALSE, keep_fits = FALSE, gen_args = list(shift = list(c(.3, .2, 0, 0), shift_bad)))
    recs[[sc]] <- r$raw
  }
  raw <- do.call(rbind, recs); s <- summarize_records(raw)
  pick <- function(sc, m, col) { v <- s[s$Scenario == sc & s$Method == m, col]; if (length(v)) v else NA_real_ }
  summary <- do.call(rbind, lapply(scenarios, function(sc) data.frame(Scenario = sc,
                                                                      Cov_Concurrent = pick(sc, "Concurrent", "Coverage"), Cov_NaivePool = pick(sc, "NaivePool", "Coverage"),
                                                                      Cov_HARBOR = pick(sc, "HARBOR", "Coverage"), Cov_HARBOR_Split = pick(sc, "HARBOR_Split", "Coverage"),
                                                                      Mean_w_problem_source = pick(sc, "HARBOR", "w2"), FailureRate = pick(sc, "HARBOR", "FailureRate"), row.names = NULL)))
  list(raw = raw, summary = summary)
}

## ---------- Double-robustness grid, machine-learning check, sensitivity curve -
run_dr_grid <- function(nsim = 300, b2 = 0, seed = 2026, alpha = 0.05) {
  f_correct <- Y ~ X1 + I(X2^2) + X3 + I(exp(X4)); f_wrong <- Y ~ X1 + X2 + X3 + X4
  s_correct <- S ~ X1 + X2 + X3 + X4; s_wrong <- S ~ X1
  settings <- expand.grid(outcome = c("correct", "wrong"), sampling = c("correct", "wrong"), stringsAsFactors = FALSE)
  out <- lapply(seq_len(nrow(settings)), function(i) {
    r <- run_sim(nsim, b2, seed = seed, scenario = paste0("DR_", settings$outcome[i], "_", settings$sampling[i]), alpha = alpha,
                 outcome_formula = if (settings$outcome[i] == "correct") f_correct else f_wrong,
                 samp_formula = if (settings$sampling[i] == "correct") s_correct else s_wrong,
                 competitors = FALSE, include_split = FALSE, include_length = FALSE, include_effect = FALSE, keep_fits = FALSE)
    list(raw = r$raw, summary = cbind(settings[i, ], r$summary, row.names = NULL))
  })
  raw <- do.call(rbind, lapply(out, `[[`, "raw")); s <- do.call(rbind, lapply(out, `[[`, "summary"))
  list(raw = raw, summary = s[s$Method %in% c("HARBOR", "Concurrent"), ])
}
run_ml_check <- function(nsim = 100, bgrid = c(0, 1, 2), seed = 2026, alpha = 0.05) {
  .require_pkg("ranger")
  out <- lapply(bgrid, function(b2) run_sim(nsim, b2, seed = seed, scenario = "crossfit_RF", alpha = alpha, crossfit = TRUE,
                                            V = 5, learner = "ranger", competitors = FALSE, include_split = FALSE, include_length = FALSE, include_effect = FALSE, keep_fits = FALSE))
  raw <- do.call(rbind, lapply(out, `[[`, "raw")); s <- summarize_records(raw)
  list(raw = raw, summary = s[s$Method %in% c("HARBOR", "Concurrent"), ])
}
make_curve_table <- function(seed = 2026, b2 = 1.5, Cgrid = c(0, 0.25, 0.5, 1, 2, 4), alpha = 0.05,
                             file = "tables/sensitivity_curve.csv") {
  dat <- with_seed(seed, gen_data(b_src = c(0, b2)))
  base <- fit_base(dat$Xc, dat$A, dat$Yc, dat$hist_list, pi_t = dat$pi_t)
  curve <- harbor_curve(base, Cgrid, alpha, true_b = c(0, b2))
  dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE); utils::write.csv(curve, file, row.names = FALSE)
  tex <- curve; tex$BoxContainsTruth <- ifelse(tex$BoxContainsTruth, "yes", "no")
  write_tabular(tex, sub("\\.csv$", ".tex", file), c("$C$", "Estimate", "Lower", "Upper", "Half-width", "Box contains truth"),
                digits = c(2, 3, 3, 3, 3, 0))
  message(sprintf("Sensitivity curve written to %s (seed %d, b2 = %.2f).", file, seed, b2)); curve
}

## ---------- ACTG 175 real-data utilities ------------------------------------
scale_design_from_reference <- function(ref_df, new_df, covs) {
  Xref <- as.matrix(ref_df[, covs, drop = FALSE]); Xnew <- as.matrix(new_df[, covs, drop = FALSE])
  center <- colMeans(Xref); scale <- apply(Xref, 2, stats::sd); scale[!is.finite(scale) | scale < 1e-8] <- 1
  sweep(sweep(Xnew, 2, center, "-"), 2, scale, "/")
}
actg_subsets <- function(endpoint = c("week20", "week96"), source2_type = c("zidovudine_experienced", "didanosine")) {
  endpoint <- match.arg(endpoint); source2_type <- match.arg(source2_type); .require_pkg("speff2trial")
  e <- new.env(); utils::data("ACTG175", package = "speff2trial", envir = e); d <- e$ACTG175
  covs <- c("age", "wtkg", "karnof", "cd40", "cd80", "hemo", "homo", "drugs", "race", "gender", "symptom")
  endcol <- if (endpoint == "week20") "cd420" else "cd496"
  d <- d[stats::complete.cases(d[, unique(c(covs, endcol, "cd40", "arms", "str2"))]), , drop = FALSE]
  d$Y <- d[[endcol]] - d$cd40
  treat <- d[d$arms == 1 & d$str2 == 0, , drop = FALSE]; controls <- d[d$arms == 0 & d$str2 == 0, , drop = FALSE]
  src2 <- if (source2_type == "zidovudine_experienced") d[d$arms == 0 & d$str2 == 1, , drop = FALSE] else d[d$arms == 3, , drop = FALSE]
  if (nrow(treat) < 20 || nrow(controls) < 30 || nrow(src2) < 20) stop("ACTG 175 subsets unexpectedly small.", call. = FALSE)
  list(treat = treat, controls = controls, src2 = src2, covs = covs, endpoint = endpoint, source2_type = source2_type)
}
actg_partition <- function(ss, n_conc_ctrl = 70, seed = 2026, include_discordant = TRUE) {
  if (n_conc_ctrl >= nrow(ss$controls) - 10L) stop("Insufficient held-out naive controls.", call. = FALSE)
  idx <- with_seed(seed, sample(seq_len(nrow(ss$controls))))
  conc <- ss$controls[idx[seq_len(n_conc_ctrl)], , drop = FALSE]; src1 <- ss$controls[idx[-seq_len(n_conc_ctrl)], , drop = FALSE]
  ref <- rbind(ss$treat[, ss$covs], ss$controls[, ss$covs], ss$src2[, ss$covs])
  X <- function(d) scale_design_from_reference(ref, d, ss$covs)
  hist <- list(list(X = X(src1), Y = src1$Y)); if (include_discordant) hist[[2]] <- list(X = X(ss$src2), Y = ss$src2$Y)
  dat <- list(Xc = rbind(X(ss$treat), X(conc)), A = c(rep(1L, nrow(ss$treat)), rep(0L, nrow(conc))),
              Yc = c(ss$treat$Y, conc$Y), hist_list = hist, pi_t = nrow(ss$treat) / (nrow(ss$treat) + nrow(conc)))
  bench <- list(Xc = rbind(X(ss$treat), X(ss$controls)), A = c(rep(1L, nrow(ss$treat)), rep(0L, nrow(ss$controls))),
                Yc = c(ss$treat$Y, ss$controls$Y), hist_list = list(), pi_t = nrow(ss$treat) / (nrow(ss$treat) + nrow(ss$controls)))
  list(dat = dat, bench = bench, sd_control_outcome = stats::sd(ss$controls$Y),
       sizes = c(concurrent_treated = nrow(ss$treat), concurrent_control = nrow(conc), source1 = nrow(src1),
                 source2 = if (include_discordant) nrow(ss$src2) else 0L))
}
actg_table <- function(results) do.call(rbind, lapply(names(results), function(nm) { r <- results[[nm]]
data.frame(Method = nm, Estimate = r$Estimate, Lower = r$Lower, Upper = r$Upper, LowerTest = r$LowerTest,
           W_H = r$W_H, ESS_var = r$ESS_var, VR_work = r$VR_work, stringsAsFactors = FALSE) }))
## Two-source stress test (Section 6 of the main paper; Table 9 and Table S10).
run_real_data <- function(seed = 2026, n_conc_ctrl = 70, endpoint = c("week20", "week96"),
                          source2_type = c("zidovudine_experienced", "didanosine"), z = 1.0, alpha = 0.05,
                          alpha_test = 0.025, pilot_frac = 1 / 2, write_latex = TRUE, latex_file = NULL) {
  endpoint <- match.arg(endpoint); source2_type <- match.arg(source2_type)
  ss <- actg_subsets(endpoint, source2_type); pp <- actg_partition(ss, n_conc_ctrl, seed, TRUE)
  bb <- fit_base(pp$bench$Xc, pp$bench$A, pp$bench$Yc, list(), pi_t = pp$bench$pi_t)
  bench <- as_result(concurrent_result(bb, alpha, alpha_test))
  base <- fit_base(pp$dat$Xc, pp$dat$A, pp$dat$Yc, pp$dat$hist_list, pi_t = pp$dat$pi_t)
  parts <- fit_split(pp$dat, pilot_frac)
  res <- methods_from_base(base, pp$dat, parts, z, alpha, alpha_test, include_effect = FALSE, pilot_frac = pilot_frac)
  order_rows <- c("Reference", "Concurrent", "NaivePool", "PlugInShrink", "BalanceWeight", "RobustMAP", "MAC", "Commensurate",
                  "Elastic", "TTP", "HARBOR", "HARBOR_Budget", "HARBOR_Split", "HARBOR_Length", "Concurrent_Infer")
  results <- c(list(Reference = bench), res); results <- results[intersect(order_rows, names(results))]
  tab <- actg_table(results)
  curve <- harbor_curve(base, Cgrid = seq(0, 100, 5), alpha = alpha)
  bd <- breakdown_conflict(base, 0, seq(0, 200, 1), alpha)
  out <- list(table = tab, results = results, base = base, parts = parts, benchmark = bench, harbor = res$HARBOR$details,
              curve = curve, breakdown = bd, sizes = pp$sizes, endpoint = endpoint, source2_type = source2_type,
              diagnostics = base$diagnostics, sd_control_outcome = pp$sd_control_outcome,
              interpretation = if (endpoint == "week96")
                "Descriptive complete-case analysis; no coverage claim for the randomized-population effect."
              else "Constructed safety stress test; the reference analysis is not a known truth.")
  cat(sprintf("\n==== ACTG 175 (%s, source2 = %s) ====\n", endpoint, source2_type))
  cat(sprintf("Sizes: treated %d, concurrent controls %d, source 1 %d, source 2 %d; control-outcome SD %.1f\n",
              pp$sizes[1], pp$sizes[2], pp$sizes[3], pp$sizes[4], pp$sd_control_outcome))
  for (i in seq_len(nrow(tab))) cat(sprintf("%-22s %7.1f (%6.1f, %6.1f)  W_H %s  ESS %s\n", tab$Method[i], tab$Estimate[i],
                                            tab$Lower[i], tab$Upper[i], ifelse(is.na(tab$W_H[i]), "   --", sprintf("%.3f", tab$W_H[i])),
                                            ifelse(is.na(tab$ESS_var[i]), "   --", sprintf("%.1f", tab$ESS_var[i]))))
  cat(sprintf("Breakdown conflict for a null effect: %s\n", ifelse(is.na(bd), "> grid", sprintf("%.0f", bd))))
  cat(sprintf("Diagnostics: clipped scores %d, dropped columns %d, converged %s, max density ratio %.2f\n",
              base$diagnostics$n_clipped, base$diagnostics$dropped_columns, base$diagnostics$converged, base$diagnostics$max_density_ratio))
  if (write_latex) {
    latex_file <- latex_file %||% (if (endpoint == "week20") "tables/actg175_results.tex" else "tables/actg175_week96.tex")
    keep <- if (endpoint == "week20") setdiff(order_rows, c("TTP", "Concurrent_Infer")) else
      c("Reference", "Concurrent", "NaivePool", "Commensurate", "Elastic", "HARBOR", "HARBOR_Budget", "HARBOR_Split")
    write_actg_latex(tab, latex_file, keep); cat(sprintf("Wrote LaTeX table to %s\n", latex_file))
  }
  invisible(out)
}
## Compatible-source partition assessment (Table 10 of the main paper).
run_actg_compatible <- function(npart = 200, seed = 2026, n0grid = c(40, 70, 120), pilot_frac = 1 / 2,
                                alpha = 0.05, alpha_test = 0.025) {
  ss <- actg_subsets("week20"); recs <- list()
  methods <- c("Concurrent", "HARBOR", "HARBOR_Budget", "HARBOR_Split", "HARBOR_Length", "Concurrent_Infer")
  for (n0 in n0grid) { message("ACTG compatible partitions, n0 = ", n0)
    for (s in seq_len(npart)) {
      pp <- actg_partition(ss, n0, seed + s, include_discordant = FALSE)
      zz <- tryCatch({ base <- fit_base(pp$dat$Xc, pp$dat$A, pp$dat$Yc, pp$dat$hist_list, pi_t = pp$dat$pi_t)
      parts <- fit_split(pp$dat, pilot_frac)
      methods_from_base(base, pp$dat, parts, 1.0, alpha, alpha_test, ext = FALSE, map = FALSE, mac = FALSE, comm = FALSE,
                        elastic = FALSE, ttp = FALSE, include_length = TRUE, include_effect = FALSE, pilot_frac = pilot_frac) },
      error = function(e) e)
      if (inherits(zz, "error")) recs[[length(recs) + 1L]] <- do.call(rbind, lapply(methods, function(mm)
        record_result(NULL, mm, s, "ACTG_compatible", n0, 0, NA_real_, NA_real_, conditionMessage(zz))))
      else { ref <- zz$Concurrent$Upper - zz$Concurrent$Lower
      recs[[length(recs) + 1L]] <- do.call(rbind, lapply(names(zz), function(mm)
        record_result(zz[[mm]], mm, s, "ACTG_compatible", n0, 0, NA_real_, ref))) }
    }
  }
  raw <- do.call(rbind, recs); s <- summarize_records(raw)
  list(raw = raw, summary = s[, c("n0", "Method", "N", "FailureRate", "W_H", "ESS_var", "ESS_risk", "VR_work", "CI_Length",
                                  "LengthRatio", "FractionShorter", "Estimate_SD")])
}
## Tier-one fixed-bound analysis in CD4 units, source 2 excluded (Table S9).
run_actg_margin <- function(n_conc_ctrl = 70, seed = 2026, Cgrid = c(10, 20, 30, 50), alpha = 0.05) {
  ss <- actg_subsets("week20"); pp <- actg_partition(ss, n_conc_ctrl, seed, include_discordant = FALSE)
  base <- fit_base(pp$dat$Xc, pp$dat$A, pp$dat$Yc, pp$dat$hist_list, pi_t = pp$dat$pi_t)
  conc <- concurrent_result(base, alpha); ref <- conc$hi - conc$lo
  rows <- do.call(rbind, lapply(Cgrid, function(C) {
    Hs <- harbor(base, Cvec = C, alpha = alpha); Ho <- harbor(base, Lvec = -C, Uvec = 0, alpha = alpha)
    rbind(data.frame(C = C, Set = "symmetric", Estimate = Hs$Delta, Lower = Hs$lo, Upper = Hs$hi, W_H = Hs$W_H,
                     ESS_var = Hs$ESS_var, LengthRatio = (Hs$hi - Hs$lo) / ref, stringsAsFactors = FALSE),
          data.frame(C = C, Set = "one-sided", Estimate = Ho$Delta, Lower = Ho$lo, Upper = Ho$hi, W_H = Ho$W_H,
                     ESS_var = Ho$ESS_var, LengthRatio = (Ho$hi - Ho$lo) / ref, stringsAsFactors = FALSE)) }))
  cat(sprintf("ACTG margin analysis: control-outcome SD %.1f CD4 cells; concurrent-only length %.1f\n", pp$sd_control_outcome, ref))
  list(table = rows, sd_control_outcome = pp$sd_control_outcome, concurrent = conc, base = base)
}

## ---------- LaTeX and CSV writers -----------------------------------------------
latex_escape <- function(x) { x <- gsub("_", "\\\\_", as.character(x), fixed = TRUE)
x <- gsub("%", "\\\\%", x, fixed = TRUE); gsub("&", "\\\\&", x, fixed = TRUE) }
## Writes a tabular body (no table environment or caption); group_col blanks
## repeated group values and inserts \midrule between groups.
write_tabular <- function(df, file, headers = names(df), digits = 3, group_col = NULL) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  digits <- rep_len(digits, ncol(df)); num <- vapply(df, is.numeric, logical(1))
  fmt <- function(x, j) { if (is.numeric(x)) { if (!is.finite(x)) "--" else formatC(x, format = "f", digits = digits[j]) }
    else latex_escape(as.character(x)) }
  con <- file(file, open = "wt"); on.exit(close(con), add = TRUE)
  cat("\\begin{tabular}{", paste(ifelse(num, "r", "l"), collapse = ""), "}\n\\toprule\n",
      paste(headers, collapse = " & "), "\\\\\n\\midrule\n", sep = "", file = con)
  prev <- NULL
  for (i in seq_len(nrow(df))) {
    vals <- vapply(seq_len(ncol(df)), function(j) fmt(df[[j]][i], j), character(1))
    if (!is.null(group_col)) { g <- as.character(df[[group_col]][i])
    if (!is.null(prev) && g != prev) cat("\\midrule\n", file = con)
    if (!is.null(prev) && g == prev) vals[match(group_col, names(df))] <- ""
    prev <- g }
    cat(paste(vals, collapse = " & "), "\\\\\n", file = con)
  }
  cat("\\bottomrule\n\\end{tabular}\n", file = con)
}
write_df_csv <- function(df, file) { dir.create(dirname(file), showWarnings = FALSE, recursive = TRUE)
  utils::write.csv(df, file = file, row.names = FALSE); message(sprintf("Wrote %s", file)) }
save_bundle <- function(x, stem) { write_df_csv(x$raw, paste0("tables/", stem, "_raw.csv")); write_df_csv(x$summary, paste0("tables/", stem, ".csv")) }
write_actg_latex <- function(tab, file, keep = tab$Method) {
  d <- tab[match(intersect(keep, tab$Method), tab$Method), c("Method", "Estimate", "Lower", "Upper", "W_H", "ESS_var")]
  d$Method <- method_label(d$Method)
  write_tabular(d, file, c("Method", "Estimate", "Lower", "Upper", "$W_H$", "ESS$_{\\rm var}$"), digits = c(0, 1, 1, 1, 3, 1))
}
write_primary_tables <- function(core, taugrid = c(0, 0.25, 0.5)) {
  s <- core$summary
  core_methods <- c("Concurrent", "NaivePool", "PlugInShrink", "HARBOR", "HARBOR_Budget", "HARBOR_Split")
  d <- s[s$Method %in% core_methods, ]; d <- d[order(d$b2, match(d$Method, core_methods)), ]; d$Method <- method_label(d$Method)
  write_tabular(d[, c("b2", "Method", "Bias", "RMSE", "Coverage", "CoverageMCSE", "CI_Length")], "tables/simulation_results.tex",
                c("$b_2$", "Method", "Bias", "RMSE", "Coverage", "MCSE", "CI length"), digits = c(1, 0, 3, 3, 3, 3, 3), group_col = "b2")
  ext_methods <- c("HARBOR", "RobustMAP", "MAC", "BalanceWeight", "Commensurate", "Elastic", "TTP")
  d <- s[s$Method %in% ext_methods, ]; d <- d[order(d$b2, match(d$Method, ext_methods)), ]; d$Method <- method_label(d$Method)
  write_tabular(d[, c("b2", "Method", "Bias", "RMSE", "Coverage", "CoverageMCSE", "CI_Length")], "tables/extended_results.tex",
                c("$b_2$", "Method", "Bias", "RMSE", "Coverage", "MCSE", "CI length"), digits = c(1, 0, 3, 3, 3, 3, 3), group_col = "b2")
  met_methods <- c("HARBOR", "HARBOR_Budget", "HARBOR_Split")
  d <- s[s$Method %in% met_methods, ]; d <- d[order(d$b2, match(d$Method, met_methods)), ]; d$Method <- method_label(d$Method)
  write_tabular(d[, c("b2", "Method", "W_H", "w1", "w2", "ESS_var", "ESS_risk", "VR_work", "VR_empirical", "LengthRatio")], "tables/metrics.tex",
                c("$b_2$", "Method", "$W_H$", "$w_1$", "$w_2$", "ESS$_{\\rm var}$", "ESS$_{\\rm risk}$", "VR$_\\Delta$", "Empirical VR", "Length ratio"),
                digits = c(1, 0, 3, 3, 3, 1, 1, 3, 3, 3), group_col = "b2")
  tt <- testing_from_records(core$raw, taugrid)
  test_methods <- c("Concurrent", "HARBOR", "HARBOR_Budget", "HARBOR_Split", "Commensurate", "Elastic")
  d <- tt[tt$Method %in% test_methods & tt$b2 %in% c(0, 0.5), ]
  d <- d[order(d$Delta, d$b2, match(d$Method, test_methods)), ]; d$Method <- method_label(d$Method)
  write_tabular(d[, c("Delta", "b2", "Method", "Reject2", "Reject2MCSE", "RejectSup", "RejectSupMCSE")], "tables/testing.tex",
                c("$\\Delta$", "$b_2$", "Method", "Two-sided rejection", "MCSE", "Superiority rejection", "MCSE"),
                digits = c(2, 1, 0, 3, 3, 3, 3), group_col = "Delta")
  invisible(tt)
}
write_small_control_tables <- function(sc) {
  s <- sc$summary
  m3 <- c("Concurrent", "HARBOR", "HARBOR_Split")
  d <- s[s$Scenario == "small_control" & s$Method %in% m3, ]; d <- d[order(d$n0, d$b2, match(d$Method, m3)), ]; d$Method <- method_label(d$Method)
  write_tabular(d[, c("n0", "b2", "Method", "Coverage", "CI_Length", "LengthRatio", "W_H", "ESS_var")], "tables/small_control.tex",
                c("$n_0$", "$b_2$", "Method", "Coverage", "CI length", "Length ratio", "$W_H$", "ESS$_{\\rm var}$"),
                digits = c(0, 1, 0, 3, 3, 3, 3, 1), group_col = "n0")
  role_order <- c("none", "bounds", "weights", "inference", "coupled", "oracle")
  p <- s[s$n0 %in% c(40, 150) & s$b2 == 0.5 & s$Method %in% c("HARBOR", "HARBOR_Split") &
           (s$Scenario %in% c("small_control", "cov_oracle") | grepl("_r0$", s$Scenario)), ]
  p$role <- sub(",.*$", "", p$Perturbation)
  p <- p[order(p$n0, match(p$role, role_order), p$Perturbation, p$Method), ]; p$Method <- method_label(p$Method)
  write_tabular(p[, c("n0", "b2", "Perturbation", "Method", "Coverage", "CoverageMCSE", "CI_Length", "W_H", "Bound1")],
                "tables/covariance_perturbation.tex",
                c("$n_0$", "$b_2$", "Perturbation", "Method", "Coverage", "MCSE", "CI length", "$W_H$", "Mean bound (source 1)"),
                digits = c(0, 1, 0, 0, 3, 3, 3, 3, 3), group_col = "n0")
  tt <- testing_from_records(sc$raw[sc$raw$Scenario == "small_control", ], c(0, 0.5))
  d <- tt[tt$Method %in% m3 & tt$b2 %in% c(0, 0.5), ]; d <- d[order(d$n0, d$Delta, d$b2, match(d$Method, m3)), ]; d$Method <- method_label(d$Method)
  write_tabular(d[, c("n0", "Delta", "b2", "Method", "Reject2", "Reject2MCSE", "RejectSup", "RejectSupMCSE")], "tables/testing_by_n0.tex",
                c("$n_0$", "$\\Delta$", "$b_2$", "Method", "Two-sided rejection", "MCSE", "Superiority rejection", "MCSE"),
                digits = c(0, 2, 1, 0, 3, 3, 3, 3), group_col = "n0")
  write_df_csv(tt, "tables/testing_by_n0.csv"); invisible(tt)
}

## ---------- Deterministic self test ------------------------------------------
self_test <- function() {
  ok <- TRUE
  chk <- function(cond, msg) { if (!isTRUE(cond)) { ok <<- FALSE; cat("FAIL:", msg, "\n") } else cat("pass:", msg, "\n") }
  chk(abs(cv_ak(0) - stats::qnorm(.975)) < 1e-10, "cv_ak(0) equals the normal quantile")
  c15 <- cv_ak(1.5); chk(abs(stats::pnorm(c15 - 1.5) - stats::pnorm(-c15 - 1.5) - .95) < 1e-8, "cv_ak solves the coverage equation")
  num <- (cv_ak(1 + 1e-5) - cv_ak(1 - 1e-5)) / 2e-5; chk(abs(num - tanh(cv_ak(1))) < 1e-5, "cv_ak'(t) = tanh(t cv_ak(t)) (Lemma S1)")
  Sig0 <- matrix(c(2, 0, 0, 1), 2, 2, dimnames = list(c("mu0c", "mu0_1"), c("mu0c", "mu0_1")))
  w <- harbor_weights(Sig0, 1); chk(abs(w["mu0_1"] - 2 / 4) < 1e-6 && abs(sum(w) - 1) < 1e-10, "QP matches the single-source closed form")
  SigF <- symmetrize(matrix(0.01 * c(1, 0, 0, 0, 1, .2, 0, .2, .5), 3, 3, dimnames = list(c("mu1", "mu0c", "mu0_1"), c("mu1", "mu0c", "mu0_1"))))
  wl <- harbor_weights_length(SigF, 0.05)
  chk(harbor_halfwidth(SigF, wl$w, .05) <= harbor_halfwidth(SigF, c(1, 0), .05) + 1e-10 && wl$gap < 1e-5,
      "length objective never exceeds concurrent-only and has a small duality gap")
  dat <- with_seed(777, gen_data(n_t = 80, n_c = 60, m = c(100, 120), b_src = c(0, 1)))
  b <- fit_base(dat$Xc, dat$A, dat$Yc, dat$hist_list, pi_t = dat$pi_t, outcome_formula = Y ~ 1, samp_formula = S ~ 1)
  expected <- c(stats::var(dat$Yc[dat$A == 1]) / 80, stats::var(dat$Yc[dat$A == 0]) / 60,
                stats::var(dat$hist_list[[1]]$Y) / 100, stats::var(dat$hist_list[[2]]$Y) / 120)
  chk(max(abs(diag(b$Sigma) - expected)) < 1e-7 && max(abs(b$Sigma - diag(diag(b$Sigma)))) < 1e-7,
      "intercept-only joint sandwich equals independent sample variances")
  bf <- fit_base(dat$Xc, dat$A, dat$Yc, dat$hist_list, pi_t = dat$pi_t)
  Hs <- harbor(bf, Cvec = c(1, 1)); Hd <- harbor_interval(bf, Hs$w, c(-1, -1), c(0, 0))
  chk(abs(Hd$Bbar - Hs$Bbar / 2) < 1e-10 && (Hd$hi - Hd$lo) <= (Hs$hi - Hs$lo) + 1e-9, "one-sided set halves the allowance and shortens the interval")
  H1 <- harbor(bf, z = 1); cc <- concurrent_result(bf)
  chk(abs(H1$Delta - cc$Delta) <= H1$Bbar + 1e-9, "borrowed estimate lies within its bias budget of the concurrent estimate")
  dat1 <- with_seed(778, gen_data(n_t = 80, n_c = 60, m = 150, b_src = 0, shift = list(c(.3, .2, 0, 0))))
  b1 <- fit_base(dat1$Xc, dat1$A, dat1$Yc, dat1$hist_list, pi_t = dat1$pi_t); cs <- conflict_stats(b1)
  Q <- b1$Sigma[c("mu0c", "mu0_1"), c("mu0c", "mu0_1")]; wpool <- (Q[1, 1] - Q[1, 2]) / cs$seb^2; T1 <- cs$bhat / cs$seb
  Hp <- harbor(b1, z = 1)
  if (Q[1, 2] < Q[1, 1] && Q[1, 2] <= Q[2, 2]) chk(abs(Hp$w["mu0_1"] - wpool / (1 + (abs(T1) + 1)^2)) < 1e-6, "data-driven weight matches the exact profile (Proposition 6)")
  parts <- fit_split(dat, 1 / 3)
  chk(is.na(parts$b1$mu["mu1"]) && parts$b2$n1 == 80 && parts$b1$n0 + parts$b2$n0 == 60, "pilot is control-only; inference sample keeps all treated patients")
  r1 <- analyze_all(dat); dat2 <- dat; dat2$Yc[dat2$A == 1L] <- dat2$Yc[dat2$A == 1L] + 3; r2 <- analyze_all(dat2)
  shift_ok <- all(vapply(names(r1$results), function(mm) { a <- r1$results[[mm]]; bb <- r2$results[[mm]]
  v <- c(bb$Estimate - a$Estimate, bb$Lower - a$Lower, bb$Upper - a$Upper, bb$LowerTest - a$LowerTest)
  all(abs(v[is.finite(v)] - 3) < 1e-6) }, logical(1)))
  chk(shift_ok && max(abs(r1$base$Sigma - r2$base$Sigma)) < 1e-8, "translation equivariance of every procedure (basis of the testing tables)")
  cp <- commensurate_normal(bf); el <- elastic_ttp(bf)
  chk(cp$lo < cp$Delta && cp$Delta < cp$hi && el$lo < el$Delta && el$Delta < el$hi, "commensurate and elastic intervals bracket their estimates")
  dl <- dl_pool(c(1, 1, 1), c(1, 1, 1)); chk(abs(dl$mean - 1) < 1e-10 && dl$tau2 == 0, "DL pool with equal inputs")
  if (ok) cat("self_test: all checks passed.\n") else cat("self_test: FAILURES above.\n")
  invisible(ok)
}

## ---------- Full output driver (no automatic execution) ----------------------
## run_sims  : core sweep + stored-fit studies -> Tables 2-5, S2, S3, S6, S7
## run_extra : small-control/perturbation, overlap, DR grid, curve -> Tables 6-8, S1, S5, S8
## run_ml    : cross-fitted random forests -> Table S4
## run_real  : ACTG 175 (week 20, week 96, compatible partitions, margins) -> Tables 9-10, S9-S10
make_all_outputs <- function(run_real = TRUE, run_sims = FALSE, run_extra = FALSE, run_ml = FALSE,
                             sim_n = 500, small_n = 500, check_n = 300, ml_n = 100, actg_partitions = 200, seed = 2026) {
  dir.create("tables", showWarnings = FALSE, recursive = TRUE)
  self_test(); utils::capture.output(utils::sessionInfo(), file = "tables/sessionInfo.txt")
  if (run_sims) {
    cat("\nCore conflict sweep (all methods; metrics and testing derived from the same replications).\n")
    core <- run_conflict_sweep(nsim = sim_n, seed = seed)
    saveRDS(core$fits, "tables/core_fits.rds"); write_df_csv(core$raw, "tables/core_records.csv")
    write_df_csv(core$summary, "tables/simulation_results.csv")
    write_df_csv(extract_sweep(core, c("HARBOR", "RobustMAP", "MAC", "BalanceWeight", "Commensurate", "Elastic", "TTP")), "tables/extended_results.csv")
    write_df_csv(extract_sweep(core, c("HARBOR", "HARBOR_Budget", "HARBOR_Split", "HARBOR_Length", "HARBOR_Effect")), "tables/metrics.csv")
    write_df_csv(extract_sweep(core, "HARBOR_Budget"), "tables/guaranteed_sweep.csv")
    write_df_csv(extract_sweep(core, c("HARBOR_Split", "Concurrent_Infer")), "tables/split_sweep.csv")
    write_df_csv(extract_sweep(core, c("Concurrent", "HARBOR", "HARBOR_Length")), "tables/length_sweep.csv")
    write_df_csv(write_primary_tables(core), "tables/testing.csv")
    zs <- run_z_sensitivity(core); write_df_csv(zs$summary, "tables/z_sensitivity.csv")
    write_tabular(zs$summary[, c("z", "Bias", "RMSE", "Coverage", "CoverageMCSE", "CI_Length", "W_H", "ESS_var")], "tables/z_sensitivity.tex",
                  c("$z_b$", "Bias", "RMSE", "Coverage", "MCSE", "CI length", "$W_H$", "ESS$_{\\rm var}$"), digits = c(1, 3, 3, 3, 3, 3, 3, 1))
    ob <- run_objectives(core); write_df_csv(ob$summary, "tables/objectives.csv")
    write_tabular(ob$summary[, c("b2", "Objective", "Bias", "RMSE", "Coverage", "CoverageMCSE", "CI_Length", "W_H")], "tables/objectives.tex",
                  c("$b_2$", "Objective", "Bias", "RMSE", "Coverage", "MCSE", "CI length", "$W_H$"), digits = c(1, 0, 3, 3, 3, 3, 3, 3), group_col = "b2")
    di <- run_directional(core); write_df_csv(di$summary, "tables/directional.csv")
    write_tabular(di$summary[, c("C", "b2", "Set", "Coverage", "CoverageMCSE", "CI_Length", "LengthRatio", "W_H")], "tables/directional.tex",
                  c("$C$", "$b_2$", "Set", "Coverage", "MCSE", "CI length", "Length ratio", "$W_H$"), digits = c(1, 1, 0, 3, 3, 3, 3, 3), group_col = "C")
    mi <- run_misspecified_bound(core); write_df_csv(mi$summary, "tables/misspecified_bound.csv")
    write_tabular(mi$summary[, c("C", "Bias", "RMSE", "Coverage", "CoverageMCSE", "CI_Length")], "tables/misspecified_bound.tex",
                  c("$C$", "Bias", "RMSE", "Coverage", "MCSE", "CI length"), digits = c(2, 3, 3, 3, 3, 3))
    print(core$summary[core$summary$Method %in% c("Concurrent", "HARBOR", "HARBOR_Budget", "HARBOR_Split"),
                       c("b2", "Method", "Coverage", "CI_Length", "W_H", "ESS_var", "LengthRatio", "FailureRate")])
  }
  if (run_extra) {
    cat("\nSmall concurrent control arms and covariance perturbation.\n")
    sc <- run_small_control_sim(small_n, seed + 600000L); save_bundle(sc, "small_control")
    write_df_csv(sc$summary[grepl("^cov_", sc$summary$Scenario), ], "tables/covariance_perturbation.csv"); write_small_control_tables(sc)
    cat("\nOverlap / positivity study.\n")
    ov <- run_overlap_sim(check_n, seed + 800000L); save_bundle(ov, "overlap_results")
    tex <- ov$summary; tex$Scenario <- c(overlap_ok = "Good overlap, no conflict", covariate_gap = "Covariate gap, no conflict",
                                         outcome_conflict = "No gap, outcome conflict")[tex$Scenario]
    write_tabular(tex[, c("Scenario", "Cov_Concurrent", "Cov_NaivePool", "Cov_HARBOR", "Cov_HARBOR_Split", "Mean_w_problem_source")],
                  "tables/overlap_results.tex", c("Scenario", "Concurrent", "Naive pool", "HARBOR", "HARBOR-Split", "Mean weight, problem source"),
                  digits = c(0, 3, 3, 3, 3, 3))
    cat("\nDouble-robustness grid.\n")
    dr <- run_dr_grid(check_n, seed = seed + 700000L); save_bundle(dr, "dr_grid")
    d <- dr$summary; d <- d[order(match(d$Method, c("HARBOR", "Concurrent")), d$outcome, d$sampling), ]; d$Method <- method_label(d$Method)
    write_tabular(d[, c("outcome", "sampling", "Method", "Bias", "RMSE", "Coverage", "CoverageMCSE", "CI_Length")], "tables/dr_grid.tex",
                  c("Outcome model", "Sampling model", "Method", "Bias", "RMSE", "Coverage", "MCSE", "CI length"), digits = c(0, 0, 0, 3, 3, 3, 3, 3))
    cat("\nSensitivity-curve table.\n"); print(make_curve_table(seed))
  }
  if (run_ml) {
    cat("\nCross-fitted random forests.\n")
    ml <- run_ml_check(ml_n, seed = seed + 1100000L); save_bundle(ml, "ml_check")
    d <- ml$summary; d <- d[order(d$b2, match(d$Method, c("HARBOR", "Concurrent"))), ]; d$Method <- method_label(d$Method)
    write_tabular(d[, c("b2", "Method", "Bias", "RMSE", "Coverage", "CoverageMCSE", "CI_Length")], "tables/ml_check.tex",
                  c("$b_2$", "Method", "Bias", "RMSE", "Coverage", "MCSE", "CI length"), digits = c(0, 0, 3, 3, 3, 3, 3), group_col = "b2")
  }
  if (run_real) {
    cat("\nACTG 175 analyses.\n")
    real20 <- run_real_data(seed, endpoint = "week20"); saveRDS(real20, "tables/actg175_results.rds")
    real96 <- run_real_data(seed, endpoint = "week96"); saveRDS(real96, "tables/actg175_week96.rds")
    rc <- run_actg_compatible(actg_partitions, seed + 1300000L); save_bundle(rc, "actg_compatible")
    m4 <- c("HARBOR", "HARBOR_Budget", "HARBOR_Split", "HARBOR_Length")
    d <- rc$summary[rc$summary$Method %in% m4, ]; d <- d[order(d$n0, match(d$Method, m4)), ]; d$Method <- method_label(d$Method)
    write_tabular(d[, c("n0", "Method", "W_H", "ESS_var", "VR_work", "LengthRatio", "FractionShorter")], "tables/actg_compatible.tex",
                  c("$n_0$", "Method", "$W_H$", "ESS$_{\\rm var}$", "VR$_\\Delta$", "Length ratio", "Fraction shorter"),
                  digits = c(0, 0, 3, 1, 3, 3, 3), group_col = "n0")
    rm <- run_actg_margin(seed = seed); write_df_csv(rm$table, "tables/actg_margin.csv")
    write_tabular(rm$table, "tables/actg_margin.tex", c("$C$", "Set", "Estimate", "Lower", "Upper", "$W_H$", "ESS$_{\\rm var}$", "Length ratio"),
                  digits = c(0, 0, 1, 1, 1, 3, 1, 3), group_col = "C")
  }
  utils::capture.output(utils::sessionInfo(), file = "tables/sessionInfo_final.txt")
  invisible(TRUE)
}

## ---------- Script-mode driver -----------------------------------------------
## Sourcing this file defines all functions and runs nothing heavy.
## Running it with `Rscript harbor.R` performs the deterministic self test and a
## short smoke test, then prints the reproduction instructions.
main <- function() {
  cat("\n==== HARBOR self test ====\n")
  ok <- self_test()
  if (!isTRUE(ok)) { cat("Self test FAILED; aborting.\n"); return(invisible(FALSE)) }
  cat("\n==== HARBOR smoke test (20 replications, b2 in {0, 1}) ====\n")
  smoke <- run_conflict_sweep(nsim = 20, bgrid = c(0, 1), seed = 2026)
  print(smoke$summary[smoke$summary$Method %in% c("Concurrent", "HARBOR", "HARBOR_Split"),
                      c("b2", "Method", "Coverage", "CI_Length", "W_H", "ESS_var",
                        "LengthRatio", "FailureRate")])
  cat("\nTo reproduce all outputs:\n  source('harbor.R')\n")
  cat("  make_all_outputs(run_sims = TRUE, run_extra = TRUE, run_ml = TRUE,\n")
  cat("                    run_real = TRUE, sim_n = 1000)\n")
  invisible(TRUE)
}
if (sys.nframe() == 0L) main()

