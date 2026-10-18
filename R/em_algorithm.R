# em_algorithm.R
# ---------------------------------------------------------------------------
# Classical EM algorithm for the COM-Poisson cure rate model with GG lifetimes.
#
# Latent-variable augmentation:
#   For each subject i, let Z_i >= 1 denote the (unobserved) number of active
#   competing causes given that at least one is active. The complete-data
#   likelihood factorises into a COM-Poisson-count piece and a lifetime piece.
#
# E-step: compute w_i^(k) = E[Z_i | y_i, delta_i, theta^(k)].
# M-step: maximise expected complete-data log-likelihood in (eta, phi) and
#         in the GG parameters (q, sigma, lambda), separately when possible.
#
# Shape parameters phi and q are known to produce flat likelihoods; the
# default strategy is profile likelihood over a grid for q and simultaneous
# Newton updates for the remaining parameters.
# ---------------------------------------------------------------------------

source("R/cure_model.R")

#' Fit the COM-Poisson / GG cure model by EM.
#' @param data data.frame with y, delta, and optional covariate columns.
#' @param init named list of starting values for eta, phi, q, sigma, lambda.
#' @param max_iter maximum EM iterations.
#' @param tol convergence tolerance on parameter sup-norm change.
#' @param q_grid optional grid of q values for profile likelihood.
#' @return list(params, loglik, iterations, converged).
em_cure <- function(data, init,
                    max_iter = 1000, tol = 1e-6,
                    q_grid = NULL, verbose = FALSE) {
  theta <- unlist(init)
  history <- matrix(NA_real_, nrow = max_iter, ncol = length(theta),
                    dimnames = list(NULL, names(theta)))

  for (k in seq_len(max_iter)) {
    # ---- E-step: posterior weights w_i^(k) ---------------------------------
    w <- e_step_weights(data, theta)

    # ---- M-step: update parameters -----------------------------------------
    theta_new <- m_step_update(data, w, theta, q_grid = q_grid)

    history[k, ] <- theta_new
    delta <- max(abs(theta_new - theta))
    theta <- theta_new
    if (verbose) message(sprintf("EM iter %d  delta=%.3e", k, delta))
    if (delta < tol) break
  }

  list(params     = theta,
       loglik     = loglik_cure(as.list(theta), data),
       iterations = k,
       converged  = (delta < tol),
       history    = history[seq_len(k), , drop = FALSE])
}

# --- E-step helpers ---------------------------------------------------------
e_step_weights <- function(data, theta) {
  # TODO: implement P(Z_i = m | y_i, delta_i, theta) and its posterior mean.
  rep(1, nrow(data))
}

# --- M-step helpers ---------------------------------------------------------
m_step_update <- function(data, weights, theta, q_grid = NULL) {
  # TODO: separate Q-function maximisation. If q_grid supplied, profile over q.
  theta
}
