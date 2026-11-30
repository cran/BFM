#' @title Distributed SCP with Temporal Smoothing (DSCP)
#' @description Performs distributed static CP decomposition with temporal
#' smoothing adapted for BFM. Each node centers its block, partitions it into
#' pseudo-time batches, applies static CP per batch, corrects with Beta
#' moment matching, smooths the averaged factor series with LOESS, and the
#' coordinator aggregates the local estimates.
#'
#' @param X_list A list of numeric data partition matrices \eqn{X_{I_k}}, each of
#' dimension \eqn{n_{I_k} \times p}.
#' @param m An integer specifying the number of factors.
#' @param batch_size An integer specifying the fixed pseudo-time batch size (default = 20).
#' @param A_true True global loading matrix (p x m), for evaluation & plotting, default NULL
#' @param F_true True global factor matrix (n x m), for evaluation & plotting, default NULL
#' @param plot Logical, whether to generate ggplot figures (only if A_true,F_true supplied)
#'
#' @importFrom stats var loess
#' @importFrom MASS ginv
#' @importFrom matrixcalc frobenius.norm
#' @importFrom ggplot2 ggplot aes geom_line geom_point facet_wrap labs theme_bw scale_color_manual
#' @importFrom tidyr pivot_longer
#' @export
#'
#' @return A list with the following components:
#' \describe{
#'   \item{Abar}{Global loading matrix, average of local batch-averaged loadings.}
#'   \item{Fbar}{Global smoothed factor matrix, average of local calibrated factors.}
#'   \item{Ahat}{List of local loading matrices per partition.}
#'   \item{Fhat}{List of local smoothed factor matrices per partition.}
#'   \item{r}{Vector of local Beta calibration ratios (per partition).}
#'   \item{MSEA}{Mean squared error for global loading matrix (if A_true supplied)}
#'   \item{MSED}{Mean squared error for global factor matrix (if F_true supplied)}
#'   \item{figs}{List of ggplot objects: factor_global, loading_scatter, local_factor_compare}
#' }
#'
#' @examples
#' \dontrun{
#' set.seed(123)
#' n <- 200; p <- 6; m <- 3
#' A_true <- matrix(rnorm(p*m), nrow = p, ncol = m)
#' F_true <- matrix(rnorm(n*m), nrow = n, ncol = m)
#' epsilon <- matrix(rbeta(n*p, 2, 3)-0.5, nrow=n, ncol=p)
#' X <- F_true %*% t(A_true) + epsilon
#' # split into K=2 nodes
#' X_list <- list(X[1:100, ], X[101:200, ])
#' res <- DSCP(X_list = X_list, m = 3, batch_size = 20,
#'             A_true = A_true, F_true = F_true, plot = TRUE)
#' res$MSEA
#' res$MSED
#' res$figs$p_global_F
#' }
DSCP <- function(X_list,
                 m,
                 batch_size = 20,
                 A_true = NULL,
                 F_true = NULL,
                 plot = TRUE) {
  K_n <- length(X_list)
  Ahat_list <- vector("list", K_n)
  Fhat_list <- vector("list", K_n)
  r_vec <- numeric(K_n)
  
  for (k in seq_len(K_n)) {
    X_tilde <- scale(X_list[[k]], center = TRUE, scale = FALSE)
    n_k <- nrow(X_tilde)
    p <- ncol(X_tilde)
    n_batches <- ceiling(n_k / batch_size)
    A_batches <- vector("list", n_batches)
    F_batches <- vector("list", n_batches)
    S_beta_vec <- numeric(n_batches)
    S_epsilon_vec <- numeric(n_batches)
    for (b in seq_len(n_batches)) {
      start_idx <- (b - 1) * batch_size + 1
      end_idx <- min(b * batch_size, n_k)
      X_batch <- X_tilde[start_idx:end_idx, , drop = FALSE]
      nb <- nrow(X_batch)
      S_batch <- (t(X_batch) %*% X_batch) / max(nb - 1, 1)
      eig_res <- eigen(S_batch, symmetric = TRUE)
      eig_vals <- pmax(eig_res$values[1:m], 1e-10)
      V_m <- eig_res$vectors[, 1:m, drop = FALSE]
      Lambda_m <- diag(eig_vals, nrow = m)
      Ahat_b <- V_m %*% sqrt((nb - 1) * Lambda_m)
      Fhat_b <- X_batch %*% Ahat_b %*% MASS::ginv(t(Ahat_b) %*% Ahat_b)
      residuals_b <- X_batch - Fhat_b %*% t(Ahat_b)
      mu_res <- mean(residuals_b)
      sigma2_res <- max(stats::var(as.vector(residuals_b)), 1e-10)
      alpha_hat <- mu_res * (mu_res * (1 - mu_res) / sigma2_res - 1)
      alpha_hat <- ifelse(alpha_hat <= 0, 2, alpha_hat)
      beta_hat <- (1 - mu_res) * (mu_res * (1 - mu_res) / sigma2_res - 1)
      beta_hat <- ifelse(beta_hat <= 0, 3, beta_hat)
      S_beta_vec[b] <- sqrt(alpha_hat * beta_hat /
                              ((alpha_hat + beta_hat)^2 * (alpha_hat + beta_hat + 1)))
      S_epsilon_vec[b] <- sqrt(sigma2_res)
      
      A_batches[[b]] <- Ahat_b
      F_batches[[b]] <- Fhat_b
    }
    f_k <- Reduce(`+`, F_batches) / n_batches
    n_f <- nrow(f_k)
    time <- seq_len(n_f)
    span_k <- max(0.75, 5 / n_f)
    f_smooth <- matrix(NA, nrow = n_f, ncol = m)
    for (j in 1:m) {
      f_j <- as.vector(f_k[, j])
      smooth_fit <- tryCatch(
        loess(f_j ~ time, span = span_k),
        error = function(e) NULL
      )
      f_smooth[, j] <- if (!is.null(smooth_fit)) smooth_fit$fitted else f_j
    }
    A_array <- array(unlist(A_batches), dim = c(p, m, n_batches))
    Ahat_k <- apply(A_array, c(1, 2), mean)
    r_k <- mean(S_beta_vec / S_epsilon_vec)
    Fhat_k <- r_k * f_smooth
    Ahat_list[[k]] <- Ahat_k
    Fhat_list[[k]] <- Fhat_k
    r_vec[k] <- r_k
  }
  Abar <- Reduce(`+`, Ahat_list) / K_n
  Fbar <- Reduce(`+`, Fhat_list) / K_n
  
  out <- list(
    Abar = Abar,
    Fbar = Fbar,
    Ahat = Ahat_list,
    Fhat = Fhat_list,
    r = r_vec
  )
  return(out)
}
