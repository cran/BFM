#' @title Distributed GCP for Dynamic Tensors (DGCP)
#' @description Performs distributed Gaussian process dynamic CP decomposition
#' adapted for BFM. Each node initializes via PCA, smooths the factor series
#' with a Beta error constrained kernel, calibrates the loadings by Beta
#' moment matching, and the coordinator aggregates the local estimates.
#'
#' @param X_list A list of numeric data partition matrices X_{I_k}, each of
#'   dimension n_{I_k} x p.
#' @param m An integer specifying the number of factors.
#' @param tau A numeric regularization parameter for the local kernel matrix
#'   (default = 1e-6).
#' @param max_iter An integer specifying the maximum number of iterations
#'   (default = 1). Set to a larger value to repeat the smoothing and
#'   calibration steps until convergence.
#' @param tol A numeric value specifying the convergence tolerance (default = 1e-6).
#' @param X_list A list of numeric data partition matrices \eqn{X_{I_k}}, each of dimension \eqn{n_{I_k}} × p.
#'
#' @return A list with the following components:
#' \describe{
#'   \item{Abar}{Global loading matrix, average of local calibrated loadings.}
#'   \item{Fbar}{Global dynamic factor matrix, average of local calibrated factors.}
#'   \item{Ahat}{List of local calibrated loading matrices per partition.}
#'   \item{Fhat}{List of local calibrated factor matrices per partition.}
#'   \item{iters}{Number of iterations completed per partition.}
#'   \item{converged}{Logical convergence indicator per partition.}
#' }
#'
#' @examples
#' set.seed(123)
#' X_list <- list(
#'   matrix(rnorm(500), nrow = 100, ncol = 5),
#'   matrix(rnorm(500), nrow = 100, ncol = 5)
#' )
#' res <- DGCP(X_list = X_list, m = 3)
#'
#' @export
DGCP <- function(X_list, m, tau = 1e-6, max_iter = 1, tol = 1e-6) {
  K_n <- length(X_list)
  Ahat_list <- vector("list", K_n)
  Fhat_list <- vector("list", K_n)
  iters <- integer(K_n)
  conv_flags <- logical(K_n)
  
  for (k in seq_len(K_n)) {
    X_tilde <- scale(X_list[[k]], center = TRUE, scale = FALSE)
    n_k <- nrow(X_tilde)
    S <- (t(X_tilde) %*% X_tilde) / (n_k - 1)
    eig_res <- eigen(S)
    V_m <- eig_res$vectors[, 1:m, drop = FALSE]
    Lambda_m <- diag(pmax(eig_res$values[1:m], 0))  
    Ahat <- V_m %*% sqrt((n_k - 1) * Lambda_m)
    Fhat <- X_tilde %*% Ahat %*% solve(t(Ahat) %*% Ahat)
    beta_kernel <- function(x, y, sigma_beta = sqrt(2*3/((2+3)^2*(2+3+1))), l = 1) {
      sigma_beta^2 * exp(-(x - y)^2 / (2 * l^2))
    }
    K_tilde <- outer(1:n_k, 1:n_k, beta_kernel)
    K <- K_tilde + tau * diag(n_k)
    K_inv <- solve(K)
    
    iter <- 0
    conv <- FALSE
    while (!conv && iter < max_iter) {
      iter <- iter + 1
      A_prev <- Ahat
      F_prev <- Fhat
      for (j in 1:m) {
        F_tilde_j <- t(Ahat[, j]) %*% t(X_tilde)
        Fhat[, j] <- K_tilde %*% K_inv %*% t(F_tilde_j)
      }
      residuals <- X_tilde - Fhat %*% t(Ahat)
      mu_res <- mean(residuals)
      sigma2_res <- stats::var(as.vector(residuals))
      alpha_hat <- mu_res * (mu_res * (1 - mu_res) / sigma2_res - 1)
      alpha_hat <- ifelse(alpha_hat <= 0, 2, alpha_hat)
      beta_hat <- (1 - mu_res) * (mu_res * (1 - mu_res) / sigma2_res - 1)
      beta_hat <- ifelse(beta_hat <= 0, 3, beta_hat)
      S_beta <- sqrt(alpha_hat * beta_hat /
                       ((alpha_hat + beta_hat)^2 * (alpha_hat + beta_hat + 1)))
      S_epsilon <- sqrt(sigma2_res)
      Ahat <- A_prev * S_beta / S_epsilon
      Fhat <- X_tilde %*% Ahat %*% solve(t(Ahat) %*% Ahat)
      delta <- matrixcalc::frobenius.norm(Ahat - A_prev) + matrixcalc::frobenius.norm(Fhat - F_prev)
      if (delta < tol) conv <- TRUE
    }
    
    Ahat_list[[k]] <- Ahat
    Fhat_list[[k]] <- Fhat
    iters[k] <- iter
    conv_flags[k] <- conv
  }
  Abar <- Reduce(`+`, Ahat_list) / K_n
  Fbar <- Reduce(`+`, Fhat_list) / K_n
  
  return(list(
    Abar = Abar,
    Fbar = Fbar,
    Ahat = Ahat_list,
    Fhat = Fhat_list,
    iters = iters,
    converged = conv_flags
  ))
}