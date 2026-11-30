#' @title Distributed Iterative Residual Correction Principle (DIRCP)
#' @description Performs distributed iterative residual correction for BFM
#' with Beta moment-matching correction on each data partition, followed by
#' coordinator aggregation of the local estimates.
#'
#' @param X_list A list of numeric data partition matrices \eqn{X_{I_k}}, each of
#'   dimension \eqn{n_{I_k} \times p}.
#' @param m An integer specifying the number of factors.
#' @param max_iter An integer specifying the maximum number of iterations (default = 20).
#' @param tol A numeric value specifying the convergence tolerance (default = 1e-6).
#'
#' @return A list with the following components:
#' \describe{
#'   \item{Abar}{Global loading matrix, average of local corrected loadings.}
#'   \item{Fbar}{Global factor matrix, average of local corrected factors.}
#'   \item{Ahat}{List of local corrected loading matrices per partition.}
#'   \item{Fhat}{List of local corrected factor matrices per partition.}
#'   \item{iters}{Number of iterations completed per partition.}
#'   \item{converged}{Logical convergence indicator per partition.}
#'   \item{A_hat}{Alias for Abar (for plotting compatibility).}
#'   \item{D_hat}{Estimated diagonal error covariance matrix.}
#' }
#'
#' @examples
#' set.seed(123)
#' X_list <- list(
#'   matrix(rnorm(500), nrow = 100, ncol = 5),
#'   matrix(rnorm(500), nrow = 100, ncol = 5)
#' )
#' res <- DIRCP(X_list = X_list, m = 3)
#'
#' @export
DIRCP <- function(X_list, m, max_iter = 20, tol = 1e-6) {
  K_n <- length(X_list)
  p <- ncol(X_list[[1]])
  if (m > p) stop("m cannot exceed the number of columns (p) in X_list.")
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
    iter <- 0
    conv <- FALSE
    while (!conv && iter < max_iter) {
      iter <- iter + 1
      A_prev <- Ahat
      F_prev <- Fhat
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
      Fhat <- F_prev * S_beta / S_epsilon
      
      delta <- matrixcalc::frobenius.norm(Ahat - A_prev) +
        matrixcalc::frobenius.norm(Fhat - F_prev)
      if (delta < tol) conv <- TRUE
    }
    
    Ahat_list[[k]] <- Ahat
    Fhat_list[[k]] <- Fhat
    iters[k] <- iter
    conv_flags[k] <- conv
  }
  Abar <- Reduce(`+`, Ahat_list) / K_n
  Fbar <- Reduce(`+`, Fhat_list) / K_n
  X_all <- do.call(rbind, X_list)                      
  X_all_c <- scale(X_all, center = TRUE, scale = FALSE)
  F_all <- X_all_c %*% Abar %*% solve(t(Abar) %*% Abar)  
  E_all <- X_all_c - F_all %*% t(Abar)                 
  Sigma_hat <- crossprod(E_all) / (nrow(E_all) - 1)
  D_hat <- diag(diag(Sigma_hat))                        

  return(list(
    Abar = Abar,
    Fbar = Fbar,
    Ahat = Ahat_list,
    Fhat = Fhat_list,
    iters = iters,
    converged = conv_flags,
    A_hat = Abar,    
    D_hat = D_hat     
  ))
}