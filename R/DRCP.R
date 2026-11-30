#' @title Distributed RCP for Dynamic Tensors (DRCP)
#' @description Performs distributed regularized CP decomposition adapted for
#' BFM. Each node initializes via PCA, sets adaptive L1/L2 penalties from the
#' initial residual moments, alternately optimizes the loadings and factors
#' until convergence, and the coordinator aggregates the local estimates.
#'
#' @param X_list A list of numeric data partition matrices \eqn{X_{I_k}}, each of
#' dimension \eqn{n_{I_k} \times p}.
#' @param m An integer specifying the number of factors.
#' @param max_iter An integer specifying the maximum number iterations (default = 20).
#' @param tol A numeric value specifying the convergence tolerance (default = 1e-6).
#'
#' @return A list with the following components:
#' \describe{
#'   \item{Abar}{Global loading matrix, average of local regularized loadings.}
#'   \item{Fbar}{Global regularized factor matrix, average of local regularized factors.}
#'   \item{Ahat}{List of local regularized loading matrices per partition.}
#'   \item{Fhat}{List of local regularized factor matrices per partition.}
#'   \item{lambda1}{Vector of adaptive L1 penalties (per partition).}
#'   \item{lambda2}{Vector of adaptive L2 penalties (per partition).}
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
#' res <- DRCP(X_list = X_list, m = 3)
#'
#' @export
DRCP <- function(X_list, m, max_iter = 20, tol = 1e-6) {
  K_n <- length(X_list)
  Ahat_list <- vector("list", K_n)
  Fhat_list <- vector("list", K_n)
  lambda1_vec <- numeric(K_n)
  lambda2_vec <- numeric(K_n)
  iters <- integer(K_n)
  conv_flags <- logical(K_n)
  
  for (k in seq_len(K_n)) {
    X_tilde <- scale(X_list[[k]], center = TRUE, scale = FALSE)
    n_k <- nrow(X_tilde)
    p <- ncol(X_tilde)
    S <- (t(X_tilde) %*% X_tilde) / (n_k - 1)
    eig_res <- eigen(S)
    V_m <- eig_res$vectors[, 1:m, drop = FALSE]
    Lambda_m <- diag(pmax(eig_res$values[1:m], 0))  
    Ahat <- V_m %*% sqrt((n_k - 1) * Lambda_m)
    Fhat <- X_tilde %*% Ahat %*% solve(t(Ahat) %*% Ahat)
    residuals_init <- X_tilde - Fhat %*% t(Ahat)
    mu_res <- mean(residuals_init)
    sigma2_res <- stats::var(as.vector(residuals_init))
    lambda1 <- sigma2_res
    lambda2 <- mean(residuals_init^2)
    lambda1_vec[k] <- lambda1
    lambda2_vec[k] <- lambda2
    iter <- 0
    conv <- FALSE
    while (!conv && iter < max_iter) {
      iter <- iter + 1
      A_prev <- Ahat
      F_prev <- Fhat
      obj_A <- function(A) {
        A_mat <- matrix(A, nrow = p, ncol = m)
        res <- matrixcalc::frobenius.norm(X_tilde - Fhat %*% t(A_mat))^2 +
          lambda1 * sum(abs(A_mat))
        return(res)
      }
      Ahat_vec <- stats::optim(as.vector(A_prev), obj_A, method = "L-BFGS-B")$par
      Ahat <- matrix(Ahat_vec, nrow = p, ncol = m)
      obj_F <- function(F) {
        F_mat <- matrix(F, nrow = n_k, ncol = m)
        res <- matrixcalc::frobenius.norm(X_tilde - F_mat %*% t(Ahat))^2 +
          lambda2 * sum(F_mat^2)
        return(res)
      }
      Fhat_vec <- stats::optim(as.vector(F_prev), obj_F, method = "L-BFGS-B")$par
      Fhat <- matrix(Fhat_vec, nrow = n_k, ncol = m)
      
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
  
  return(list(
    Abar = Abar,
    Fbar = Fbar,
    Ahat = Ahat_list,
    Fhat = Fhat_list,
    lambda1 = lambda1_vec,
    lambda2 = lambda2_vec,
    iters = iters,
    converged = conv_flags
  ))
}