#' @title Determine Factor Number m
#' @description Determines the number of factors using eigenvalue ratios and Beta moment constraints
#' on a centered observation matrix.
#'
#' @param X_tilde A centered numeric observation matrix.
#' @param alpha_level A numeric value specifying the significance level (default = 0.05).
#'
#' @return A list with the following components:
#' \describe{
#'   \item{m}{Estimated number of factors.}
#'   \item{tau}{Beta moment constraint threshold value.}
#'   \item{er}{Eigenvalue ratios for all consecutive eigenvalue pairs.}
#'   \item{eig_vals}{Eigenvalues of the sample covariance matrix.}
#' }
#'
#' @examples
#' set.seed(123)
#' X <- matrix(rnorm(500), nrow = 100, ncol = 5)
#' X_tilde <- scale(X)
#' algorithm1_determine_m(X_tilde = X_tilde, alpha_level = 0.05)
#'
#' @export
algorithm1_determine_m <- function(X_tilde, alpha_level = 0.05) {
  n <- nrow(X_tilde)
  p <- ncol(X_tilde)
  
  # Sample covariance matrix
  S <- (t(X_tilde)%*% X_tilde) / (n - 1)
  
  # Eigenvalue decomposition
  eig_res <- eigen(S)
  eig_vals <- eig_res$values
  eig_vecs <- eig_res$vectors
  
  # Calculate Eigenvalue Ratios (ER_k)
  er <- numeric(p - 1)
  for (k in 1:(p-1)) {
    er[k] <- eig_vals[k] / eig_vals[k+1]
  }
  
  # Calculate Beta moment constraint threshold (tau)
  m_init <- which.max(er)
  V_m_init <- eig_vecs[, 1:m_init]
  Lambda_m_init <- diag(eig_vals[1:m_init])
  A_init <- V_m_init %*% sqrt((n - 1) * Lambda_m_init)
  F_init <- X_tilde %*% A_init %*% solve(t(A_init) %*% A_init)
  residuals_init <- X_tilde - F_init %*% t(A_init)
  
  mu_res <- mean(residuals_init)
  sigma2_res <- stats::var(as.vector(residuals_init))
  # Avoid division by zero
  sigma2_res <- ifelse(sigma2_res < 1e-8, 1e-8, sigma2_res)
  
  alpha_hat <- mu_res * (mu_res * (1 - mu_res) / sigma2_res - 1)
  beta_hat <- (1 - mu_res) * (mu_res * (1 - mu_res) / sigma2_res - 1)
  alpha_hat <- ifelse(alpha_hat <= 0, 2, alpha_hat)
  beta_hat <- ifelse(beta_hat <= 0, 3, beta_hat)
  
  var_beta <- (alpha_hat * beta_hat) / 
    ((alpha_hat + beta_hat)^2 * (alpha_hat + beta_hat + 1))
  tau <- var_beta * n
  
  # Determine valid k and final m
  valid_k <- which(eig_vals > tau)
  if (length(valid_k) == 0) valid_k <- 1:p
  
  er_valid <- er[valid_k[-length(valid_k)]] # Remove last NA index
  if (length(er_valid) == 0) {
    m <- 1
  } else {
    m <- valid_k[which.max(er_valid)]
  }
  
  return(list(m = m, tau = tau, er = er, eig_vals = eig_vals))
}