#' @title T-CPIC Method for BFM Factor Number Determination
#' @description Determines the optimal number of factors for BFM using the T-CPIC criterion
#' with Beta error variance weighting on a centered numeric observation matrix.
#'
#' @param X_tilde A centered numeric observation matrix.
#' @param max_R An integer specifying the maximum number of candidate factors (default = 10).
#' @importFrom MASS ginv
#' @export
#'
#' @return A list with the following components:
#' \describe{
#'   \item{opt_R}{Optimal number of factors selected by T-CPIC criterion.}
#'   \item{t_cpic_values}{T-CPIC values for all candidate factor numbers.}
#'   \item{rre_values}{Relative reconstruction error (RRE) values for all candidate factor numbers.}
#' }
#'
#' @examples
#' set.seed(123)
#' data <- matrix(rnorm(500), nrow = 100, ncol = 5)
#' X_tilde <- scale(data)
#' tcpic_bfm(X_tilde = X_tilde, max_R = 10)
tcpic_bfm <- function(X_tilde, max_R = 10) {
  n <- nrow(X_tilde)
  p <- ncol(X_tilde)
  
  # 安全限制：因子数不能超过变量数
  max_R <- min(max_R, p - 1)
  if (max_R < 1) stop("max_R must be at least 1")
  
  S <- (t(X_tilde) %*% X_tilde) / (n - 1)
  eig_res <- eigen(S)
  eig_vals <- pmax(eig_res$values, 1e-10) # 防止特征值为0/负数
  
  # 权重计算（安全版，防止分母为0）
  if(max_R >= length(eig_vals)) max_R <- length(eig_vals)-1
  mean_eig <- max(mean(eig_vals[1:max_R]), 1e-10)
  w <- (eig_vals[max_R] / mean_eig)
  
  t_cpic <- numeric(max_R)
  rre    <- numeric(max_R)
  
  for (R in 1:max_R) {
    # 安全取特征向量
    V_m <- eig_res$vectors[, 1:R, drop = FALSE]
    eig_vals_R <- pmax(eig_vals[1:R], 1e-10)
    Lambda_m <- diag(eig_vals_R)
    
    A_hat <- V_m %*% sqrt((n - 1) * Lambda_m)
    
    # 用广义逆彻底解决奇异矩阵报错
    AtA_inv <- MASS::ginv(t(A_hat) %*% A_hat)
    F_hat   <- X_tilde %*% A_hat %*% AtA_inv
    
    residuals <- X_tilde - F_hat %*% t(A_hat)
    
    # 内置 Frobenius 范数，不依赖 matrixcalc
    fro_res <- sqrt(sum(residuals^2))
    fro_X   <- sqrt(sum(X_tilde^2))
    fro_X   <- max(fro_X, 1e-8)
    rre[R]  <- fro_res / fro_X
    rre[R]  <- max(rre[R], 1e-8) # 防止 log(0)
    
    # T-CPIC 准则
    penalty <- R * log(n + p) / n * w
    t_cpic[R] <- log(rre[R]) + penalty
  }
  
  opt_R <- which.min(t_cpic)
  return(list(
    opt_R        = opt_R,
    t_cpic_values = t_cpic,
    rre_values    = rre
  ))
}