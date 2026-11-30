#' @title Gradient Inflection Method for BFM Factor Number
#' @description Determines the optimal number of factors for BFM using gradient inflection point detection
#' with Beta residual correction and variance threshold filtering.
#'
#' @param X_tilde A centered numeric observation matrix.
#' @param max_R An integer specifying the maximum number of candidate factors (default = 10).
#'
#' @importFrom stats var
#' @importFrom MASS ginv
#' @export
#'
#' @return A list with the following components:
#' \describe{
#'   \item{opt_R}{Optimal number of factors selected by inflection point method.}
#'   \item{rre_values}{Beta-corrected relative reconstruction error for each factor number.}
#'   \item{inflection_points}{Detected inflection points from second derivative.}
#' }
#'
#' @examples
#' set.seed(123)
#' data <- matrix(rnorm(500), nrow = 100, ncol = 5)
#' X_tilde <- scale(data)
#' inflection_bfm(X_tilde = X_tilde, max_R = 10)
inflection_bfm <- function(X_tilde, max_R = 10) {
  n <- nrow(X_tilde)
  p <- ncol(X_tilde)
  
  # 安全限制：因子数不能超过变量数
  max_R <- min(max_R, p - 1)
  if (max_R < 1) stop("max_R must be at least 1")
  
  S <- (t(X_tilde) %*% X_tilde) / (n - 1)
  rre <- numeric(max_R)
  
  for (R in 1:max_R) {
    eig_res <- eigen(S)
    # 安全取特征向量，防止维度越界
    V_m <- eig_res$vectors[, 1:R, drop = FALSE]
    eig_vals <- pmax(eig_res$values[1:R], 1e-10) # 防止特征值为0/负
    Lambda_m <- diag(eig_vals)
    
    A_hat <- V_m %*% sqrt((n - 1) * Lambda_m)
    
    # 用广义逆替代 solve，避免奇异矩阵报错
    AtA_inv <- MASS::ginv(t(A_hat) %*% A_hat)
    F_hat <- X_tilde %*% A_hat %*% AtA_inv
    
    residuals <- X_tilde - F_hat %*% t(A_hat)
    
    # 计算误差范数（R内置，不依赖 matrixcalc）
    fro_res <- sqrt(sum(residuals^2))
    fro_X <- sqrt(sum(X_tilde^2))
    fro_X <- max(fro_X, 1e-8)
    raw_rre <- fro_res / fro_X
    
    # Beta 分布参数（鲁棒版，防止负数/分母0）
    mu_res <- mean(residuals)
    sigma2_res <- stats::var(as.vector(residuals))
    sigma2_res <- max(sigma2_res, 1e-8)
    
    denom <- (mu_res * (1 - mu_res) / sigma2_res) - 1
    denom <- max(denom, 1e-4)
    
    alpha_hat <- mu_res * denom
    beta_hat <- (1 - mu_res) * denom
    alpha_hat <- max(alpha_hat, 1e-4)
    beta_hat <- max(beta_hat, 1e-4)
    
    var_beta <- (alpha_hat * beta_hat) / 
      ((alpha_hat + beta_hat)^2 * (alpha_hat + beta_hat + 1))
    var_beta <- max(var_beta, 1e-12)
    sigma_beta <- sqrt(var_beta)
    
    # 修正 RRE
    rre[R] <- raw_rre * (sigma_beta / sqrt(sigma2_res))
  }
  
  # 一阶/二阶导数
  first_deriv <- diff(rre)
  second_deriv <- diff(first_deriv)
  
  # 安全检测拐点
  inflection_points <- integer(0)
  if (length(second_deriv) >= 1) {
    inflection_points <- which(diff(sign(second_deriv)) < 0) + 1
  }
  
  # 选择最优因子数
  if (length(inflection_points) == 0) {
    opt_R <- which.min(rre)
  } else {
    opt_R <- inflection_points[1]
  }
  
  # 阈值过滤（安全版）
  sigma_beta_threshold <- sqrt(2*3/((2+3)^2*(2+3+1)))
  valid_R <- which(rre < sigma_beta_threshold)
  
  if (length(valid_R) > 0) {
    opt_R <- max(valid_R)
  }
  
  return(list(
    opt_R = opt_R,
    rre_values = rre,
    inflection_points = inflection_points
  ))
}