#' @title K-Fold Cross Validation for BFM Factor Number
#' @description Determines the optimal number of factors for BFM using k-fold cross validation
#' with relative reconstruction error (RRE) and Beta residual outlier cleaning.
#'
#' @param X_tilde A centered numeric observation matrix.
#' @param max_R An integer specifying the maximum number of candidate factors (default = 10).
#' @param k An integer specifying the number of folds for cross validation (default = 5).
#'
#' @importFrom MASS ginv
#' @importFrom stats sd
#' @importFrom caret createFolds
#' @export
#'
#' @return A list with the following components:
#' \describe{
#'   \item{opt_R}{Optimal number of factors selected by k-fold CV.}
#'   \item{cv_rre_values}{Mean cross-validated RRE for each candidate factor number.}
#' }
#'
#' @examples
#' set.seed(123)
#' data <- matrix(rnorm(500), nrow = 100, ncol = 5)
#' X_tilde <- scale(data)
#' cv_bfm(X_tilde = X_tilde, max_R = 10, k = 5)
#'
cv_bfm <- function(X_tilde, max_R = 10, k = 5) {
  n <- nrow(X_tilde)
  p <- ncol(X_tilde)
  
  # 安全检查：防止因子数超过列数
  max_R <- min(max_R, p - 1)
  if (max_R < 1) stop("max_R must be at least 1")
  
  folds <- caret::createFolds(1:n, k = k, returnTrain = TRUE)
  cv_rre <- numeric(max_R)
  
  for (R in 1:max_R) {
    rre_fold <- numeric(k)
    for (i in 1:k) {
      
      train_idx <- folds[[i]]
      X_train <- X_tilde[train_idx, , drop = FALSE]
      X_test  <- X_tilde[-train_idx, , drop = FALSE]
      
      nt <- length(train_idx)
      S_train <- (t(X_train) %*% X_train) / (nt - 1)
      
      eig_res <- eigen(S_train)
      # 安全取前R个特征向量，防止维度错误
      V_m     <- eig_res$vectors[, 1:R, drop = FALSE]
      eig_vals <- eig_res$values[1:R]
      # 防止特征值为负/0
      eig_vals <- pmax(eig_vals, 1e-10)
      Lambda_m <- diag(eig_vals)
      
      A_hat <- V_m %*% sqrt((nt - 1) * Lambda_m)
      
      # 用广义逆替代 solve，避免奇异矩阵报错
      AtA_inv <- MASS::ginv(t(A_hat) %*% A_hat)
      F_hat_train <- X_train %*% A_hat %*% AtA_inv
      F_hat_test  <- X_test  %*% A_hat %*% AtA_inv
      
      residuals_test <- X_test - F_hat_test %*% t(A_hat)
      
      # 异常值清理（鲁棒版）
      residuals_flat <- as.vector(residuals_test)
      mu_r <- mean(residuals_flat)
      sd_r <- stats::sd(residuals_flat)
      sd_r <- max(sd_r, 1e-8) # 防止标准差为0
      
      out_idx <- abs(residuals_flat - mu_r) >= 3 * sd_r
      residuals_clean <- residuals_flat[!out_idx]
      
      if (length(residuals_clean) == 0) residuals_clean <- residuals_flat
      impute_val <- mean(residuals_clean)
      residuals_test[which(out_idx)] <- impute_val
      
      # 用内置 Frobenius 范数，不依赖 matrixcalc
      fro_res <- sqrt(sum(residuals_test^2))
      fro_X   <- sqrt(sum(X_test^2))
      fro_X   <- max(fro_X, 1e-8)
      rre_fold[i] <- fro_res / fro_X
    }
    cv_rre[R] <- mean(rre_fold)
  }
  
  opt_R <- which.min(cv_rre)
  return(list(
    opt_R = opt_R,
    cv_rre_values = cv_rre
  ))
}