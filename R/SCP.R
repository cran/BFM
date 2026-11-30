#' @title Static CP + Temporal Smoothing for BFM
#' @description Estimates BFM loading and factor matrices using static CP decomposition
#' with batch processing and LOESS temporal smoothing, adjusted by Beta error constraints.
#'
#' @param X_tilde A centered numeric observation matrix.
#' @param m An integer specifying the number of factors.
#' @importFrom stats var loess
#' @importFrom MASS ginv
#' @export
#'
#' @return A list with the following components:
#' \describe{
#'   \item{Ahat}{Global estimated loading matrix after batch averaging.}
#'   \item{Fhat}{Global smoothed factor matrix with temporal smoothing.}
#'   \item{smooth_weights}{Smoothed weights from LOESS smoothing with Beta correction.}
#' }
#'
#' @examples
#' set.seed(123)
#' data <- matrix(rnorm(500), nrow = 100, ncol = 5)
#' X_tilde <- scale(data)
#' SCP(X_tilde = X_tilde, m = 3)
SCP <- function(X_tilde, m) {
  n <- nrow(X_tilde)
  p <- ncol(X_tilde)
  
  batch_size <- 20
  n_batches  <- ceiling(n / batch_size)
  A_batches  <- list()
  F_batches  <- list()
  
  for (b in 1:n_batches) {
    start_idx <- (b-1)*batch_size + 1
    end_idx   <- min(b*batch_size, n)
    X_batch   <- X_tilde[start_idx:end_idx, , drop = FALSE]
    nb        <- nrow(X_batch)
    
    S_batch   <- (t(X_batch) %*% X_batch) / max(nb - 1, 1)
    eig_res   <- eigen(S_batch, symmetric = TRUE)
    eig_vals  <- pmax(eig_res$values[1:m], 1e-10)
    V_m       <- eig_res$vectors[, 1:m, drop = FALSE]
    Lambda_m  <- diag(eig_vals, nrow = m)
    Ahat     <- V_m %*% sqrt((nb - 1) * Lambda_m)
    
    AtA_inv   <- MASS::ginv(t(Ahat) %*% Ahat)
    Fhat     <- X_batch %*% Ahat %*% AtA_inv
    
    A_batches[[b]] <- Ahat
    F_batches[[b]] <- Fhat
  }
 
  F_all <- do.call(rbind, F_batches)  
  smooth_weights <- matrix(NA, nrow = n, ncol = m)
  for (j in 1:m) {
    f_j <- as.vector(F_all[, j])
    time <- seq_len(n)
    span_j <- max(0.75, 5 / n)
    
    smooth_fit <- tryCatch(
      loess(f_j ~ time, span = span_j),
      error = function(e) NULL
    )
    
    if (!is.null(smooth_fit)) {
      smooth_weights[, j] <- smooth_fit$fitted
    } else {
      smooth_weights[, j] <- f_j 
    }
  }
  residuals_batch <- lapply(1:n_batches, function(b) {
    start_idx <- (b-1)*batch_size + 1
    end_idx   <- min(b*batch_size, n)
    X_batch <- X_tilde[start_idx:end_idx, , drop = FALSE]
    X_batch - F_batches[[b]] %*% t(A_batches[[b]])
  })
  
  all_residuals <- unlist(residuals_batch)
  sigma2_res <- max(var(all_residuals, na.rm = TRUE), 1e-10)
  beta_sd <- sqrt(6 / 125)
  correction_factor <- beta_sd / sqrt(sigma2_res)
  
  smooth_weights <- as.matrix(smooth_weights) * correction_factor
  A_array <- array(unlist(A_batches), dim = c(p, m, n_batches))
  Ahat_global <- apply(A_array, c(1, 2), mean)
  Fhat_global <- smooth_weights[, 1:m, drop = FALSE]
  
  return(list(
    Ahat = Ahat_global,
    Fhat = Fhat_global,
    smooth_weights = smooth_weights
  ))
}
