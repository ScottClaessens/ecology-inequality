#' Predict conditional mean values for Gaussian Process using new coordinates
#'
#' @param coord Matrix of x,y,z coordinates used in the fitted model
#' @param theta_gp Posterior draw of latent GP values from the fitted model
#' @param coord_new Matrix of new x,y,z coordinates to predict
#' @param sd_gp Posterior draw of the 'sd_gp' parameter from the fitted model
#' @param rho_gp Posterior draw of the 'rho_gp' parameter from the fitted model
#'
#' @returns Vector of predicted conditional mean values for new coordinates
#'
predict_gaussian_process <- function(coord, theta_gp, coord_new, 
                                     sd_gp, rho_gp) {
  
  # calculate squared distances between coordinates
  sq_dist <- function(A, B) {
    pmax(outer(rowSums(A^2), rowSums(B^2), "+") -
           2 * tcrossprod(A, B), 0)
  }
  
  # covariance kernel
  kernel <- function(A, B) {
    sd_gp^2 * exp(-sq_dist(A, B) / (2 * rho_gp^2))
  }
  
  # covariance kernel with original coordinates
  K <- kernel(coord, coord)
  diag(K) <- diag(K) + 1e-6
  
  # covariance kernel with new coordinates
  K_new <- kernel(coord_new, coord)
  
  # inverse covariance matrix
  K_inv <- chol2inv(chol(K))
  
  # return predicted mean
  drop(K_new %*% K_inv %*% theta_gp)
  
}
