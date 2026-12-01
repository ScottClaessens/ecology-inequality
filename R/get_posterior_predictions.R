#' Get posterior predictions for global spatial grid
#'
#' @param fit_data Data list used for fitted model
#' @param fit_draws_model Posterior draws from fitted model
#' @param grid_size Numeric. Grid size for predictions in decimal degrees 
#'   (default = 10).
#'
#' @returns Tibble of model predictions
#'
get_posterior_predictions <- function(fit_data, fit_draws_model, 
                                      grid_size = 10) {
  
  # get coordinates used in original model
  coord <- fit_data$coord[1, , ]
  
  # get new coordinates to predict
  d <- 
    expand_grid(
      longitude = seq(-180, 180, by = grid_size),
      latitude = seq(-90, 90, by = grid_size)
    ) |>
    mutate(
      xlon = longitude * pi / 180,
      xlat = latitude * pi / 180,
      x = (cos(xlat) * cos(xlon)) / 2,
      y = (cos(xlat) * sin(xlon)) / 2,
      z = sin(xlat) / 2
    )
  
  # prepare posterior predictions
  ndraws <- length(fit_draws_model$lp__)
  pred <- matrix(NA, nrow = ndraws, ncol = nrow(d))
  
  # get posterior draws
  draws <- as_draws_rvars(fit_draws_model)
  theta_gp <- draws_of(draws$theta_gp)
  sd_gp <- draws_of(draws$sd_gp)
  rho_gp <- draws_of(draws$rho_gp)
  
  # iterate over posterior draws
  for (i in seq_len(ndraws)) {
    pred[i, ] <- 
      predict_gaussian_process(
        coord     = coord,
        theta_gp  = theta_gp[i, 1, ],
        coord_new = as.matrix(d[, c("x", "y", "z")]), 
        sd_gp     = sd_gp[i, 1],
        rho_gp    = rho_gp[i, 1]
      )
  }
  
  # cleanup
  rm(fit_data, fit_draws_model, grid_size, coord, ndraws,
     draws, theta_gp, sd_gp, rho_gp)
  
  # return predicted values
  d |>
    dplyr::select(longitude, latitude) |>
    mutate(pred = lapply(seq_len(ncol(pred)), function(i) pred[, i]))
    
}
