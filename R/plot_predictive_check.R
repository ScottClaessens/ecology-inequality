#' Plot predictive check from Stan model
#'
#' @param fit_data Data used for fitted model
#' @param fit_draws_model Draws from fitted model
#'
#' @returns A ggplot object
#'
plot_predictive_check <- function(fit_data, fit_draws_model) {
  
  # get draws
  draws <- posterior::as_draws_rvars(fit_draws_model)
  
  # use yrep for first tree
  yrep <- posterior::draws_of(draws$yrep)[, 1, ]
  
  # get outcome variable
  y <- fit_data$y
  
  # cleanup
  rm(fit_data, fit_draws_model, draws)
  
  # plot
  p <-
    suppressMessages(
      bayesplot::ppc_bars(
        y = y,
        yrep = yrep
      ) +
        scale_x_continuous(
          name = "Class differentiation",
          breaks = 1:3,
          labels = c(
            "No distinctions",
            "Wealth distinctions",
            "Stratification"
          )
        ) 
    )
  
  # cleanup
  rm(yrep, y)
  
  # save
  ggsave(
    plot = p,
    file = "plots/pp_check.pdf",
    height = 4,
    width = 5
  )
  
  # return
  p
  
}
