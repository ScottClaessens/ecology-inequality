#' Plot posterior predictions on world map
#'
#' @param predictions Tibble of model predictions
#'
#' @returns A ggplot object
#'
plot_posterior_predictions <- function(predictions) {
  
  # plot predictions
  p <-
    ggplot() +
    geom_raster(
      data = predictions |>
        rowwise() |>
        mutate(pred = mean(pred)),
      mapping = aes(
        x = longitude,
        y = latitude,
        fill = pred
      )
    ) +
    geom_sf(
      data = ne_coastline(
        scale = "small",
        returnclass = "sf"
      ),
      fill = NA,
      colour = "black",
      linewidth = 0.2
    ) +
    geom_sf(
      data = ne_download(
        scale = "small",
        type = "ocean",
        category = "physical"
      ),
      fill = "white"
    ) +
    coord_sf(
      xlim = c(-160, 160),
      ylim = c(-50, 80)
    ) +
    scale_fill_viridis_c(
      name = "Optimal trait value"
    ) +
    theme_void() +
    theme(
      panel.background = element_rect(
        fill = "white"
      ),
      panel.border = element_rect(
        colour = "black",
        fill = NA,
        linewidth = 0.5
      ),
      plot.margin = margin(0, 5, 0, 5),
      legend.position = "bottom"
    )
  
  # cleanup
  rm(predictions)
  
  # save
  ggsave(
    filename = "plots/predictions.pdf",
    plot = p,
    height = 3.5,
    width = 6
  )
  
  # return
  p
  
}
