#' Plot phylogenetic tree with ancestral states from fitted Stan model
#'
#' @param data Tibble of D-PLACE data
#' @param locations Tibble of location data
#' @param tree Tree multiphylo object
#' @param tree_id Indexes for trees
#' @param linking Dataset used to link glottocodes to societies
#' @param fit_summary_model Tibble of parameter summaries from fitted model
#'
#' @returns A ggplot object
#'
plot_tree <- function(data, locations, tree, tree_id, linking, 
                      fit_summary_model) {
  
  # get dataset
  data <- 
    data |> 
    dplyr::select(!glottocode) |>
    left_join(linking, by = "xd_id") |>
    filter(glottocode %in% unique(unlist(locations$descendants))) |> 
    drop_na(class_differentiation) |>
    dplyr::transmute(
      xd_id = xd_id,
      var = as.numeric(class_differentiation),
      var = ifelse(var %in% 3:5, 3, var),
      var = as.character(var)
    )
  
  ####################### slice sample for testing
  withr::with_seed(1, {
    data <- slice_sample(data, n = 150) # remove later!
  })
  
  # get pruned tree
  tree <- keep.tip.multiPhylo(tree[tree_id], tip = data$xd_id)
  
  # match data ordering to tree tip label ordering
  data <- data[match(tree[[1]]$tip.label, data$xd_id), ]
  
  # set row names for plot
  data <- as.data.frame(data)
  rownames(data) <- data$xd_id
  
  # get ancestral states
  eta <-
    fit_summary_model |>
    filter(str_starts(variable, "eta\\[1,")) |>
    transmute(
      node = 1:n(),
      eta = median
    )
  
  # plot first tree
  p <- 
    ggtree(
      tr = tree[[1]],
      layout = "circular",
      linewidth = 0.1
    ) %<+% 
    eta +
    geom_tree(aes(colour = eta)) +
    scale_colour_gradient(
      name = "Ancestral state",
      low = "grey90",
      high = "black"
    )
  
  # add data for class differentiation
  p <- 
    suppressMessages(
      gheatmap(
        p = p,
        data = data["var"],
        width = 0.05,
        colnames = FALSE,
        color = NA
      ) +
        scale_fill_brewer(
          name = "Class differentiation",
          type = "seq",
          palette = 7,
          guide = guide_legend(order = 1),
          labels = c(
            "No distinctions",
            "Wealth distinctions",
            "Stratification"
          )
        )
    )
  
  # cleanup
  rm(data, eta, fit_summary_model, locations, tree, tree_id)
  
  # save
  ggsave(
    plot = p,
    filename = "plots/tree.pdf",
    height = 10,
    width = 10
  )
  
  # return
  p
  
}
