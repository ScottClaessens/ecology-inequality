options(tidyverse.quiet = TRUE)
library(stantargets)
library(targets)
library(tarchetypes)
tar_option_set(
  packages = c("ape", "bayesplot", "cmdstanr", "ggtree", "phangorn",
               "posterior", "rnaturalearth", "tidyverse", "treeio")
)
tar_source()

# pipeline
list(

  # ─────────────────────────────────────────
  # Load D-PLACE data and phylogeny
  # ─────────────────────────────────────────

  # get data urls
  tar_target(
    dplace_data_url,
    paste0(
      "https://raw.githubusercontent.com/D-PLACE/dplace-cldf/",
      "6c2008c187a297d1955b41d8ae80d8e31d404f6c/cldf/data.csv"
    ),
    format = "url"
  ),
  tar_target(
    dplace_societies_url,
    paste0(
      "https://raw.githubusercontent.com/D-PLACE/dplace-cldf/",
      "6c2008c187a297d1955b41d8ae80d8e31d404f6c/cldf/societies.csv"
    ),
    format = "url"
  ),
  tar_target(
    glottolog_languages_url,
    paste0(
      "https://raw.githubusercontent.com/glottolog/glottolog-cldf/",
      "072ca0d0410039fb8b779be8fc165bac575d2cda/cldf/languages.csv"
    ),
    format = "url"
  ),

  # get tree file path
  tar_target(tree_file, "data/tree/dplace.nxs", format = "file"),

  # get world regions file path
  tar_target(world_regions_file, "data/world_regions/world_regions.csv",
             format = "file"),
  
  # get glottocode linking file path
  tar_target(linking_file, "data/tree/glotto2society_v2.dat", format = "file"),

  # load tree
  tar_target(tree, read.nexus(tree_file)),

  # load world regions
  tar_target(
    world_regions,
    read_csv(world_regions_file, show_col_types = FALSE)
  ),
  
  # load linking file
  tar_target(linking, load_glottocode_linking(linking_file)),

  # compute maximum clade credibility tree
  tar_target(mcc_tree, phangorn::mcc(tree)),

  # load dplace data
  tar_target(
    data,
    load_dplace_data(
      dplace_data_url, dplace_societies_url,
      glottolog_languages_url, mcc_tree, world_regions
    )
  ),
  
  # ─────────────────────────────────────────
  # Load location data
  # ─────────────────────────────────────────
  
  # get tree ids
  tar_target(tree_id, sample(seq_along(tree), size = 1, replace = FALSE)),
  
  # get locations file path
  tar_target(locations_file, "data/locations/edge6636-March-2023.trees",
             format = "file"),
  
  # load location data
  tar_target(locations, load_location_data(locations_file, tree_id)),
  
  # ─────────────────────────────────────────
  # Fit model
  # ─────────────────────────────────────────
  
  # create data list for stan
  tar_target(
    stan_data,
    create_stan_data_list(data, locations, tree, tree_id, linking)
  ),
  
  # fit model
  tar_stan_mcmc(
    fit,
    stan_files = "stan/model.stan",
    data = stan_data,
    parallel_chains = 4,
    adapt_delta = 0.95
  ),
  
  # ─────────────────────────────────────────
  # Plot model results
  # ─────────────────────────────────────────
  
  # plot predictive check
  tar_target(plot_pp_check, plot_predictive_check(fit_data, fit_draws_model)),
  
  # plot tree with ancestral states
  tar_target(
    plot_tree_states,
    plot_tree(data, locations, tree, tree_id, linking, fit_summary_model)
  ),
  
  # get model predictions
  tar_target(
    predictions,
    get_posterior_predictions(fit_data, fit_draws_model, grid_size = 5)
  ),
  
  # plot model predictions
  tar_target(plot_predictions, plot_posterior_predictions(predictions)),
  
  # ─────────────────────────────────────────
  # Session info
  # ─────────────────────────────────────────
  
  # write session info
  tar_target(
    sessionInfo,
    writeLines(capture.output(sessionInfo()), "sessionInfo.txt")
  )

)
