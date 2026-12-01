#' Create data list for Stan model
#'
#' @param data Tibble of D-PLACE data
#' @param locations Tibble of location data
#' @param tree Tree multiphylo object
#' @param tree_id Indexes for trees
#' @param linking Dataset used to link glottocodes to societies
#'
#' @returns Named list
#'
create_stan_data_list <- function(data, locations, tree, tree_id, linking) {
 
  # link glottocodes to societies following the same linking
  # process that was used to create the dplace tree
  data <-
    data |>
    dplyr::select(!glottocode) |>
    left_join(linking, by = "xd_id")
  
  # keep only societies with glottocodes in global tree
  glottocodes <- unique(unlist(locations$descendants))
  data <- filter(data, glottocode %in% glottocodes)
  
  # keep only societies with observed data
  data <- drop_na(data, class_differentiation)
  
  ####################### slice sample for testing
  withr::with_seed(1, {
    data <- slice_sample(data, n = 250) # remove later!
  })
  
  # get sample of trees
  tree <- keep.tip.multiPhylo(tree[tree_id], tip = data$xd_id)
  
  # match data ordering to tree tip label ordering
  data <- data[match(tree[[1]]$tip.label, data$xd_id), ]
  
  # get number of trees
  n_tree <- length(tree)
  
  # get number of segments in trees
  n_seg <- length(ape::node.depth(tree[[1]]))
  
  # initialise variables for stan
  stan_node_seq <- matrix(NA, n_tree, n_seg)
  stan_parent <- matrix(NA, n_tree, n_seg)
  stan_ts <- matrix(NA, n_tree, n_seg)
  stan_coord <- array(NA, c(nrow(stan_node_seq), ncol(stan_node_seq), 3))
  
  # get maximum node depth across all trees
  max_depth <- max(unlist(lapply(tree, \(x) ape::node.depth.edgelength(x))))
  
  # loop over phylogenetic trees
  for (t in seq_along(tree)) {
    
    # cut up tree into segments
    times <- ape::node.depth.edgelength(tree[[t]])
    
    # line up date of each node with the split points in the tree
    split_points <- sort(unique(times))
    node_time <- match(times, split_points)
    
    # create a sequence of nodes, respecting temporal order
    node_seq <- seq(from = 1, to = length(node_time))
    node_seq <- node_seq[order(node_time)]
    
    # find the "parent" node for each node and tip of the tree
    parent <- phangorn::Ancestors(tree[[t]], node_seq, type = "parent")
    
    # parent time indicates amount of time since the parent node
    parent_time <- rep(NA, length(node_seq))
    parent_time[1] <- -99 # placeholder for ancestral state
    for (i in 2:length(parent_time)) {
      parent_time[i] <-
        (ape::node.depth.edgelength(tree[[t]])[node_seq[i]] -
           ape::node.depth.edgelength(tree[[t]])[parent[i]]) / max_depth
    }
    
    # save variables for stan
    stan_node_seq[t, ] <- node_seq
    stan_parent[t, ] <- parent
    stan_ts[t, ] <- parent_time
    
  }
  
  # wrangle location data to include only glottocode descendants in dataset
  locations <-
    locations |>
    rowwise() |>
    mutate(
      descendants = list(
        sort(unique(descendants[descendants %in% data$glottocode]))
      )
    )
  
  # get locations of nodes
  for (i in seq_len(nrow(stan_node_seq))) {
    for (j in seq_len(ncol(stan_node_seq))) {
      
      # if node is a tip, use lon-lat coordinates from data
      if (stan_node_seq[i, j] <= length(tree[[1]]$tip.label)) {
        
        lon_lat <-
          data |>
          filter(xd_id == tree[[1]]$tip.label[stan_node_seq[i, j]]) |>
          dplyr::select(longitude, latitude) |>
          as.numeric()
        
      } else {
        
        # get descendants as integers
        descendants_dplace <- 
          phangorn::Descendants(
            x = tree[[i]],
            node = stan_node_seq[i, j],
            type = "tips"
          ) |>
          unlist()
        
        # get descendants as glottocodes
        descendants_dplace <- data$glottocode[descendants_dplace]
        
        # if all descendants identical, use average lon-lat from data
        if (length(unique(descendants_dplace)) == 1) {
          
          lon_lat <-
            data |>
            filter(glottocode == unique(descendants_dplace)) |>
            dplyr::summarise(
              longitude = mean(longitude),
              latitude = mean(latitude)
            ) |>
            as.numeric()
          
        } else {
         
          # get lon-lat coordinates for this node
          lon_lat <-
            locations |>
            rowwise() |>
            filter(
              tree_id == .env$tree_id[i] & 
                identical(descendants, sort(unique(descendants_dplace)))
            ) |>
            ungroup() |>
            # in case of multiple matches
            summarise(
              longitude = mean(longitude),
              latitude = mean(latitude)
            ) |>
            as.numeric()
           
        }
        
      }
      
      # get lon-lat coordinates in radians
      xlon <- lon_lat[1] * pi / 180
      xlat <- lon_lat[2] * pi / 180
      
      # get x,y,z coordinates on a unit sphere
      coords <- c()
      coords[1] <- cos(xlat) * cos(xlon)
      coords[2] <- cos(xlat) * sin(xlon)
      coords[3] <- sin(xlat)
      
      # add to stan variable
      stan_coord[i, j, ] <- coords
      
    }
  }
  
  # normalise x,y,z coordinates so that maximum distance = 1
  max_dist <- max(apply(stan_coord, 1, function(x) max(stats::dist(x))))
  stan_coord <- stan_coord / max_dist
  
  # get outcome variable
  y <- as.numeric(data$class_differentiation)
  y <- ifelse(y %in% 3:5, 3, y)
  
  # return data list for stan
  list(
    N_tips = nrow(data),
    N_tree = n_tree,
    N_seg = n_seg,
    node_seq = stan_node_seq,
    parent = stan_parent,
    ts = stan_ts,
    coord = stan_coord,
    y = y
  )
   
}
