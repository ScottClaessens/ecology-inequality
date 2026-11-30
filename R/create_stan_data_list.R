#' Create data list for Stan model
#'
#' @param data Tibble of D-PLACE data
#' @param locations Tibble of location data
#' @param tree Tree multiphylo object
#' @param tree_id Indexes for trees
#'
#' @returns Named list
#'
create_stan_data_list <- function(data, locations, tree, tree_id) {
 
  # keep only societies with glottocodes in global tree
  glottocodes <- unique(unlist(locations$descendants))
  data <- filter(data, glottocode %in% glottocodes)
  
  # keep only societies with observed data
  data <- drop_na(data, class_differentiation)
  
  # get sample of trees
  tree <- keep.tip.multiPhylo(tree[tree_id], tip = data$xd_id)
  
  # match data ordering to tree tip label ordering
  data <- data[match(tree[[1]]$tip.label, data$xd_id), ]
  
  # get number of trees
  n_tree <- length(tree)
  
  # get number of segments in trees
  n_seg <- length(ape::node.depth(tree[[1]]))
  
  # initialise tree variables for stan
  stan_node_seq <- matrix(NA, n_tree, n_seg)
  stan_parent <- matrix(NA, n_tree, n_seg)
  stan_ts <- matrix(NA, n_tree, n_seg)
  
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
    y = y
  )
   
}
