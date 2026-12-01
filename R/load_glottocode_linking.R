#' Load data linking glottocodes to societies
#'
#' @param linking_file File path to linking dataset
#'
#' @returns Tibble
#'
load_glottocode_linking <- function(linking_file) {
  
  read.delim(
    file = linking_file,
    header = FALSE
  ) |>
    as_tibble() |>
    rename(
      glottocode = V1,
      xd_id = V2
    ) |>
    separate_longer_delim(xd_id, ",") |>
    mutate(
      xd_id = str_remove_all(xd_id, "\\("),
      xd_id = str_remove_all(xd_id, "\\)"),
      xd_id = str_trim(xd_id)
    ) |>
    dplyr::select(xd_id, glottocode)
  
}
