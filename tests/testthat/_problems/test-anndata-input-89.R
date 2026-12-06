# Extracted from test-anndata-input.R:89

# prequel ----------------------------------------------------------------------
paired_readers <- function() {
  paths <- anndata_pair_fixture()
  list(
    site = prolfquapp::DEAResultReader$new(paths$site),
    protein = prolfquapp::DEAResultReader$new(paths$protein)
  )
}

# test -------------------------------------------------------------------------
paths <- anndata_pair_fixture()
result <- suppressWarnings(compute_cf_dea(paths$dirs$phospho, paths$dirs$protein))
