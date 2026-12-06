# Extracted from test-anndata-input.R:35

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
expect_error(.read_dea_pair(paths$dirs$protein, paths$dirs$phospho), "inputs may be swapped")
