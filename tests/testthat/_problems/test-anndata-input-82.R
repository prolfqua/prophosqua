# Extracted from test-anndata-input.R:82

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
pair <- .read_dea_pair(paths$dirs$phospho, paths$dirs$protein)
