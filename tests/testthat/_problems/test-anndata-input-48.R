# Extracted from test-anndata-input.R:48

# prequel ----------------------------------------------------------------------
paired_readers <- function() {
  paths <- anndata_pair_fixture()
  list(
    site = prolfquapp::DEAResultReader$new(paths$site),
    protein = prolfquapp::DEAResultReader$new(paths$protein)
  )
}

# test -------------------------------------------------------------------------
readers <- paired_readers()
