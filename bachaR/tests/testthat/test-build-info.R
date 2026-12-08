test_that("metadata is added to the build block", {
  out <- add_build_metadata(c(seed = "1"), list(source = "JASPAR", n = 3))
  expect_equal(out, c(seed = "1", source = "JASPAR", n = "3"))
  expect_equal(add_build_metadata(c(seed = "1"), NULL), c(seed = "1"))
})

test_that("invalid metadata is rejected", {
  base <- c(seed = "1")
  expect_error(add_build_metadata(base, c("x")), "must be named")
  expect_error(add_build_metadata(base, list(a = 1:2)), "single value")
  expect_error(add_build_metadata(base, c(seed = "2")), "cannot reuse")
  expect_error(add_build_metadata(base, c(a = "1\t2")), "tabs or newlines")
  expect_error(add_build_metadata(base, c(`#a` = "1")), "start with '#'")
})

test_that("the motifmatchr version is recorded for motif scans only", {
  args <- list(
    match_features = c("GC", "entropy"), n_background = 10, mindist = 1000,
    max_matches = 50000, p_cutoff = 5e-05, gc_jitter_sd = 0.5, seed = 1,
    exclude = "chrM", bias = NULL, n_open_regions = 10, n_mask_regions = NULL
  )
  pwm_info <- do.call(index_build_info, c(list(input = "pwm"), args))
  expect_equal(
    unname(pwm_info["motifmatchr_version"]),
    as.character(packageVersion("motifmatchr"))
  )
  pos_info <- do.call(index_build_info, c(list(input = "positions"), args))
  expect_false("motifmatchr_version" %in% names(pos_info))
})
