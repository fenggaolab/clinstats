test_that("survival_cutoff matches Heagerty Bayes TPR/FPR instead of Markedness", {
  # Exact 2x2 distribution without censoring:
  # TP=3 (M=2, T=0.5), FP=4 (M=2, T=2.0), FN=8 (M=1, T=0.5), TN=1 (M=1, T=2.0)
  time <- c(rep(0.5, 3), rep(2.0, 4), rep(0.5, 8), rep(2.0, 1))
  event <- rep(1, length(time))
  marker <- c(rep(2, 7), rep(1, 9))

  res <- survival_cutoff(time, event, marker, predict_time = 1.0, grid_size = 50)
  expect_equal(res$tp, 3 / 11, tolerance = 1e-12)
  expect_equal(res$fp, 4 / 5, tolerance = 1e-12)
  expect_equal(res$youden, -29 / 55, tolerance = 1e-12)
})

test_that("evaluate_model filters NA rows consistently for n and n_event", {
  set.seed(19)
  train <- data.frame(
    y = c(rbinom(40, 1, 0.5), NA, 1),
    x = c(rnorm(40), 0.5, NA)
  )
  test <- data.frame(
    y = c(rbinom(30, 1, 0.5), NA),
    x = c(rnorm(30), 0.2)
  )

  res <- evaluate_model(train, test, y ~ x)
  expect_equal(res$n_train, 40L)
  expect_equal(res$n_event_train, sum(train$y[1:40] == 1))
  expect_equal(res$n_test, 30L)
  expect_equal(res$n_event_test, sum(test$y[1:30] == 1))
  expect_false(is.na(res$n_event_train))
  expect_false(is.na(res$n_event_test))
  expect_error(evaluate_model(train, test, y ~ x, ci_level = 1), "ci_level")
})

test_that("odds_ratio preserves high > cutoff contract and reports ROC direction", {
  y <- c(0, 0, 0, 0, 1, 1, 1, 1)
  x <- c(10, 9, 8, 5, 4, 3, 2, 6)
  res <- odds_ratio(x, y)
  expect_equal(res$direction, ">")
  expect_lt(res$odds_ratio, 1)
  expect_error(odds_ratio(x, y, ci_level = 0), "ci_level")
})

test_that("oncotype_crc handles all-NA reference genes without emitting NaN", {
  panel <- c(
    "BGN", "FAP", "INHBA", "MKI67", "MYC", "MYBL2", "GADD45B",
    "ATP5E", "GPX1", "PGK1", "VDAC2", "UBB"
  )
  ref_genes <- c("ATP5E", "GPX1", "PGK1", "VDAC2", "UBB")
  expr <- matrix(10, nrow = 2, ncol = length(panel), dimnames = list(c("s1", "s2"), panel))
  expr["s2", ref_genes] <- NA_real_

  expect_warning(res <- oncotype_crc(expr), "no finite reference gene")
  expect_false(is.nan(res$rs_score[2]))
  expect_true(is.na(res$rs_score[2]))
  expect_true(is.finite(res$rs_score[1]))
})
