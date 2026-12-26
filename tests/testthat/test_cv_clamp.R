test_that("clamping keeps all background rows in their validation fold", {
  # Both folds have the same predictor range, so clamping cannot change AUC.
  d <- data.frame(x = 1:10, y = 1:10, score = rep(c(0.4, 0.6, 0.1, 0.5, 0.9), 2),
                  cover = 1:5, pb = rep(c(1, 1, 0, 0, 0), 2), grp = rep(1:2, each = 5))
  enm <- ENMdetails(name = "score", fun = function() TRUE,
                    args = function(...) list(),
                    predict = function(mod, x, ...) x$score)
  settings <- list(ecospat.use = FALSE, abs.auc.diff = FALSE, validation.bg = "partition")
  result <- cv.enm(d, enm, partitions = "user", tune.tbl.i = data.frame(test = 1),
                   doClamp = TRUE, other.settings = settings, partition.settings = list(),
                   user.val.grps = NULL, occs.testing.z = NULL, algorithm = "score",
                   user.eval = function(vars) data.frame(n.bg = nrow(vars$bg.val.z)), quiet = TRUE)

  expect_equal(result$cv.stats$n.bg, c(3, 3))
  expect_equal(result$cv.stats$auc.val, c(0.5, 0.5))
})
