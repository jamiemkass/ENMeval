test_that("ENMnulls uses the tuning order of the fitted model", {
  set.seed(192)
  d <- data.frame(x = 1:120, y = rep(1:3, 40), a = rnorm(120), b = rnorm(120))
  d$a[1:30] <- d$a[1:30] + 1
  e <- ENMevaluate(occs = d[1:30, ], bg = d[31:120, ],
                   tune.args = list(rm = c(0.1, 0.2), fc = "L"),
                   partitions = "randomkfold", partition.settings = list(kfolds = 3),
                   algorithm = "maxnet", quiet = TRUE)
  expected <- e@results[e@results$rm == 0.2, ]
  for(settings in list(list(fc = "L", rm = 0.2), list(rm = 0.2, fc = "L"))) {
    set.seed(22)
    n <- ENMnulls(e, mod.settings = settings, no.iter = 2, quiet = TRUE)
    expect_equal(as.character(n@null.mod.settings$tune.args), as.character(expected$tune.args))
    expect_equal(n@null.emp.results$auc.train[1], expected$auc.train)
    expect_equal(n@null.emp.results$auc.val[1], expected$auc.val.avg)
  }
})
