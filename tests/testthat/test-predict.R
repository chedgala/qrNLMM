test_that("predict.QRNLMM handles all 3 scenarios, multi-quantile columns, and character groups", {
  set.seed(505)
  n <- 6; nj <- 4
  id <- factor(rep(seq_len(n), each = nj))
  x <- rep(seq(0, 1.5, length.out = nj), times = n)
  b <- rnorm(n, 0, 0.2)
  y <- (2 + b[as.integer(id)]) * exp(-0.5 * x) + rnorm(n * nj, 0, 0.15)
  sub <- data.frame(y = y, x = x, id = id)

  expr1 <- expression((fixed[1] + random[1]) * exp(-fixed[2] * x))

  pdf_file <- tempfile(fileext = ".pdf")
  grDevices::pdf(pdf_file)
  on.exit({
    grDevices::dev.off()
    unlink(pdf_file)
  }, add = TRUE)

  set.seed(21)
  m1 <- QRNLMM(sub$y, sub$x, sub$id, c(2, 0.5), expr1,
               Psi = 0.1, MaxIter = 2, M = 3, show.convergence = FALSE, verbose = FALSE)
  set.seed(22)
  mm <- QRNLMM(sub$y, sub$x, sub$id, c(2, 0.5), expr1,
               Psi = 0.1, p = c(0.25, 0.5, 0.75),
               MaxIter = 2, M = 3, show.convergence = FALSE, verbose = FALSE)

  # Scenario 1: original fitted values
  p1 <- predict(m1)
  expect_s3_class(p1, "data.frame")
  expect_equal(nrow(p1), nrow(sub))
  expect_equal(p1[, 1], m1$res$fitted.values)

  pm1 <- predict(mm)
  expect_equal(dim(pm1), c(nrow(sub), 3L))
  expect_true(all(is.finite(as.matrix(pm1))))

  # Scenario 2: population curves (nc == 0, nquant > 1, character groups)
  # Regression for col-1 overwrite bug AND as.numeric(groups) NA bug
  new_x <- rep(c(0.2, 0.6, 1.0), 2)
  new_g <- rep(c("PlotA", "PlotB"), each = 3)
  capture.output(
    pm2 <- predict(mm, x = new_x, groups = new_g)
  )
  expect_equal(dim(pm2), c(length(new_x), 3L))
  expect_true(all(is.finite(as.matrix(pm2))))
  expect_false(anyNA(pm2))
  expect_false(identical(pm2[, 1], pm2[, 2]))

  # Scenario 3: individual curves with new y
  new_y <- c(1.9, 1.4, 1.1, 2.2, 1.7, 1.3)
  set.seed(99)
  capture.output(
    p3 <- predict(m1, x = new_x, groups = new_g, y = new_y, MC = 20)
  )
  expect_equal(dim(p3), c(length(new_x), 1L))
  expect_true(all(is.finite(as.matrix(p3))))
})
