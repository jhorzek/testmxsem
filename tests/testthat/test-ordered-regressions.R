test_that("unnamed algebras in threshold modifiers are linked to the model", {
  library(OpenMx)
  library(mxsem)
  set.seed(99)
  n <- 2000
  treat <- rbinom(n, 1, 0.5)
  f <- rnorm(n)
  x1 <- 1.0 * f + rnorm(n, sd = .6)
  x2 <- 0.8 * f + rnorm(n, sd = .6)
  x3 <- 0.6 * f + rnorm(n, sd = .6)
  ys <- 0.7 * f + rnorm(n)
  t3v <- exp(0.3 + 1.0 * treat)
  y <- ordered(ifelse(ys < -0.7, 1, ifelse(ys < 0, 2, ifelse(ys < t3v, 3, 4))))
  dat <- data.frame(x1, x2, x3, y, treat)

  # unnamed algebra in a threshold modifier previously resulted in the
  # threshold being silently fixed at its starting value
  mod <- suppressMessages(mxsem(
    model = "
f =~ 1*x1 + l2*x2 + l3*x3 + l5*y
 y | t1 + 0*t2 + {exp(t0_1 + t1_1*data.treat)}*t3",
    data = dat,
    ordered = "y"
  ))

  # the thresholds matrix must reference the algebra
  testthat::expect_true(any(grepl("\\[1,1\\]", mod$Thresholds$labels[, "y"])))

  fit <- mxRun(mod)
  p <- omxGetParameters(fit)
  # the algebra parameters must be estimated (not stuck at their starting
  # value of 0.01)
  testthat::expect_gt(abs(p["t0_1"] - 0.01), 0.05)
  testthat::expect_lt(abs(p["t0_1"] - 0.3), 0.2)
  testthat::expect_lt(abs(p["l5"] - 0.7), 0.15)
})

test_that("delta parameterization is exact with endogenous predictors", {
  library(OpenMx)
  library(mxsem)
  set.seed(123)
  n <- 2000
  f1 <- rnorm(n)
  f2 <- 0.5 * f1 + rnorm(n, sd = sqrt(.75))
  x1 <- 1.0 * f1 + rnorm(n, sd = 0.6)
  x2 <- 0.8 * f1 + rnorm(n, sd = 0.6)
  x3 <- 1.0 * f2 + rnorm(n, sd = 0.6)
  y1s <- 0.7 * f2 + rnorm(n)
  y1 <- ordered(cut(y1s, breaks = c(-Inf, -0.7, 0, 0.7, Inf), labels = 1:4))
  dat <- data.frame(x1, x2, x3, y1)

  fit <- mxRun(mxsem(
    model = "
f1 =~ 1*x1 + l2*x2
f2 =~ 1*x3 + l5*y1
f2 ~ b*f1",
    data = dat,
    ordered = "y1",
    ordered_parameterization = "delta"
  ))

  A <- mxEval(A, fit)
  S_final <- mxEval(S_final, fit)
  M_final <- mxEval(M_final, fit)
  G <- solve(diag(nrow(A)) - A)
  imp_cov <- G %*% S_final %*% t(G)
  imp_mean <- as.vector(G %*% t(M_final))
  i <- match("y1", colnames(A))

  # previously the implied variance was 1.064 instead of 1 because the
  # constraint ignored indirect effects
  testthat::expect_lt(abs(imp_cov[i, i] - 1), 1e-4)
  testthat::expect_lt(abs(imp_mean[i]), 1e-4)
})

test_that("invalid inputs give informative errors", {
  library(OpenMx)
  library(mxsem)
  set.seed(2314)
  oneFactorJoint <- myFADataRaw[, c("x1", "x2", "x3", "z1", "z2", "z3")]
  oneFactorJoint$z1 <- mxFactor(oneFactorJoint$z1, levels = c(0, 1))
  oneFactorJoint$z2 <- mxFactor(oneFactorJoint$z2, levels = c(0, 1))
  oneFactorJoint$z3 <- mxFactor(oneFactorJoint$z3, levels = c(0, 1, 2))

  # thresholds for an item that is not ordered (previously silently ignored
  # when mixed with ordered items)
  dat <- oneFactorJoint
  dat$x1 <- ordered(cut(dat$x1, 3))
  testthat::expect_error(
    mxsem(
      model = "
F1 =~ x1 + x2 + x3 + z1
 x1 | t1 + t2
 x2 | t1 + t2",
      data = dat,
      ordered = c("x1", "z1")
    ),
    regexp = "not declared as ordered"
  )

  # definition variables directly as threshold modifiers
  testthat::expect_error(
    mxsem(
      model = "
F1 =~ x1 + x2 + x3 + z1
 z1 | data.x1*t1",
      data = oneFactorJoint,
      ordered = "z1"
    ),
    regexp = "Definition variables cannot be used directly"
  )

  # covariance data with ordered items
  covdat <- cov(oneFactorJoint[, c("x1", "x2", "x3")])
  mxd <- mxData(covdat, type = "cov", numObs = 100)
  testthat::expect_error(
    mxsem(model = "F1 =~ x1 + x2 + x3", data = mxd, ordered = "x1"),
    regexp = "raw data"
  )

  # WLS fit function with definition variables
  set.seed(42)
  n <- 300
  f <- rnorm(n)
  age <- rnorm(n)
  xa <- 0.8 * f + rnorm(n, sd = .6)
  xb <- 0.7 * f + rnorm(n, sd = .6)
  ys <- (0.7 + 0.3 * age) * f + rnorm(n)
  y <- ordered(cut(ys, 3))
  dat2 <- data.frame(xa, xb, y, age)
  testthat::expect_error(
    mxsem(
      model = "f =~ 1*xa + l2*xb + {l5 := l0_5 + l1_5*data.age}*y",
      data = dat2,
      ordered = "y",
      fitfunction = mxFitFunctionWLS(type = "DWLS")
    ),
    regexp = "cannot be estimated with definition variables"
  )
})

test_that("identification warnings for ordered items", {
  library(OpenMx)
  library(mxsem)
  set.seed(11)
  N <- 600
  Age <- rnorm(N)
  Male <- rbinom(N, 1, .5)
  f <- rnorm(N)
  l0 <- c(.8, .7, .6)
  l1 <- c(.2, -.1, .15)
  t10 <- c(-.8, -.6, -.9)
  t11 <- c(.2, .1, -.15)
  items <- c("y1", "y2", "y3")
  dat <- data.frame(Age, Male)
  for (k in 1:3) {
    ys <- (l0[k] + l1[k] * Age) * f + rnorm(N)
    th1 <- t10[k] + t11[k] * Age
    dat[[items[k]]] <- ordered(ifelse(ys < th1, 1,
      ifelse(ys < th1 + .5, 2, ifelse(ys < th1 + .9, 3, 4))))
  }

  # Kolbe-style syntax: manual moderated variances AND intercepts on ordered
  # items remove the scale and location constraints -> underidentified
  syntax_bad <- "
f =~ {l_1 := l0_1 + l1_1*data.Age}*y1 + {l_2 := l0_2 + l1_2*data.Age}*y2 + {l_3 := l0_3 + l1_3*data.Age}*y3
f ~~ 1*f
y1 ~~ {v_1 := exp(v0_1)}*y1
y2 ~~ {v_2 := exp(v0_2)}*y2
y3 ~~ {v_3 := exp(v0_3)}*y3
y1 ~ {i_1 := i0_1 + i1_1*data.Male}*1
y2 ~ {i_2 := i0_2 + i1_2*data.Male}*1
y3 ~ {i_3 := i0_3 + i1_3*data.Male}*1
y1 | {t1_1 := t10_1 + t11_1*data.Age}*t1 + {t1_2 := t1_1 + exp(t2a_1)}*t2 + {t1_3 := t1_2 + exp(t3a_1)}*t3
y2 | {t2_1 := t10_2 + t11_2*data.Age}*t1 + {t2_2 := t2_1 + exp(t2a_2)}*t2 + {t2_3 := t2_2 + exp(t3a_2)}*t3
y3 | {t3_1 := t10_3 + t11_3*data.Age}*t1 + {t3_2 := t3_1 + exp(t2a_3)}*t2 + {t3_3 := t3_2 + exp(t3a_3)}*t3
"
  testthat::expect_warning(
    mxsem(syntax_bad,
      data = dat, ordered = items,
      scale_loadings = FALSE, scale_latent_variances = FALSE
    ),
    regexp = "underidentified"
  )

  # letting theta supply the constraints -> identified, no warning
  syntax_ok <- "
f =~ {l_1 := l0_1 + l1_1*data.Age}*y1 + {l_2 := l0_2 + l1_2*data.Age}*y2 + {l_3 := l0_3 + l1_3*data.Age}*y3
f ~~ 1*f
y1 | {t1_1 := t10_1 + t11_1*data.Age}*t1 + {t1_2 := t1_1 + exp(t2a_1)}*t2 + {t1_3 := t1_2 + exp(t3a_1)}*t3
y2 | {t2_1 := t10_2 + t11_2*data.Age}*t1 + {t2_2 := t2_1 + exp(t2a_2)}*t2 + {t2_3 := t2_2 + exp(t3a_2)}*t3
y3 | {t3_1 := t10_3 + t11_3*data.Age}*t1 + {t3_2 := t3_1 + exp(t2a_3)}*t2 + {t3_3 := t3_2 + exp(t3a_3)}*t3
"
  warns <- character()
  withCallingHandlers(
    mxsem(syntax_ok,
      data = dat, ordered = items,
      scale_loadings = FALSE, scale_latent_variances = FALSE
    ),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  testthat::expect_false(any(grepl("underidentified", warns)))
})

test_that("check_identification detects flat directions", {
  library(OpenMx)
  library(mxsem)

  # underidentified continuous model: single-indicator factors with free
  # variances (var(x) = var(f) + var(e) is not separable)
  set.seed(5)
  mod_bad <- mxsem(
    model = "
f1 =~ x1
f2 =~ x2
f1 ~~ f2",
    data = data.frame(x1 = rnorm(200), x2 = rnorm(200))
  )
  res_bad <- check_identification(mod_bad)
  testthat::expect_false(res_bad$identified)
  testthat::expect_false(is.null(res_bad$null_directions))

  # identified model (checked at the fitted values; at starting values all
  # loadings are 0, where the model is genuinely locally unidentified)
  mod_ok <- mxsem(
    model = "
  ind60 =~ x1 + x2 + x3
  dem60 =~ y1 + y2 + y3 + y4
  dem60 ~ ind60",
    data = OpenMx::Bollen
  )
  fit_ok <- mxRun(mod_ok)
  res_ok <- check_identification(fit_ok)
  testthat::expect_true(res_ok$identified)
  testthat::expect_true(is.null(res_ok$null_directions))
})
