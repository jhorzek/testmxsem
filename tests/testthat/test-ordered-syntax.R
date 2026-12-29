test_that("testing ordered data - syntax 1", {
  library(OpenMx)
  library(mxsem)
  set.seed(2314)

  oneFactorJoint <- myFADataRaw[, c("x1", "x2", "x3", "z1", "z2", "z3")]

  oneFactorJoint$z1 <- mxFactor(oneFactorJoint$z1, levels = c(0, 1))
  oneFactorJoint$z2 <- mxFactor(oneFactorJoint$z2, levels = c(0, 1))
  oneFactorJoint$z3 <- mxFactor(oneFactorJoint$z3, levels = c(0, 1, 2))

  #### Estimate the same model with mxsem ####
  mod_syntax <- "
F1 =~ x1 + x2 + x3 + z1 + z2 + z3
"

  parameter_table <- mxsem::create_parameter_table(
    model = mod_syntax,
    ordered = c(
      "z1",
      "z2",
      "z3"
    )
  )

  # mxsem should have added the intercepts and the residual variances for
  # the ordinal items and constraint them to 0 and 1 respectively.
  for (i in c(
    "z1",
    "z2",
    "z3"
  )) {
    testthat::expect_true(
      any(
        parameter_table$parameters$lhs == i &
          parameter_table$parameters$rhs == "1" &
          parameter_table$parameters$modifier == "0"
      )
    )
    testthat::expect_true(
      any(
        parameter_table$parameters$lhs == i &
          parameter_table$parameters$rhs == i &
          parameter_table$parameters$modifier == "1"
      )
    )
  }
})


test_that("testing ordered data - syntax 2", {
  library(OpenMx)
  library(mxsem)
  set.seed(2314)

  oneFactorJoint <- myFADataRaw[, c("x1", "x2", "x3", "z1", "z2", "z3")]

  oneFactorJoint$z1 <- mxFactor(oneFactorJoint$z1, levels = c(0, 1))
  oneFactorJoint$z2 <- mxFactor(oneFactorJoint$z2, levels = c(0, 1))
  oneFactorJoint$z3 <- mxFactor(oneFactorJoint$z3, levels = c(0, 1, 2))

  #### Estimate the same model with mxsem ####
  mod_syntax <- "
F1 =~ x1 + x2 + x3 + z1 + z2 + z3
  # explicitly specifying the theta parameterization for z1
  z1 ~ 5*1
  z1 ~~ 2*z1
"

  parameter_table <- mxsem::create_parameter_table(
    model = mod_syntax,
    ordered = c(
      "z1",
      "z2",
      "z3"
    )
  )

  testthat::expect_true(
    any(
      parameter_table$parameters$lhs == "z1" &
        parameter_table$parameters$rhs == "1" &
        parameter_table$parameters$modifier == "5"
    )
  )
  testthat::expect_true(
    any(
      parameter_table$parameters$lhs == "z1" &
        parameter_table$parameters$rhs == "z1" &
        parameter_table$parameters$modifier == "2"
    )
  )
  # mxsem should have added the intercepts and the residual variances for
  # the ordinal items and constraint them to 0 and 1 respectively.
  for (i in c(
    "z2",
    "z3"
  )) {
    testthat::expect_true(
      any(
        parameter_table$parameters$lhs == i &
          parameter_table$parameters$rhs == "1" &
          parameter_table$parameters$modifier == "0"
      )
    )
    testthat::expect_true(
      any(
        parameter_table$parameters$lhs == i &
          parameter_table$parameters$rhs == i &
          parameter_table$parameters$modifier == "1"
      )
    )
  }
})

test_that("testing ordered data - syntax 3", {
  library(OpenMx)
  library(mxsem)
  set.seed(2314)

  oneFactorJoint <- myFADataRaw[, c("x1", "x2", "x3", "z1", "z2", "z3")]

  oneFactorJoint$z1 <- mxFactor(oneFactorJoint$z1, levels = c(0, 1))
  oneFactorJoint$z2 <- mxFactor(oneFactorJoint$z2, levels = c(0, 1))
  oneFactorJoint$z3 <- mxFactor(oneFactorJoint$z3, levels = c(0, 1, 2))

  #### Estimate the same model with mxsem ####
  mod_syntax <- "
F1 =~ x1 + x2 + x3 + z1 + z2 + z3
  # Mix delta and theta
  z1 ~*~ z1
"

  testthat::expect_warning(
    parameter_table <- mxsem::create_parameter_table(
      model = mod_syntax,
      ordered = c(
        "z1",
        "z2",
        "z3"
      )
    )
  )

  testthat::expect_true(
    any(
      parameter_table$parameters$lhs == "z1" &
        parameter_table$parameters$op == "~*~" &
        parameter_table$parameters$rhs == "z1"
    )
  )

  # mxsem should have added the intercepts and the residual variances for
  # the ordinal items and constraint them to 0 and 1 respectively.
  for (i in c(
    "z2",
    "z3"
  )) {
    testthat::expect_true(
      any(
        parameter_table$parameters$lhs == i &
          parameter_table$parameters$rhs == "1" &
          parameter_table$parameters$modifier == "0"
      )
    )
    testthat::expect_true(
      any(
        parameter_table$parameters$lhs == i &
          parameter_table$parameters$rhs == i &
          parameter_table$parameters$modifier == "1"
      )
    )
  }
})

test_that("testing ordered data - syntax 4", {
  library(OpenMx)
  library(mxsem)
  set.seed(2314)

  oneFactorJoint <- myFADataRaw[, c("x1", "x2", "x3", "z1", "z2", "z3")]

  oneFactorJoint$z1 <- mxFactor(oneFactorJoint$z1, levels = c(0, 1))
  oneFactorJoint$z2 <- mxFactor(oneFactorJoint$z2, levels = c(0, 1))
  oneFactorJoint$z3 <- mxFactor(oneFactorJoint$z3, levels = c(0, 1, 2))

  #### Estimate the same model with mxsem ####
  mod_syntax <- "
F1 =~ x1 + x2 + x3 + z1 + z2 + z3
  # Mix delta and theta
  z1 ~~ 1*z1
  z1 ~ 1*1
"

  testthat::expect_warning(
    parameter_table <- mxsem::create_parameter_table(
      model = mod_syntax,
      ordered = c(
        "z1",
        "z2",
        "z3"
      ),
      ordered_parameterization = "delta"
    )
  )

  testthat::expect_true(
    any(
      parameter_table$parameters$lhs == "z1" &
        parameter_table$parameters$op == "~~" &
        parameter_table$parameters$rhs == "z1"
    )
  )

  testthat::expect_true(
    any(
      parameter_table$parameters$lhs == "z1" &
        parameter_table$parameters$op == "~" &
        parameter_table$parameters$rhs == "1"
    )
  )

  # mxsem should have added the intercepts and the residual variances for
  # the ordinal items and constraint them to 0 and 1 respectively.
  for (i in c(
    "z2",
    "z3"
  )) {
    testthat::expect_true(
      any(
        parameter_table$parameters$lhs == i &
          parameter_table$parameters$op == "~*~" &
          parameter_table$parameters$rhs == i
      )
    )
  }
})

test_that("testing ordered data - syntax 5", {
  library(OpenMx)
  library(mxsem)
  set.seed(2314)

  oneFactorJoint <- myFADataRaw[, c("x1", "x2", "x3", "z1", "z2", "z3")]

  oneFactorJoint$z1 <- mxFactor(oneFactorJoint$z1, levels = c(0, 1))
  oneFactorJoint$z2 <- mxFactor(oneFactorJoint$z2, levels = c(0, 1))
  oneFactorJoint$z3 <- mxFactor(oneFactorJoint$z3, levels = c(0, 1, 2))

  #### Estimate the same model with mxsem ####
  mod_syntax <- "
F1 =~ x1 + x2 + x3 + z1 + z2 + z3
  # Misspecify delta
  z1 ~*~ z2
"
  testthat::expect_error(mxsem(
    model = mod_syntax,
    data = oneFactorJoint,
    ordered = c(
      "z1",
      "z2",
      "z3"
    ),
    ordered_parameterization = "delta"
  ), regexp = "across different items")

  mod_syntax <- "
F1 =~ x1 + x2 + x3 + z1 + z2 + z3
  # Misspecify delta
  z1 ~*~ a*z1
"
  testthat::expect_error(mxsem(
    model = mod_syntax,
    data = oneFactorJoint,
    ordered = c(
      "z1",
      "z2",
      "z3"
    ),
    ordered_parameterization = "delta"
  ), regexp = "non-numeric modifier")
})

test_that("testing ordered data - syntax 3 fitted model (regression test)", {
  library(OpenMx)
  library(mxsem)
  set.seed(2314)

  oneFactorJoint <- myFADataRaw[, c("x1", "x2", "x3", "z1", "z2", "z3")]
  oneFactorJoint$z1 <- mxFactor(oneFactorJoint$z1, levels = c(0, 1))
  oneFactorJoint$z2 <- mxFactor(oneFactorJoint$z2, levels = c(0, 1))
  oneFactorJoint$z3 <- mxFactor(oneFactorJoint$z3, levels = c(0, 1, 2))

  # z1 ~*~ z1 with an empty modifier previously produced a degenerate
  # constraint (unary minus) implying a total variance of 0 for z1.
  mod <- suppressWarnings(mxsem(
    model = "
F1 =~ x1 + x2 + x3 + z1 + z2 + z3
  z1 ~*~ z1
",
    data = oneFactorJoint,
    ordered = c("z1", "z2", "z3")
  ))
  fit <- mxRun(mod)

  A <- mxEval(A, fit)
  S_final <- mxEval(S_final, fit)
  M_final <- mxEval(M_final, fit)
  G <- solve(diag(nrow(A)) - A)
  imp_cov <- G %*% S_final %*% t(G)
  imp_mean <- as.vector(G %*% t(M_final))
  i <- match("z1", colnames(A))

  testthat::expect_lt(abs(imp_cov[i, i] - 1), 1e-4)
  testthat::expect_lt(abs(imp_mean[i]), 1e-4)
})
