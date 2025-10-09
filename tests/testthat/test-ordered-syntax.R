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

  mxsem_model <- mxsem(
    model = mod_syntax,
    data = oneFactorJoint,
    ordered = c(
      "z1",
      "z2",
      "z3"
    ),
    return_parameter_table = TRUE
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
        mxsem_model$parameter_table$parameter_table$lhs == i &
          mxsem_model$parameter_table$parameter_table$rhs == "1" &
          mxsem_model$parameter_table$parameter_table$modifier == "0"
      )
    )
    testthat::expect_true(
      any(
        mxsem_model$parameter_table$parameter_table$lhs == i &
          mxsem_model$parameter_table$parameter_table$rhs == i &
          mxsem_model$parameter_table$parameter_table$modifier == "1"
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

  mxsem_model <- mxsem(
    model = mod_syntax,
    data = oneFactorJoint,
    ordered = c(
      "z1",
      "z2",
      "z3"
    ),
    return_parameter_table = TRUE
  )

  testthat::expect_true(
    any(
      mxsem_model$parameter_table$parameter_table$lhs == "z1" &
        mxsem_model$parameter_table$parameter_table$rhs == "1" &
        mxsem_model$parameter_table$parameter_table$modifier == "5"
    )
  )
  testthat::expect_true(
    any(
      mxsem_model$parameter_table$parameter_table$lhs == "z1" &
        mxsem_model$parameter_table$parameter_table$rhs == "z1" &
        mxsem_model$parameter_table$parameter_table$modifier == "2"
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
        mxsem_model$parameter_table$parameter_table$lhs == i &
          mxsem_model$parameter_table$parameter_table$rhs == "1" &
          mxsem_model$parameter_table$parameter_table$modifier == "0"
      )
    )
    testthat::expect_true(
      any(
        mxsem_model$parameter_table$parameter_table$lhs == i &
          mxsem_model$parameter_table$parameter_table$rhs == i &
          mxsem_model$parameter_table$parameter_table$modifier == "1"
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
    mxsem_model <- mxsem(
      model = mod_syntax,
      data = oneFactorJoint,
      ordered = c(
        "z1",
        "z2",
        "z3"
      ),
      return_parameter_table = TRUE
    )
  )

  testthat::expect_true(
    any(
      mxsem_model$parameter_table$parameter_table$lhs == "z1" &
        mxsem_model$parameter_table$parameter_table$op == "~*~" &
        mxsem_model$parameter_table$parameter_table$rhs == "z1"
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
        mxsem_model$parameter_table$parameter_table$lhs == i &
          mxsem_model$parameter_table$parameter_table$rhs == "1" &
          mxsem_model$parameter_table$parameter_table$modifier == "0"
      )
    )
    testthat::expect_true(
      any(
        mxsem_model$parameter_table$parameter_table$lhs == i &
          mxsem_model$parameter_table$parameter_table$rhs == i &
          mxsem_model$parameter_table$parameter_table$modifier == "1"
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
    mxsem_model <- mxsem(
      model = mod_syntax,
      data = oneFactorJoint,
      ordered = c(
        "z1",
        "z2",
        "z3"
      ),
      return_parameter_table = TRUE,
      ordered_parameterization = "delta"
    )
  )

  testthat::expect_true(
    any(
      mxsem_model$parameter_table$parameter_table$lhs == "z1" &
        mxsem_model$parameter_table$parameter_table$op == "~~" &
        mxsem_model$parameter_table$parameter_table$rhs == "z1"
    )
  )

  testthat::expect_true(
    any(
      mxsem_model$parameter_table$parameter_table$lhs == "z1" &
        mxsem_model$parameter_table$parameter_table$op == "~" &
        mxsem_model$parameter_table$parameter_table$rhs == "1"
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
        mxsem_model$parameter_table$parameter_table$lhs == i &
          mxsem_model$parameter_table$parameter_table$op == "~*~" &
          mxsem_model$parameter_table$parameter_table$rhs == i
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
  ))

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
  ))
})
