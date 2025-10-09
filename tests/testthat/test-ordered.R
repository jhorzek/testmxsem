test_that("testing ordered data", {
  library(OpenMx)
  library(mxsem)
  set.seed(2314)
  # The following model is copied from https://openmx.ssri.psu.edu/docs/OpenMx/2.0.1-4157/Ordinal_Path.html
  # OpenMx Development Team.

  # The model below uses the theta parameterization to identify the continuous latent variables
  # underlying the categorical response variables.

  oneFactorJoint <- myFADataRaw[, c("x1", "x2", "x3", "z1", "z2", "z3")]

  oneFactorJoint$z1 <- mxFactor(oneFactorJoint$z1, levels = c(0, 1))
  oneFactorJoint$z2 <- mxFactor(oneFactorJoint$z2, levels = c(0, 1))
  oneFactorJoint$z3 <- mxFactor(oneFactorJoint$z3, levels = c(0, 1, 2))

  dataRaw <- mxData(observed = oneFactorJoint, type = "raw")
  # residual variances
  resVars <- mxPath(
    from = c("x1", "x2", "x3", "z1", "z2", "z3"),
    arrows = 2,
    free = c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE),
    values = 1,
    labels = c("e1", "e2", "e3", "e4", "e5", "e6")
  )
  # latent variance
  latVar <- mxPath(
    from = "F1",
    arrows = 2,
    free = FALSE,
    values = 1,
    labels = "varF1"
  )
  # factor loadings
  facLoads <- mxPath(
    from = "F1",
    to = c("x1", "x2", "x3", "z1", "z2", "z3"),
    arrows = 1,
    free = TRUE,
    values = 1,
    labels = c("l1", "l2", "l3", "l4", "l5", "l6")
  )
  # means
  means <- mxPath(
    from = "one",
    to = c("x1", "x2", "x3", "z1", "z2", "z3", "F1"),
    arrows = 1,
    free = c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE),
    values = 0,
    labels = c(
      "meanx1",
      "meanx2",
      "meanx3",
      "meanz1",
      "meanz2",
      "meanz3",
      "meanF"
    )
  )
  # thresholds
  thresholds <- mxThreshold(
    vars = c("z1", "z2", "z3"),
    nThresh = c(1, 1, 2),
    free = TRUE,
    values = c(-1, 0, -.5, 1.2)
  )
  oneFactorJointModel <- mxModel(
    "Common Factor Model Path Specification",
    type = "RAM",
    manifestVars = c("x1", "x2", "x3", "z1", "z2", "z3"),
    latentVars = "F1",
    dataRaw,
    resVars,
    latVar,
    facLoads,
    means,
    thresholds,
    OpenMx::mxFitFunctionWLS(type = "DWLS")
  )
  oneFactorJointModel <- mxTryHardOrdinal(oneFactorJointModel)

  mod_syntax <- "
F1 =~ x1 + x2 + x3 + z1 + z2 + z3
"

  model <- mxsem(
    model = mod_syntax,
    data = oneFactorJoint,
    ordered = c(
      "z1",
      "z2",
      "z3"
    ),
    scale_loadings = FALSE,
    scale_latent_variances = TRUE
  ) |>
    OpenMx::mxTryHardOrdinal()

  testthat::expect_true(
    abs(
      model$fitfunction$result[1, 1] -
        oneFactorJointModel$fitfunction$result[1, 1]
    ) <
      .01
  )

  # Fixed thresholds
  thresholds <- mxThreshold(
    vars = c("z1", "z2", "z3"),
    nThresh = c(1, 1, 2),
    free = c(FALSE, FALSE, TRUE, TRUE),
    values = c(-1, 0, -.5, 1.2)
  )
  oneFactorJointModel <- mxModel(
    "Common Factor Model Path Specification",
    type = "RAM",
    manifestVars = c("x1", "x2", "x3", "z1", "z2", "z3"),
    latentVars = "F1",
    dataRaw,
    resVars,
    latVar,
    facLoads,
    means,
    thresholds,
    OpenMx::mxFitFunctionWLS(type = "DWLS")
  )
  oneFactorJointModel <- mxTryHardOrdinal(oneFactorJointModel)

  mod_syntax <- "
F1 =~ x1 + x2 + x3 + z1 + z2 + z3

# Fix thresholds
z1 | -1*t1
z2 |  0*t1
"
  model_fixed_threshold <- mxsem(
    model = mod_syntax,
    data = oneFactorJoint,
    ordered = c(
      "z1",
      "z2",
      "z3"
    ),
    scale_loadings = FALSE,
    scale_latent_variances = TRUE
  ) |>
    OpenMx::mxTryHardOrdinal()

  testthat::expect_true(
    abs(
      model_fixed_threshold$fitfunction$result[1, 1] -
        oneFactorJointModel$fitfunction$result[1, 1]
    ) <
      .01
  )
})

test_that("testing ordered data (theta) vs lavaan", {
  library(OpenMx)
  library(mxsem)
  library(lavaan)
  set.seed(2314)

  oneFactorJoint <- myFADataRaw[, c("x1", "x2", "x3", "z1", "z2", "z3")]

  oneFactorJoint$z1 <- mxFactor(oneFactorJoint$z1, levels = c(0, 1))
  oneFactorJoint$z2 <- mxFactor(oneFactorJoint$z2, levels = c(0, 1))
  oneFactorJoint$z3 <- mxFactor(oneFactorJoint$z3, levels = c(0, 1, 2))

  #### Estimate the same model with mxsem ####
  mod_syntax <- "
F1 =~ x1 + x2 + x3 + z1 + z2 + z3
"

  fit_mxsem <- mxsem(
    model = mod_syntax,
    data = oneFactorJoint,
    ordered = c(
      "z1",
      "z2",
      "z3"
    ),
    ordered_parameterization = "theta"
  ) |>
    OpenMx::mxTryHardOrdinal()

  # Same model with lavaan
  fit_lavaan <- lavaan::sem(
    mod_syntax,
    data = oneFactorJoint,
    ordered = c(
      "z1",
      "z2",
      "z3"
    ),
    parameterization = "theta"
  )

  testthat::expect_true(
    max(abs(
      coef(fit_mxsem)[
        c(
          paste0("F1", mxsem::unicode_directed(), paste0("x", 2:3)),
          paste0("F1", mxsem::unicode_directed(), paste0("z", 1:3)),
          paste0("x", 1:3, mxsem::unicode_undirected(), paste0("x", 1:3)),
          paste0("F", 1, mxsem::unicode_undirected(), paste0("F", 1)),
          paste0("one", mxsem::unicode_directed(), paste0("x", 2:3)),
          "z1 I t1",
          "z2 I t1",
          "z3 I t1",
          "z3 I t2"
        )
      ] -
        coef(fit_lavaan)[
          c(
            paste0("F1", "=~", paste0("x", 2:3)),
            paste0("F1", "=~", paste0("z", 1:3)),
            paste0("x", 1:3, "~~", paste0("x", 1:3)),
            paste0("F", 1, "~~", paste0("F", 1)),
            paste0(paste0("x", 2:3), "~1"),
            "z1|t1",
            "z2|t1",
            "z3|t1",
            "z3|t2"
          )
        ]
    )) <
      .1
  )
})

test_that("testing ordered data (theta) vs lavaan with thresholds", {
  library(OpenMx)
  library(mxsem)
  library(lavaan)
  set.seed(2314)

  oneFactorJoint <- myFADataRaw[, c("x1", "x2", "x3", "z1", "z2", "z3")]

  oneFactorJoint$z1 <- mxFactor(oneFactorJoint$z1, levels = c(0, 1))
  oneFactorJoint$z2 <- mxFactor(oneFactorJoint$z2, levels = c(0, 1))
  oneFactorJoint$z3 <- mxFactor(oneFactorJoint$z3, levels = c(0, 1, 2))

  #### Estimate the same model with mxsem ####
  mod_syntax <- "
F1 =~ x1 + x2 + x3 + z1 + z2 + z3
  # Fix thresholds
z1 | -1*t1
z2 |  0*t1
"

  fit_mxsem <- mxsem(
    model = mod_syntax,
    data = oneFactorJoint,
    ordered = c(
      "z1",
      "z2",
      "z3"
    ),
    ordered_parameterization = "theta"
  ) |>
    OpenMx::mxTryHardOrdinal()

  # Same model with lavaan
  fit_lavaan <- lavaan::sem(
    mod_syntax,
    data = oneFactorJoint,
    ordered = c(
      "z1",
      "z2",
      "z3"
    ),
    parameterization = "theta"
  )

  testthat::expect_true(
    max(abs(
      coef(fit_mxsem)[
        c(
          paste0("F1", mxsem::unicode_directed(), paste0("x", 2:3)),
          paste0("F1", mxsem::unicode_directed(), paste0("z", 1:3)),
          paste0("x", 1:3, mxsem::unicode_undirected(), paste0("x", 1:3)),
          paste0("F", 1, mxsem::unicode_undirected(), paste0("F", 1)),
          paste0("one", mxsem::unicode_directed(), paste0("x", 2:3)),
          "z3 I t1",
          "z3 I t2"
        )
      ] -
        coef(fit_lavaan)[
          c(
            paste0("F1", "=~", paste0("x", 2:3)),
            paste0("F1", "=~", paste0("z", 1:3)),
            paste0("x", 1:3, "~~", paste0("x", 1:3)),
            paste0("F", 1, "~~", paste0("F", 1)),
            paste0(paste0("x", 2:3), "~1"),
            "z3|t1",
            "z3|t2"
          )
        ]
    )) <
      .1
  )
})

test_that("testing ordered data (delta) vs lavaan", {
  library(OpenMx)
  library(mxsem)
  library(lavaan)
  set.seed(2314)

  oneFactorJoint <- myFADataRaw[, c("x1", "x2", "x3", "z1", "z2", "z3")]

  oneFactorJoint$z1 <- mxFactor(oneFactorJoint$z1, levels = c(0, 1))
  oneFactorJoint$z2 <- mxFactor(oneFactorJoint$z2, levels = c(0, 1))
  oneFactorJoint$z3 <- mxFactor(oneFactorJoint$z3, levels = c(0, 1, 2))

  #### Estimate the same model with mxsem ####
  mod_syntax <- "
F1 =~ x1 + x2 + x3 + z1 + z2 + z3
"

  fit_mxsem <- mxsem(
    model = mod_syntax,
    data = oneFactorJoint,
    ordered = c(
      "z1",
      "z2",
      "z3"
    ),
    ordered_parameterization = "delta"
  ) |>
    OpenMx::mxTryHardOrdinal()

  # Same model with lavaan
  fit_lavaan <- lavaan::sem(
    mod_syntax,
    data = oneFactorJoint,
    ordered = c(
      "z1",
      "z2",
      "z3"
    ),
    parameterization = "delta"
  )

  testthat::expect_true(
    max(abs(
      coef(fit_mxsem)[
        c(
          paste0("F1", mxsem::unicode_directed(), paste0("x", 2:3)),
          paste0("F1", mxsem::unicode_directed(), paste0("z", 1:3)),
          paste0("x", 1:3, mxsem::unicode_undirected(), paste0("x", 1:3)),
          paste0("F", 1, mxsem::unicode_undirected(), paste0("F", 1)),
          paste0("one", mxsem::unicode_directed(), paste0("x", 2:3)),
          "z1 I t1",
          "z2 I t1",
          "z3 I t1",
          "z3 I t2"
        )
      ] -
        coef(fit_lavaan)[
          c(
            paste0("F1", "=~", paste0("x", 2:3)),
            paste0("F1", "=~", paste0("z", 1:3)),
            paste0("x", 1:3, "~~", paste0("x", 1:3)),
            paste0("F", 1, "~~", paste0("F", 1)),
            paste0(paste0("x", 2:3), "~1"),
            "z1|t1",
            "z2|t1",
            "z3|t1",
            "z3|t2"
          )
        ]
    )) <
      .1
  )
})

test_that("testing ordered data (delta) vs lavaan with thresholds", {
  library(OpenMx)
  library(mxsem)
  library(lavaan)
  set.seed(2314)

  oneFactorJoint <- myFADataRaw[, c("x1", "x2", "x3", "z1", "z2", "z3")]

  oneFactorJoint$z1 <- mxFactor(oneFactorJoint$z1, levels = c(0, 1))
  oneFactorJoint$z2 <- mxFactor(oneFactorJoint$z2, levels = c(0, 1))
  oneFactorJoint$z3 <- mxFactor(oneFactorJoint$z3, levels = c(0, 1, 2))

  #### Estimate the same model with mxsem ####
  mod_syntax <- "
F1 =~ x1 + x2 + x3 + z1 + z2 + z3
  # Fix thresholds
z1 | -1*t1
z2 |  0*t1
"

  fit_mxsem <- mxsem(
    model = mod_syntax,
    data = oneFactorJoint,
    ordered = c(
      "z1",
      "z2",
      "z3"
    ),
    ordered_parameterization = "delta"
  ) |>
    OpenMx::mxTryHardOrdinal()

  # Same model with lavaan
  fit_lavaan <- lavaan::sem(
    mod_syntax,
    data = oneFactorJoint,
    ordered = c(
      "z1",
      "z2",
      "z3"
    ),
    parameterization = "delta"
  )

  testthat::expect_true(
    max(abs(
      coef(fit_mxsem)[
        c(
          paste0("F1", mxsem::unicode_directed(), paste0("x", 2:3)),
          paste0("F1", mxsem::unicode_directed(), paste0("z", 1:3)),
          paste0("x", 1:3, mxsem::unicode_undirected(), paste0("x", 1:3)),
          paste0("F", 1, mxsem::unicode_undirected(), paste0("F", 1)),
          paste0("one", mxsem::unicode_directed(), paste0("x", 2:3)),
          "z3 I t1",
          "z3 I t2"
        )
      ] -
        coef(fit_lavaan)[
          c(
            paste0("F1", "=~", paste0("x", 2:3)),
            paste0("F1", "=~", paste0("z", 1:3)),
            paste0("x", 1:3, "~~", paste0("x", 1:3)),
            paste0("F", 1, "~~", paste0("F", 1)),
            paste0(paste0("x", 2:3), "~1"),
            "z3|t1",
            "z3|t2"
          )
        ]
    )) <
      .1
  )
})
