test_that("multigroup works", {
  # The following sets up a multigroup model using moderated nonlinear factor analysis
  library(lavaan)
  library(mxsem)

  HS_model <- 'visual  =~ x1 + c(a1, a2)*x2 + c(a3, a4)*x3
               textual =~ x4 + c(a5, a6)*x5 + c(a7, a8)*x6
               speed   =~ x7 + c(a9, a10)*x8 + c(a11, a12)*x9 '

  fit_lavaan <- cfa(
    HS_model,
    data = HolzingerSwineford1939,
    group = "school",
    missing = "ml"
  )

  HS_model_mxsem <- "
visual  =~ x1 + {a1*data.Pasteur + a2*data.GrantWhite}*x2 + {a3*data.Pasteur + a4*data.GrantWhite}*x3
textual =~ x4 + {a5*data.Pasteur + a6*data.GrantWhite}*x5 + {a7*data.Pasteur + a8*data.GrantWhite}*x6
speed   =~ x7 + {a9*data.Pasteur + a10*data.GrantWhite}*x8 + {a11*data.Pasteur + a12*data.GrantWhite}*x9

# Group-specific intercepts
x1 ~ {b1*data.Pasteur + b2*data.GrantWhite}*1
x2 ~ {b3*data.Pasteur + b4*data.GrantWhite}*1
x3 ~ {b5*data.Pasteur + b6*data.GrantWhite}*1
x4 ~ {b7*data.Pasteur + b8*data.GrantWhite}*1
x5 ~ {b9*data.Pasteur + b10*data.GrantWhite}*1
x6 ~ {b11*data.Pasteur + b12*data.GrantWhite}*1
x7 ~ {b13*data.Pasteur + b14*data.GrantWhite}*1
x8 ~ {b15*data.Pasteur + b16*data.GrantWhite}*1
x9 ~ {b17*data.Pasteur + b18*data.GrantWhite}*1

# Group-specific variances
x1 ~~ {exp(c1)*data.Pasteur + exp(c2)*data.GrantWhite}*x1
x2 ~~ {exp(c3)*data.Pasteur + exp(c4)*data.GrantWhite}*x2
x3 ~~ {exp(c5)*data.Pasteur + exp(c6)*data.GrantWhite}*x3
x4 ~~ {exp(c7)*data.Pasteur + exp(c8)*data.GrantWhite}*x4
x5 ~~ {exp(c9)*data.Pasteur + exp(c10)*data.GrantWhite}*x5
x6 ~~ {exp(c11)*data.Pasteur + exp(c12)*data.GrantWhite}*x6
x7 ~~ {exp(c13)*data.Pasteur + exp(c14)*data.GrantWhite}*x7
x8 ~~ {exp(c15)*data.Pasteur + exp(c16)*data.GrantWhite}*x8
x9 ~~ {exp(c17)*data.Pasteur + exp(c18)*data.GrantWhite}*x9
visual ~~ {exp(c19)*data.Pasteur + exp(c20)*data.GrantWhite}*visual + 
  {c21*data.Pasteur + c22*data.GrantWhite}*textual + 
  {c23*data.Pasteur + c24*data.GrantWhite}*speed
textual ~~ {exp(c25)*data.Pasteur + exp(c26)*data.GrantWhite}*textual + 
  {c27*data.Pasteur + c28*data.GrantWhite}*speed
speed ~~ {exp(c29)*data.Pasteur + exp(c30)*data.GrantWhite}*speed
"

  HolzingerSwineford1939$Pasteur <- 1 *
    (HolzingerSwineford1939$school == "Pasteur")
  HolzingerSwineford1939$GrantWhite <- 1 *
    (HolzingerSwineford1939$school == "Grant-White")
  fit_mxsem <- mxsem::mxsem(
    model = HS_model_mxsem,
    data = HolzingerSwineford1939
  ) |>
    OpenMx::mxTryHard()

  testthat::expect_equal(
    -2 * logLik(fit_lavaan),
    -2 * logLik(fit_mxsem),
    tolerance = 1e-4
  )

  # check loadings
  loadings <- paste0("a", 1:12)
  for (loading in loadings) {
    testthat::expect_equal(
      coef(fit_lavaan)[loading],
      coef(fit_mxsem)[loading],
      tolerance = 1e-4
    )
  }
})

test_that("multigroup with parameter table works", {
  # The following sets up a multigroup model using adapted parameter tables
  library(lavaan)
  library(mxsem)

  HS_model <- 'visual  =~ x1 + c(a1_g1, a1_g2)*x2 + c(a2_g1, a2_g2)*x3
               textual =~ x4 + c(a3_g1, a3_g2)*x5 + c(a4_g1, a4_g2)*x6
               speed   =~ x7 + c(a5_g1, a5_g2)*x8 + c(a6_g1, a6_g2)*x9 '

  fit_lavaan <- cfa(
    HS_model,
    data = HolzingerSwineford1939,
    group = "school",
    missing = "ml"
  )

  base_model <- 'visual  =~ x1 + a1*x2 + a2*x3
                 textual =~ x4 + a3*x5 + a4*x6
                 speed   =~ x7 + a5*x8 + a6*x9 '
  pt <- create_parameter_table(
    model = base_model
  )

  pt_g1 <- pt
  pt_g2 <- pt

  pt_g1$parameters$modifier[suppressWarnings(is.na(as.numeric(
    pt_g1$parameters$modifier
  )))] <- paste0(
    pt_g1$parameters$modifier[suppressWarnings(is.na(as.numeric(
      pt_g1$parameters$modifier
    )))],
    "_g1"
  )
  pt_g1$model_name <- "Group_1"

  pt_g2$parameters$modifier[suppressWarnings(is.na(as.numeric(
    pt_g2$parameters$modifier
  )))] <- paste0(
    pt_g2$parameters$modifier[suppressWarnings(is.na(as.numeric(
      pt_g2$parameters$modifier
    )))],
    "_g2"
  )
  pt_g2$model_name <- "Group_2"

  fit_mxsem <- OpenMx::mxModel(
    name = "Multigroup",
    mxFitFunctionMultigroup(groups = c("Group_1", "Group_2")),
    mxsem(
      model = pt_g1,
      data = HolzingerSwineford1939[
        HolzingerSwineford1939$school == "Pasteur",
      ]
    ),
    mxsem(
      model = pt_g2,
      data = HolzingerSwineford1939[
        HolzingerSwineford1939$school == "Grant-White",
      ]
    )
  ) |>
    OpenMx::mxTryHard()

  testthat::expect_equal(
    -2 * logLik(fit_lavaan),
    -2 * logLik(fit_mxsem),
    tolerance = 1e-4
  )

  # check loadings
  loadings <- paste0(rep(paste0("a", 1:6), each = 2), rep(c("_g1", "g_2"), 6))
  for (loading in loadings) {
    testthat::expect_equal(
      coef(fit_lavaan)[loading],
      coef(fit_mxsem)[loading],
      tolerance = 1e-4
    )
  }
})
