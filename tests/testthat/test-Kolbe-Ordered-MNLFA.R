test_that("Testing MNLFA from ", {
  # NOTE: this test compares against `fitConfig`, the reference model from
  # https://osf.io/527zr, which is not created anywhere in this file. The test
  # is skipped until the reference model code is added.
  testthat::skip_if_not_installed("mokken")
  testthat::skip_if_not_installed("dplyr")
  testthat::skip_if_not(exists("fitConfig"),
    "reference model 'fitConfig' from https://osf.io/527zr is not available")
  # The following is copied directly from Laura Kolbe, Terrence D. Jorgensen, Suzanne Jak, and Dylan Molenaar
  # at https://osf.io/527zr

  set.seed(123)

  ### Laura Kolbe
  ### Last updated: 22 February 2022
  ### MNLFA in OpenMx with mokken::DS14 data.
  ### Supplementary material

  ## -------------------------------
  ## Step 1: Install and load OpenMx
  ## -------------------------------

  library(OpenMx)
  library(dplyr)
  ## -----------------------------
  ## Step 2: Load and prepare data
  ## -----------------------------

  library(mokken)

  ## Load data
  data("DS14", package = "mokken")

  ## Save as data frame
  DS14 <- data.frame(DS14)

  ## Recode negatively worded items
  DS14$Si1 <- 4 - DS14$Si1.
  DS14$Si3 <- 4 - DS14$Si3.

  ## Standardize age
  DS14$Age <- round((DS14$Age - mean(DS14$Age)) / sd(DS14$Age))
  # mean-centering age is another option, but caused convergence difficulties with
  # this dataset

  ## Change order of variables
  DS14 <- DS14[, c(
    "Male",
    "Age",
    "Si1",
    "Si3",
    "Si6",
    "Si8",
    "Si10",
    "Si11",
    "Si14",
    "Na2",
    "Na4",
    "Na5",
    "Na7",
    "Na9",
    "Na12",
    "Na13"
  )]

  #### Same model with mxsem ####
  library(mxsem)
  mnlfa_syntax <- "
==== MNLFA ====

SI =~ {lSi_1  := lSi0_1  + lSi1_1*data.Age  + lSi2_1*data.Male }*Si1  +
      {lSi_3  := lSi0_3  + lSi1_3*data.Age  + lSi2_3*data.Male }*Si3  +
      {lSi_6  := lSi0_6  + lSi1_6*data.Age  + lSi2_6*data.Male }*Si6  +
      {lSi_8  := lSi0_8  + lSi1_8*data.Age  + lSi2_8*data.Male }*Si8  +
      {lSi_10 := lSi0_10 + lSi1_10*data.Age + lSi2_10*data.Male}*Si10 +
      {lSi_11 := lSi0_11 + lSi1_11*data.Age + lSi2_11*data.Male}*Si11 +
      {lSi_14 := lSi0_14 + lSi1_14*data.Age + lSi2_14*data.Male}*Si14

NA =~ {lNa_2  := lNa0_2  + lNa1_2*data.Age  + lNa2_2*data.Male }*Na2  +
      {lNa_4  := lNa0_4  + lNa1_4*data.Age  + lNa2_4*data.Male }*Na4  +
      {lNa_5  := lNa0_5  + lNa1_5*data.Age  + lNa2_5*data.Male }*Na5  +
      {lNa_7  := lNa0_7  + lNa1_7*data.Age  + lNa2_7*data.Male }*Na7  +
      {lNa_9  := lNa0_9  + lNa1_9*data.Age  + lNa2_9*data.Male }*Na9  +
      {lNa_12 := lNa0_12 + lNa1_12*data.Age + lNa2_12*data.Male}*Na12 +
      {lNa_13 := lNa0_13 + lNa1_13*data.Age + lNa2_13*data.Male}*Na13

SI ~~ 1*SI
NA ~~ 1*NA + {cov := cov0  + cov1*data.Age  + cov2*data.Male }*SI

Si1  ~~ {vSi_1  := exp(vSi0_1  + vSi1_1*data.Age  + vSi2_1*data.Male )}*Si1
Si3  ~~ {vSi_3  := exp(vSi0_3  + vSi1_3*data.Age  + vSi2_3*data.Male )}*Si3
Si6  ~~ {vSi_6  := exp(vSi0_6  + vSi1_6*data.Age  + vSi2_6*data.Male )}*Si6
Si8  ~~ {vSi_8  := exp(vSi0_8  + vSi1_8*data.Age  + vSi2_8*data.Male )}*Si8
Si10 ~~ {vSi_10 := exp(vSi0_10 + vSi1_10*data.Age + vSi2_10*data.Male)}*Si10
Si11 ~~ {vSi_11 := exp(vSi0_11 + vSi1_11*data.Age + vSi2_11*data.Male)}*Si11
Si14 ~~ {vSi_14 := exp(vSi0_14 + vSi1_14*data.Age + vSi2_14*data.Male)}*Si14

Na2  ~~ {vNa_2  := exp(vNa0_2  + vNa1_2*data.Age  + vNa2_2*data.Male )}*Na2
Na4  ~~ {vNa_4  := exp(vNa0_4  + vNa1_4*data.Age  + vNa2_4*data.Male )}*Na4
Na5  ~~ {vNa_5  := exp(vNa0_5  + vNa1_5*data.Age  + vNa2_5*data.Male )}*Na5
Na7  ~~ {vNa_7  := exp(vNa0_7  + vNa1_7*data.Age  + vNa2_7*data.Male )}*Na7
Na9  ~~ {vNa_9  := exp(vNa0_9  + vNa1_9*data.Age  + vNa2_9*data.Male )}*Na9
Na12 ~~ {vNa_12 := exp(vNa0_12 + vNa1_12*data.Age + vNa2_12*data.Male)}*Na12
Na13 ~~ {vNa_13 := exp(vNa0_13 + vNa1_13*data.Age + vNa2_13*data.Male)}*Na13

Si1  ~ {iSi_1  := iSi0_1  + iSi1_1*data.Age  + iSi2_1*data.Male }*1
Si3  ~ {iSi_3  := iSi0_3  + iSi1_3*data.Age  + iSi2_3*data.Male }*1
Si6  ~ {iSi_6  := iSi0_6  + iSi1_6*data.Age  + iSi2_6*data.Male }*1
Si8  ~ {iSi_8  := iSi0_8  + iSi1_8*data.Age  + iSi2_8*data.Male }*1
Si10 ~ {iSi_10 := iSi0_10 + iSi1_10*data.Age + iSi2_10*data.Male}*1
Si11 ~ {iSi_11 := iSi0_11 + iSi1_11*data.Age + iSi2_11*data.Male}*1
Si14 ~ {iSi_14 := iSi0_14 + iSi1_14*data.Age + iSi2_14*data.Male}*1

Na2  ~ {iNa_2  := iNa0_2  + iNa1_2*data.Age  + iNa2_2*data.Male }*1
Na4  ~ {iNa_4  := iNa0_4  + iNa1_4*data.Age  + iNa2_4*data.Male }*1
Na5  ~ {iNa_5  := iNa0_5  + iNa1_5*data.Age  + iNa2_5*data.Male }*1
Na7  ~ {iNa_7  := iNa0_7  + iNa1_7*data.Age  + iNa2_7*data.Male }*1
Na9  ~ {iNa_9  := iNa0_9  + iNa1_9*data.Age  + iNa2_9*data.Male }*1
Na12 ~ {iNa_12 := iNa0_12 + iNa1_12*data.Age + iNa2_12*data.Male}*1
Na13 ~ {iNa_13 := iNa0_13 + iNa1_13*data.Age + iNa2_13*data.Male}*1
  
  Si1  | {tSi1_1 := tSi1_0 + tSi1_1a*data.Age + tSi1_1m*data.Male}*t1 +
        {tSi1_2 := tSi1_1 + exp(tSi1_2a + tSi1_2b*data.Age + tSi1_2c*data.Male)}*t2 +
        {tSi1_3 := tSi1_2 + exp(tSi1_3a + tSi1_3b*data.Age + tSi1_3c*data.Male)}*t3

Si3  | {tSi3_1 := tSi3_0 + tSi3_1a*data.Age + tSi3_1m*data.Male}*t1 +
        {tSi3_2 := tSi3_1 + exp(tSi3_2a + tSi3_2b*data.Age + tSi3_2c*data.Male)}*t2 +
        {tSi3_3 := tSi3_2 + exp(tSi3_3a + tSi3_3b*data.Age + tSi3_3c*data.Male)}*t3

Si6  | {tSi6_1 := tSi6_0 + tSi6_1a*data.Age + tSi6_1m*data.Male}*t1 +
        {tSi6_2 := tSi6_1 + exp(tSi6_2a + tSi6_2b*data.Age + tSi6_2c*data.Male)}*t2 +
        {tSi6_3 := tSi6_2 + exp(tSi6_3a + tSi6_3b*data.Age + tSi6_3c*data.Male)}*t3

Si8  | {tSi8_1 := tSi8_0 + tSi8_1a*data.Age + tSi8_1m*data.Male}*t1 +
        {tSi8_2 := tSi8_1 + exp(tSi8_2a + tSi8_2b*data.Age + tSi8_2c*data.Male)}*t2 +
        {tSi8_3 := tSi8_2 + exp(tSi8_3a + tSi8_3b*data.Age + tSi8_3c*data.Male)}*t3

Si10 | {tSi10_1 := tSi10_0 + tSi10_1a*data.Age + tSi10_1m*data.Male}*t1 +
        {tSi10_2 := tSi10_1 + exp(tSi10_2a + tSi10_2b*data.Age + tSi10_2c*data.Male)}*t2 +
        {tSi10_3 := tSi10_2 + exp(tSi10_3a + tSi10_3b*data.Age + tSi10_3c*data.Male)}*t3

Si11 | {tSi11_1 := tSi11_0 + tSi11_1a*data.Age + tSi11_1m*data.Male}*t1 +
        {tSi11_2 := tSi11_1 + exp(tSi11_2a + tSi11_2b*data.Age + tSi11_2c*data.Male)}*t2 +
        {tSi11_3 := tSi11_2 + exp(tSi11_3a + tSi11_3b*data.Age + tSi11_3c*data.Male)}*t3

Si14 | {tSi14_1 := tSi14_0 + tSi14_1a*data.Age + tSi14_1m*data.Male}*t1 +
        {tSi14_2 := tSi14_1 + exp(tSi14_2a + tSi14_2b*data.Age + tSi14_2c*data.Male)}*t2 +
        {tSi14_3 := tSi14_2 + exp(tSi14_3a + tSi14_3b*data.Age + tSi14_3c*data.Male)}*t3


      Na2  | {tNa2_1 := tNa2_0 + tNa2_1a*data.Age + tNa2_1m*data.Male}*t1 +
        {tNa2_2 := tNa2_1 + exp(tNa2_2a + tNa2_2b*data.Age + tNa2_2c*data.Male)}*t2 +
        {tNa2_3 := tNa2_2 + exp(tNa2_3a + tNa2_3b*data.Age + tNa2_3c*data.Male)}*t3

Na4  | {tNa4_1 := tNa4_0 + tNa4_1a*data.Age + tNa4_1m*data.Male}*t1 +
        {tNa4_2 := tNa4_1 + exp(tNa4_2a + tNa4_2b*data.Age + tNa4_2c*data.Male)}*t2 +
        {tNa4_3 := tNa4_2 + exp(tNa4_3a + tNa4_3b*data.Age + tNa4_3c*data.Male)}*t3

Na5  | {tNa5_1 := tNa5_0 + tNa5_1a*data.Age + tNa5_1m*data.Male}*t1 +
        {tNa5_2 := tNa5_1 + exp(tNa5_2a + tNa5_2b*data.Age + tNa5_2c*data.Male)}*t2 +
        {tNa5_3 := tNa5_2 + exp(tNa5_3a + tNa5_3b*data.Age + tNa5_3c*data.Male)}*t3

Na7  | {tNa7_1 := tNa7_0 + tNa7_1a*data.Age + tNa7_1m*data.Male}*t1 +
        {tNa7_2 := tNa7_1 + exp(tNa7_2a + tNa7_2b*data.Age + tNa7_2c*data.Male)}*t2 +
        {tNa7_3 := tNa7_2 + exp(tNa7_3a + tNa7_3b*data.Age + tNa7_3c*data.Male)}*t3

Na9  | {tNa9_1 := tNa9_0 + tNa9_1a*data.Age + tNa9_1m*data.Male}*t1 +
        {tNa9_2 := tNa9_1 + exp(tNa9_2a + tNa9_2b*data.Age + tNa9_2c*data.Male)}*t2 +
        {tNa9_3 := tNa9_2 + exp(tNa9_3a + tNa9_3b*data.Age + tNa9_3c*data.Male)}*t3

Na12 | {tNa12_1 := tNa12_0 + tNa12_1a*data.Age + tNa12_1m*data.Male}*t1 +
        {tNa12_2 := tNa12_1 + exp(tNa12_2a + tNa12_2b*data.Age + tNa12_2c*data.Male)}*t2 +
        {tNa12_3 := tNa12_2 + exp(tNa12_3a + tNa12_3b*data.Age + tNa12_3c*data.Male)}*t3

Na13 | {tNa13_1 := tNa13_0 + tNa13_1a*data.Age + tNa13_1m*data.Male}*t1 +
        {tNa13_2 := tNa13_1 + exp(tNa13_2a + tNa13_2b*data.Age + tNa13_2c*data.Male)}*t2 +
        {tNa13_3 := tNa13_2 + exp(tNa13_3a + tNa13_3b*data.Age + tNa13_3c*data.Male)}*t3

"

  library(mxsem)
  DS14 <- DS14 |>
    mutate(across(c(matches("^Na"), matches("^Si")), function(x) {
      case_when(x == 0 ~ 1, .default = x)
    })) |>
    mutate(across(matches("^Na"), ordered)) |>
    mutate(across(matches("^Si"), ordered))

  mnlfa_model <- mxsem(
    model = mnlfa_syntax,
    data = DS14,
    # we scaled the latent variables manually,
    # so we will set all automatic scalings to FALSE:
    scale_loadings = FALSE,
    scale_latent_variances = FALSE,
    ordered = DS14 |>
      dplyr::select(matches("^Na"), matches("^Si")) |>
      colnames()
  )

  mnlfa_model <- mxRun(mnlfa_model)

  #### Comparison ####

  testthat::expect_equal(
    logLik(fitConfig),
    logLik(mnlfa_model),
    tolerance = 0.001
  )

  # Intercepts of regression coefficients:
  testthat::expect_lt(
    max(abs(
      fitConfig$matT0$values -
        c(
          coef(mnlfa_model)[grepl("^iSi0_", names(coef(mnlfa_model)))],
          coef(mnlfa_model)[grepl("^iNa0_", names(coef(mnlfa_model)))]
        )
    )),
    0.001
  )

  # Regression coefficients for Age
  testthat::expect_lt(
    max(abs(
      fitConfig$matB2$values -
        c(
          coef(mnlfa_model)[grepl("^iSi1_", names(coef(mnlfa_model)))],
          coef(mnlfa_model)[grepl("^iNa1_", names(coef(mnlfa_model)))]
        )
    )),
    0.001
  )

  # Regression coefficients for Gender
  testthat::expect_lt(
    max(abs(
      fitConfig$matB1$values -
        c(
          coef(mnlfa_model)[grepl("^iSi2_", names(coef(mnlfa_model)))],
          coef(mnlfa_model)[grepl("^iNa2_", names(coef(mnlfa_model)))]
        )
    )),
    0.001
  )

  # Expectations
  dim_names <- dimnames(mxGetExpected(fitConfig, "covariance"))
  testthat::expect_lt(
    max(abs(
      mxGetExpected(fitConfig, "covariance") -
        mxGetExpected(mnlfa_model, "covariance")[dim_names[[1]], dim_names[[2]]]
    )),
    0.001
  )

  testthat::expect_lt(
    max(abs(
      mxGetExpected(fitConfig, "means") -
        mxGetExpected(mnlfa_model, "means")[, dim_names[[2]]]
    )),
    0.001
  )

  # Model matrices
  testthat::expect_lt(
    max(abs(
      mxEval(A, mnlfa_model, compute = TRUE)[dim_names[[1]], c("SI", "NA")] -
        mxEval(matL, fitConfig, compute = TRUE)
    )),
    0.001
  )

  testthat::expect_lt(
    max(abs(
      mxEval(S, mnlfa_model, compute = TRUE)[dim_names[[1]], dim_names[[2]]] -
        mxEval(matE, fitConfig, compute = TRUE)
    )),
    0.001
  )

  testthat::expect_lt(
    max(abs(
      mxEval(M, mnlfa_model, compute = TRUE)[, dim_names[[2]]] -
        mxEval(matM, fitConfig, compute = TRUE)
    )),
    0.001
  )
})
