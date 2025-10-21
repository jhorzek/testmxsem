test_that("multiplication works", {
  # All models below are copy pasted from The Change Lab at
  # https://thechangelab.stanford.edu/tutorials/growth-modeling/modeling-change-latent-vars-ordinal-indicators-lavaan/
  library(mxsem)
  library(lavaan)
  library(dplyr)

  compare_models <- function(fit_lavaan, fit_mxsem) {
    coef_lavaan <- coef(fit_lavaan)
    coef_lavaan <- coef_lavaan[unique(names(coef_lavaan))]
    names(coef_lavaan) <- names(coef_lavaan) |>
      gsub(pattern = "=~", replacement = mxsem::unicode_directed(), x = _) |>
      gsub(pattern = "~~", replacement = mxsem::unicode_undirected(), x = _) |>
      gsub(pattern = "|", replacement = " I ", x = _, fixed = TRUE)

    testthat::expect_true(all(
      abs(coef(fit_mxsem)[names(coef_lavaan)] - coef_lavaan) < .001
    ))
  }

  filepath <- "https://raw.githubusercontent.com/LRI-2/Data/main/GrowthModeling/ECLS_Behavior.dat"

  #read in the text data file using the url() function
  dat <- read.table(file = url(filepath), na.strings = ".")

  names(dat) <- c(
    "id",
    "p1_sc",
    "p1_soc",
    "p1_sad",
    "p1_imp",
    "p2_sc",
    "p2_soc",
    "p2_sad",
    "p2_imp",
    "p4_sc",
    "p4_soc",
    "p4_sad",
    "p4_imp",
    "t1_sc",
    "t1_intp",
    "t1_ext",
    "t1_int",
    "t2_sc",
    "t2_intp",
    "t2_ext",
    "t2_int",
    "t4_sc",
    "t4_intp",
    "t4_ext",
    "t4_int"
  )

  ordered <- c(
    "t1_sc",
    "t1_intp",
    "t1_ext",
    "t2_sc",
    "t2_intp",
    "t2_ext",
    "t4_sc",
    "t4_intp",
    "t4_ext"
  )

  #selecting only the teacher reports
  dat <- dat[, c("id", ordered)]

  configural_invar <- ' #opening quote
#factor loadings
  eta1 =~ 1*t1_sc + #for identification
          t1_intp + 
          t1_ext
  eta2 =~ 1*t2_sc + #for identification
          t2_intp + 
          t2_ext
  eta3 =~ 1*t4_sc + #for identification
          t4_intp + 
          t4_ext
                       
#latent variable variances
   eta1~~eta1 
   eta2~~eta2
   eta3~~eta3
   
#latent variable covariances
   eta1~~eta2
   eta1~~eta3
   eta2~~eta3

#latent variable means
   eta1~0*1 #for scaling
   eta2~0*1 #for scaling
   eta3~0*1 #for scaling
   
#propensity variances
   t1_sc  ~~ 1*t1_sc
   t1_intp~~ 1*t1_intp
   t1_ext ~~ 1*t1_ext
   t2_sc  ~~ 1*t2_sc
   t2_intp~~ 1*t2_intp
   t2_ext ~~ 1*t2_ext
   t4_sc  ~~ 1*t4_sc
   t4_intp~~ 1*t4_intp
   t4_ext ~~ 1*t4_ext

#unique covariances

#observed variable intercepts/thresholds (4 categories = 3 thresholds)
   t1_sc   |t1 + t2 + t3
   t1_intp |t1 + t2 + t3
   t1_ext  |t1 + t2 + t3
   t2_sc   |t1 + t2 + t3
   t2_intp |t1 + t2 + t3
   t2_ext  |t1 + t2 + t3
   t4_sc   |t1 + t2 + t3
   t4_intp |t1 + t2 + t3
   t4_ext  |t1 + t2 + t3
'

  dat <- dat[complete.cases(dat), ] |>
    mutate(across(
      all_of(ordered),
      function(x) factor(x, ordered = TRUE)
    ))

  fit_lavaan <- cfa(
    configural_invar,
    data = dat,
    parameterization = "theta",
    ordered = ordered
  )

  fit_mxsem <- mxsem::mxsem(
    model = configural_invar,
    data = dat,
    ordered_parameterization = "theta",
    ordered = ordered
  ) |>
    OpenMx::mxTryHardOrdinal()

  compare_models(fit_lavaan = fit_lavaan, fit_mxsem = fit_mxsem)

  # same thing but with delta
  configural_invar <- ' #opening quote
#factor loadings
  eta1 =~ 1*t1_sc + #for identification
          t1_intp + 
          t1_ext
  eta2 =~ 1*t2_sc + #for identification
          t2_intp + 
          t2_ext
  eta3 =~ 1*t4_sc + #for identification
          t4_intp + 
          t4_ext
                       
#latent variable variances
   eta1~~eta1 
   eta2~~eta2
   eta3~~eta3
   
#latent variable covariances
   eta1~~eta2
   eta1~~eta3
   eta2~~eta3

#latent variable means
   eta1~0*1 #for scaling
   eta2~0*1 #for scaling
   eta3~0*1 #for scaling

#observed variable intercepts/thresholds (4 categories = 3 thresholds)
   t1_sc   |t1 + t2 + t3
   t1_intp |t1 + t2 + t3
   t1_ext  |t1 + t2 + t3
   t2_sc   |t1 + t2 + t3
   t2_intp |t1 + t2 + t3
   t2_ext  |t1 + t2 + t3
   t4_sc   |t1 + t2 + t3
   t4_intp |t1 + t2 + t3
   t4_ext  |t1 + t2 + t3
'
  fit_lavaan <- cfa(
    configural_invar,
    data = dat,
    parameterization = "delta",
    ordered = ordered
  )

  fit_mxsem <- mxsem::mxsem(
    model = configural_invar,
    data = dat,
    ordered_parameterization = "delta",
    ordered = ordered
  ) |>
    OpenMx::mxTryHardOrdinal()

  compare_models(fit_lavaan = fit_lavaan, fit_mxsem = fit_mxsem)

  weak_invar <- ' #opening quote
#factor loadings
  eta1 =~ 1*t1_sc + #for identification
          lambda_i*t1_intp + 
          lambda_e*t1_ext
  eta2 =~ 1*t2_sc + #for identification
          lambda_i*t2_intp + 
          lambda_e*t2_ext
  eta3 =~ 1*t4_sc + #for identification
          lambda_i*t4_intp + 
          lambda_e*t4_ext
                       
#latent variable variances
   eta1~~eta1 
   eta2~~eta2
   eta3~~eta3
   
#latent variable covariances
   eta1~~eta2
   eta1~~eta3
   eta2~~eta3

#latent variable means
   eta1~0*1 #for scaling
   eta2~0*1 #for scaling
   eta3~0*1 #for scaling
   
# #propensity variances
#    t1_sc  ~~ 1*t1_sc
#    t1_intp~~ 1*t1_intp
#    t1_ext ~~ 1*t1_ext
#    t2_sc  ~~ 1*t2_sc
#    t2_intp~~ 1*t2_intp
#    t2_ext ~~ 1*t2_ext
#    t4_sc  ~~ 1*t4_sc
#    t4_intp~~ 1*t4_intp
#    t4_ext ~~ 1*t4_ext

#unique covariances
   
   
#observed variable intercepts
   t1_sc   |t1 + t2 + t3
   t1_intp |t1 + t2 + t3
   t1_ext  |t1 + t2 + t3
   t2_sc   |t1 + t2 + t3
   t2_intp |t1 + t2 + t3
   t2_ext  |t1 + t2 + t3
   t4_sc   |t1 + t2 + t3
   t4_intp |t1 + t2 + t3
   t4_ext  |t1 + t2 + t3
' #closing quote

  fit_lavaan <- cfa(
    weak_invar,
    data = dat,
    parameterization = "theta",
    ordered = ordered
  )

  fit_mxsem <- mxsem::mxsem(
    model = weak_invar,
    data = dat,
    ordered_parameterization = "theta",
    ordered = ordered
  ) |>
    OpenMx::mxTryHardOrdinal()

  compare_models(fit_lavaan = fit_lavaan, fit_mxsem = fit_mxsem)

  strong_invar <- ' #opening quote
#factor loadings
  eta1 =~ 1*t1_sc + #for identification
          lambda_i*t1_intp + 
          lambda_e*t1_ext
  eta2 =~ 1*t2_sc + #for identification
          lambda_i*t2_intp + 
          lambda_e*t2_ext
  eta3 =~ 1*t4_sc + #for identification
          lambda_i*t4_intp + 
          lambda_e*t4_ext
                       
#latent variable variances
   eta1~~eta1 
   eta2~~eta2
   eta3~~eta3
   
#latent variable covariances
   eta1~~eta2
   eta1~~eta3
   eta2~~eta3

#latent variable means
   eta1~0*1 #for scaling
   eta2~int_1*1 #free
   eta3~int_2*1 #free
   
# #propensity variances
#    t1_sc  ~~ 1*t1_sc
#    t1_intp~~ 1*t1_intp
#    t1_ext ~~ 1*t1_ext
#    t2_sc  ~~ 1*t2_sc
#    t2_intp~~ 1*t2_intp
#    t2_ext ~~ 1*t2_ext
#    t4_sc  ~~ 1*t4_sc
#    t4_intp~~ 1*t4_intp
#    t4_ext ~~ 1*t4_ext

#unique covariances
   
   
#observed variable intercepts (now with equality constraints)
   t1_sc   |tau_s1*t1 + tau_s2*t2 + tau_s3*t3
   t1_intp |tau_i1*t1 + tau_i2*t2 + tau_i3*t3
   t1_ext  |tau_e1*t1 + tau_e2*t2 + tau_e3*t3
   t2_sc   |tau_s1*t1 + tau_s2*t2 + tau_s3*t3
   t2_intp |tau_i1*t1 + tau_i2*t2 + tau_i3*t3
   t2_ext  |tau_e1*t1 + tau_e2*t2 + tau_e3*t3
   t4_sc   |tau_s1*t1 + tau_s2*t2 + tau_s3*t3
   t4_intp |tau_i1*t1 + tau_i2*t2 + tau_i3*t3
   t4_ext  |tau_e1*t1 + tau_e2*t2 + tau_e3*t3
' #closing quote

  fit_lavaan <- cfa(
    strong_invar,
    data = dat,
    parameterization = "theta",
    ordered = ordered
  )

  fit_mxsem <- mxsem::mxsem(
    model = strong_invar,
    data = dat,
    ordered_parameterization = "theta",
    ordered = ordered
  ) |>
    OpenMx::mxTryHardOrdinal()

  compare_models(fit_lavaan = fit_lavaan, fit_mxsem = fit_mxsem)

  # Final model
  growth_invar <- ' #opening quote
#factor loadings
  eta1 =~ 1*t1_sc + #for identification
          lambda_i*t1_intp + 
          lambda_e*t1_ext
  eta2 =~ 1*t2_sc + #for identification
          lambda_i*t2_intp + 
          lambda_e*t2_ext
  eta3 =~ 1*t4_sc + #for identification
          lambda_i*t4_intp + 
          lambda_e*t4_ext
                       
#latent variable variances
   eta1~~psi*eta1 #equality constraints
   eta2~~psi*eta2
   eta3~~psi*eta3
   
#latent variable covariances
   eta1~~0*eta2 #fixed to zero
   eta1~~0*eta3
   eta2~~0*eta3

#latent variable means
   eta1~0*1 #fixed to zero 
   eta2~0*1 
   eta3~0*1 
   
# #propensity variances
#    t1_sc  ~~ 1*t1_sc
#    t1_intp~~ 1*t1_intp
#    t1_ext ~~ 1*t1_ext
#    t2_sc  ~~ 1*t2_sc
#    t2_intp~~ 1*t2_intp
#    t2_ext ~~ 1*t2_ext
#    t4_sc  ~~ 1*t4_sc
#    t4_intp~~ 1*t4_intp
#    t4_ext ~~ 1*t4_ext

#unique covariances
   
   
#observed variable intercepts
   t1_sc   |tau_s1*t1 + tau_s2*t2 + tau_s3*t3
   t1_intp |tau_i1*t1 + tau_i2*t2 + tau_i3*t3
   t1_ext  |tau_e1*t1 + tau_e2*t2 + tau_e3*t3
   t2_sc   |tau_s1*t1 + tau_s2*t2 + tau_s3*t3
   t2_intp |tau_i1*t1 + tau_i2*t2 + tau_i3*t3
   t2_ext  |tau_e1*t1 + tau_e2*t2 + tau_e3*t3
   t4_sc   |tau_s1*t1 + tau_s2*t2 + tau_s3*t3
   t4_intp |tau_i1*t1 + tau_i2*t2 + tau_i3*t3
   t4_ext  |tau_e1*t1 + tau_e2*t2 + tau_e3*t3
   
#second-order latent basis growth
  #growth factors
   xi_1 =~ 1*eta1+ #intercept factor
           1*eta2+
           1*eta3
   xi_2 =~ 0*eta1+  #latent basis slope factor
           1*eta2+
           3*eta3
  #factor variances & covariance
    xi_1~~xi_1
    xi_2~~xi_2
    xi_1~~xi_2
  #factor intercepts
    xi_1~0*1 #for scaling
    xi_2~int_1*1
' #closing quote

  fit_lavaan <- lavaan::sem(
    growth_invar,
    data = dat,
    parameterization = "theta",
    ordered = ordered
  )

  fit_mxsem <- mxsem::mxsem(
    model = growth_invar,
    data = dat,
    ordered_parameterization = "theta",
    ordered = ordered
  ) |>
    OpenMx::mxTryHardOrdinal()

  compare_models(fit_lavaan = fit_lavaan, fit_mxsem = fit_mxsem)
})
