context("Test extraction model eefun utilies for merMod objects")
# library(MASS, quietly = TRUE)
# library(lme4, quietly = TRUE)
# Using VerbAagg dataset because it's including in lme4, not because it makes
# sense.
data("VerbAgg", package = 'lme4')
testdt   <- VerbAgg
testdt$id <- as.integer(testdt$id)
testdt$y  <- testdt$r2 == 'Y'
testdt_id1 <- subset(testdt, id == 1)
m <- lme4::glmer(y ~ Gender + (1|id), data = testdt, family = binomial(link = 'logit'))
theta <- unlist(lme4::getME(m, c('beta', 'theta')))

rf  <- grab_fixed_formula(m)
X   <- grab_design_matrix(data = testdt_id1, rhs_formula = rf)
Y   <- grab_response(data = testdt_id1, formula = formula(m))
lnk <- m@resp$family$linkinv

test_that("model utilities worked", {
  expect_equal(rf, ~ Gender)
  expect_equal(X, matrix(1, nrow = 24, ncol = 2), check.attributes = FALSE)
  expect_equal(Y, subset(testdt, id == 1)$y, check.attributes = FALSE)
})

test_that("binomial integrand returns numeric values", {
  x <- binomial_integrand(b = c(0, 1), response = Y, xmatrix = X, parms = theta,
                          linkinv = lnk )
  expect_is(x, 'numeric')
})

test_that("binomial objFun returns single value", {
  x <- objFun_glmerMod_binomial(response = Y,
                                xmatrix  = X,
                                parms    = theta,
                                linkinv  = lnk )
  expect_is(x, 'numeric')
})

test_that("objFun_merMod returns function for binomial family", {
  x <- objFun_merMod(family   = 'binomial',
                       response = Y,
                       xmatrix  = X,
                       parms    = theta,
                       linkinv  = lnk )
  expect_is(x, 'function')
})

test_that("grab_psiFUN.merMod returns function for binomial family", {
  ee_glmer <- grab_psiFUN(m, testdt_id1)
  expect_is(ee_glmer, 'function')
})

test_that("eefun.merMod evaluates when passed theta", {
  ee_glmer <- grab_psiFUN(m, data = testdt_id1)
  x <- ee_glmer(theta)
  expect_is(x, 'numeric')
})

data("sleepstudy", package = "lme4")
m_lmer <- lme4::lmer(Reaction ~ Days + (1 | Subject), data = sleepstudy, REML = FALSE)
theta_lmer <- unlist(lme4::getME(m_lmer, c("beta", "theta", "sigma")))
sleep_308 <- subset(sleepstudy, Subject == "308")

test_that("objFun_merMod handles gaussian family and rejects unsupported links", {
  expect_is(objFun_merMod(family = "gaussian"), "function")
  expect_error(
    objFun_merMod(family = "gaussian", link = "log"),
    "Objective function for this link/family not defined"
  )
})

test_that("objFun_lmerMod_gaussian matches lme4 logLik", {
  fm_lmer <- grab_fixed_formula(m_lmer)
  lnk_lmer <- stats::family(m_lmer)$linkinv
  ll_by_subj <- vapply(
    split(sleepstudy, sleepstudy$Subject),
    function(d) {
      X_i <- grab_design_matrix(data = d, rhs_formula = fm_lmer)
      Y_i <- grab_response(data = d, formula = stats::formula(m_lmer, fixed.only = TRUE))
      objFun_lmerMod_gaussian(
        parms = theta_lmer,
        response = Y_i,
        xmatrix = X_i,
        linkinv = lnk_lmer
      )
    },
    numeric(1)
  )
  expect_equal(sum(ll_by_subj), as.numeric(stats::logLik(m_lmer)), tolerance = 1e-10)
})

test_that("grab_psiFUN.merMod works for lmerMod objects with factor grouping", {
  expect_warning(ee_lmer <- grab_psiFUN(m_lmer, sleep_308), NA)
  expect_is(ee_lmer, "function")
  val <- ee_lmer(theta_lmer)
  expect_is(val, "numeric")
  expect_length(val, length(theta_lmer))
})

test_that("grab_psiFUN.merMod rejects REML fits and non-intercept random effects", {
  m_reml <- lme4::lmer(Reaction ~ Days + (1 | Subject), data = sleepstudy, REML = TRUE)
  expect_error(grab_psiFUN(m_reml, sleep_308), "REML = FALSE")

  m_slope_only <- lme4::lmer(Reaction ~ Days + (0 + Days | Subject), data = sleepstudy, REML = FALSE)
  expect_error(
    grab_psiFUN(m_slope_only, sleep_308),
    "grab_psiFUN.merMod currently only handles a single random intercept"
  )

  m_int_slope <- lme4::lmer(Reaction ~ Days + (Days | Subject), data = sleepstudy, REML = FALSE)
  expect_error(
    grab_psiFUN(m_int_slope, sleep_308),
    "grab_psiFUN.merMod currently only handles a single random intercept"
  )
})

test_that("m_estimate recovers lmerMod ML estimates using grab_psiFUN", {
  lmer_eefun <- function(data, model) {
    f <- grab_psiFUN(model, data)
    function(theta) f(theta)
  }
  fit_geex <- m_estimate(
    estFUN = lmer_eefun,
    data = sleepstudy,
    units = "Subject",
    root_control = setup_root_control(start = theta_lmer * 0.9),
    outer_args = list(model = m_lmer)
  )
  expect_equal(coef(fit_geex), theta_lmer, tolerance = 1e-5, check.attributes = FALSE)
  expect_true(all(is.finite(vcov(fit_geex))))
})
