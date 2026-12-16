# estimators.R: propensity models, (generalized) overlap weights, Hajek risks, stratified ward bootstrap.
suppressPackageStartupMessages({ library(lme4); library(parallel) })

# Binary PS. ward = "re" (random intercept, prediction includes the ward BLUP, as in kerala_ps_ow.Rmd),
# "none" (covariates only), "fe" (ward fixed effects).
ps_binary <- function(dat, trt, covs, ward = "re", nAGQ = 0) {
  if (ward == "re") {
    f <- as.formula(paste(trt, "~", covs, "+ (1 | ward)"))
    m <- suppressMessages(suppressWarnings(glmer(f, data = dat, family = binomial, nAGQ = nAGQ)))
    return(as.numeric(predict(m, type = "response")))
  }
  rhs <- if (ward == "fe") paste(covs, "+ ward") else covs
  m <- suppressWarnings(glm(as.formula(paste(trt, "~", rhs)), data = dat, family = binomial))
  as.numeric(fitted(m))
}

# Three-arm PS as a nested (sequential) logit: P(notified) and P(in-person | notified), each with its own
# ward term. P(none) = 1 - p1, P(broad) = p1 (1 - p2), P(in-person) = p1 p2. A proper multinomial probability model.
# p2 is fitted on notified households and predicted for everyone (ward BLUP included; a ward with no notified
# household gets BLUP 0 under "re", and the covariate-only prediction under "fe").
ps_threearm <- function(dat, arm, covs, ward = "re", nAGQ = 0) {
  dat$.t1 <- as.integer(dat[[arm]] != "none")
  p1 <- ps_binary(dat, ".t1", covs, ward, nAGQ)
  sub <- dat[dat$.t1 == 1, , drop = FALSE]
  sub$.t2 <- as.integer(sub[[arm]] == "inperson")
  if (ward == "re") {
    m <- suppressMessages(suppressWarnings(glmer(as.formula(paste(".t2 ~", covs, "+ (1 | ward)")),
                                                 data = sub, family = binomial, nAGQ = nAGQ)))
    p2 <- as.numeric(predict(m, newdata = dat, type = "response", allow.new.levels = TRUE))
  } else {
    m0 <- suppressWarnings(glm(as.formula(paste(".t2 ~", covs)), data = sub, family = binomial))
    p2 <- as.numeric(predict(m0, newdata = dat, type = "response"))
    if (ward == "fe") {
      sub$ward <- droplevels(sub$ward)
      m <- suppressWarnings(glm(as.formula(paste(".t2 ~", covs, "+ ward")), data = sub, family = binomial))
      has <- as.character(dat$ward) %in% levels(sub$ward)
      nd <- dat[has, , drop = FALSE]; nd$ward <- factor(as.character(nd$ward), levels = levels(sub$ward))
      p2[has] <- as.numeric(predict(m, newdata = nd, type = "response"))
    }
  }
  cbind(none = 1 - p1, broad = p1 * (1 - p2), inperson = p1 * p2)
}

# Generalized overlap weights (Li & Li 2019): w_i = (1 / sum_k 1/e_ik) / e_i,z(i)
gow <- function(P, z) {
  h <- 1 / rowSums(1 / P)
  h / P[cbind(seq_len(nrow(P)), z)]
}

# complete cases on the PS covariates and the outcome (ground-floor flooding is missing for 42 households)
cc_rows <- function(dat, covs, extra) {
  v <- unique(c(all.vars(as.formula(paste("~", covs))), extra))
  stats::complete.cases(dat[, v, drop = FALSE])
}

est_threearm <- function(dat, arm = "arm3", covs, ward = "re", outcome = "evac", nAGQ = 0) {
  dat <- dat[!is.na(dat[[arm]]) & cc_rows(dat, covs, outcome), , drop = FALSE]
  dat[[arm]] <- droplevels(factor(dat[[arm]], levels = c("none", "broad", "inperson")))
  P <- ps_threearm(dat, arm, covs, ward, nAGQ)
  z <- as.integer(dat[[arm]])
  w <- gow(P, z)
  y <- dat[[outcome]]
  r <- sapply(1:3, function(k) sum(w[z == k] * y[z == k]) / sum(w[z == k]))
  c(r_none = r[1], r_broad = r[2], r_inperson = r[3],
    RD_broad_none = r[2] - r[1], RD_ip_broad = r[3] - r[2], RD_ip_none = r[3] - r[1],
    RR_broad_none = r[2] / r[1], RR_ip_broad = r[3] / r[2], RR_ip_none = r[3] / r[1],
    n_used = nrow(dat))
}

est_twoarm <- function(dat, trt, covs, ward = "re", outcome = "evac", nAGQ = 0) {
  dat <- dat[!is.na(dat[[trt]]) & cc_rows(dat, covs, outcome), , drop = FALSE]
  e <- ps_binary(dat, trt, covs, ward, nAGQ)
  t <- dat[[trt]]; y <- dat[[outcome]]
  w <- ifelse(t == 1, 1 - e, e)
  r1 <- sum(w[t == 1] * y[t == 1]) / sum(w[t == 1])
  r0 <- sum(w[t == 0] * y[t == 0]) / sum(w[t == 0])
  c(r1 = r1, r0 = r0, RD = r1 - r0, RR = r1 / r0, OR = (r1 / (1 - r1)) / (r0 / (1 - r0)), n_used = nrow(dat))
}

# Ward cluster bootstrap, wards resampled with replacement WITHIN design strata (district x tertile);
# each resampled ward gets a new id so duplicates get their own ward effect; the PS is refit in every replicate.
strat_ward_boot <- function(dat, fun, B, seed, cores = 4) {
  t0 <- fun(dat)
  wards_by_stratum <- lapply(split(as.character(dat$ward), dat$stratum), unique)
  rows_by_ward <- split(seq_len(nrow(dat)), as.character(dat$ward))
  RNGkind("L'Ecuyer-CMRG"); set.seed(seed)
  one <- function(b) {
    pick <- unlist(lapply(wards_by_stratum, function(w) w[sample.int(length(w), length(w), replace = TRUE)]))
    idx <- rows_by_ward[pick]
    x <- dat[unlist(idx), , drop = FALSE]
    x$ward <- factor(rep(seq_along(idx), lengths(idx)))
    out <- tryCatch(fun(x), error = function(e) rep(NA_real_, length(t0)))
    if (length(out) != length(t0)) out <- rep(NA_real_, length(t0))
    out
  }
  bt <- do.call(rbind, mclapply(seq_len(B), one, mc.cores = cores, mc.set.seed = TRUE))
  colnames(bt) <- names(t0)
  list(t0 = t0, t = bt, n_fail = sum(!stats::complete.cases(bt)))
}

summarise_boot <- function(bs, label, B) {
  ok <- bs$t[stats::complete.cases(bs$t), , drop = FALSE]
  ci <- t(apply(ok, 2, quantile, c(0.025, 0.975), na.rm = TRUE))
  data.frame(analysis = label, quantity = names(bs$t0), estimate = as.numeric(bs$t0),
             lo95 = ci[, 1], hi95 = ci[, 2], boot_se = apply(ok, 2, sd),
             B = B, B_failed = bs$n_fail, row.names = NULL)
}

# Augmented (doubly robust) generalized OW estimator: outcome model mu_k(x) (logistic, arm + PS covariates),
# standardized over the overlap population h(x) = 1 / sum_k 1/e_k(x), plus a weighted residual correction in each arm.
# Consistent for the overlap-population risks if either the PS or the outcome model is right (Mao, Li & Greene 2019).
est_threearm_aug <- function(dat, arm = "arm3", covs, ward = "re", outcome = "evac", nAGQ = 0) {
  dat <- dat[!is.na(dat[[arm]]) & cc_rows(dat, covs, outcome), , drop = FALSE]
  dat[[arm]] <- droplevels(factor(dat[[arm]], levels = c("none", "broad", "inperson")))
  P <- ps_threearm(dat, arm, covs, ward, nAGQ)
  z <- as.integer(dat[[arm]]); h <- 1 / rowSums(1 / P); w <- h / P[cbind(seq_len(nrow(P)), z)]
  y <- dat[[outcome]]
  om <- suppressWarnings(glm(as.formula(paste(outcome, "~", arm, "+", covs)), data = dat, family = binomial))
  r <- sapply(1:3, function(k) {
    nd <- dat; nd[[arm]] <- factor(levels(dat[[arm]])[k], levels = levels(dat[[arm]]))
    mu <- as.numeric(predict(om, newdata = nd, type = "response"))
    sum(h * mu) / sum(h) + sum(w[z == k] * (y[z == k] - mu[z == k])) / sum(w[z == k])
  })
  c(r_none = r[1], r_broad = r[2], r_inperson = r[3],
    RD_broad_none = r[2] - r[1], RD_ip_broad = r[3] - r[2], RD_ip_none = r[3] - r[1],
    RR_broad_none = r[2] / r[1], RR_ip_broad = r[3] / r[2], RR_ip_none = r[3] / r[1], n_used = nrow(dat))
}

# IPW trim 
est_twoarm_ipw <- function(dat, trt, covs, trim = 0.99, outcome = "evac") {
  dat <- dat[!is.na(dat[[trt]]) & cc_rows(dat, covs, outcome), , drop = FALSE]
  e <- ps_binary(dat, trt, covs, "re", 0)
  t <- dat[[trt]]; y <- dat[[outcome]]
  w <- ifelse(t == 1, 1 / e, 1 / (1 - e)); w <- pmin(w, quantile(w, trim))
  r1 <- sum(w[t == 1] * y[t == 1]) / sum(w[t == 1])
  r0 <- sum(w[t == 0] * y[t == 0]) / sum(w[t == 0])
  c(r1 = r1, r0 = r0, RD = r1 - r0, RR = r1 / r0, OR = (r1 / (1 - r1)) / (r0 / (1 - r0)), n_used = nrow(dat))
}

est_threearm_ipw <- function(dat, arm = "arm3", covs, trim = 0.99, outcome = "evac") {
  dat <- dat[!is.na(dat[[arm]]) & cc_rows(dat, covs, outcome), , drop = FALSE]
  dat[[arm]] <- droplevels(factor(dat[[arm]], levels = c("none", "broad", "inperson")))
  P <- ps_threearm(dat, arm, covs, "re", 0)
  z <- as.integer(dat[[arm]]); y <- dat[[outcome]]
  w <- 1 / P[cbind(seq_len(nrow(P)), z)]; w <- pmin(w, quantile(w, trim))
  r <- sapply(1:3, function(k) sum(w[z == k] * y[z == k]) / sum(w[z == k]))
  c(r_none = r[1], r_broad = r[2], r_inperson = r[3],
    RD_broad_none = r[2] - r[1], RD_ip_broad = r[3] - r[2], RD_ip_none = r[3] - r[1],
    RR_broad_none = r[2] / r[1], RR_ip_broad = r[3] / r[2], RR_ip_none = r[3] / r[1], n_used = nrow(dat))
}
