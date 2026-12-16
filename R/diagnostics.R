# diagnostics.R: descriptives, balance, overlap population, decomposition grid, cross-checks, figures.
suppressPackageStartupMessages({ library(ggplot2); library(EValue) })

wmean <- function(x, w) sum(w * x) / sum(w)
wsd   <- function(x, w) sqrt(sum(w * (x - wmean(x, w))^2) / sum(w))

design_matrix <- function(d, covs) {
  mm <- model.matrix(as.formula(paste("~", covs)), data = d)[, -1, drop = FALSE]
  mm
}

# Crude tables: arm x outcome x flooding; source counts; ward treatment distribution; sample flow
descriptives <- function(d) {
  out <- list()
  flow <- data.frame(step = c("rows in file", "after 'not here during floods' exclusion",
                              "three-arm analysis set (excl. family-only/no-source notified)",
                              "  none", "  broadcast only", "  official in-person",
                              "flooded (ground floor)", "wrote 'flood did not affect us'"),
                     n = c(attr(d, "n_raw"), nrow(d), sum(!is.na(d$arm3)), sum(d$arm3 %in% "none"),
                           sum(d$arm3 %in% "broad"), sum(d$arm3 %in% "inperson"), sum(d$flooded), sum(d$not_affected_text)))
  out$sample_flow <- flow
  a <- d[!is.na(d$arm3), ]
  g <- expand.grid(arm = levels(a$arm3), flooded = c(0, 1, NA), stringsAsFactors = FALSE)
  cr <- do.call(rbind, lapply(seq_len(nrow(g)), function(i) {
    x <- a[a$arm3 == g$arm[i] & (is.na(g$flooded[i]) | a$flooded == g$flooded[i]), ]
    data.frame(arm = g$arm[i], flooded = ifelse(is.na(g$flooded[i]), "all", g$flooded[i]),
               n = nrow(x), evacuated = sum(x$evac), pct_evacuated = round(100 * mean(x$evac), 1))
  }))
  out$crude_by_arm_flooding <- cr
  out$flooding_by_arm <- aggregate(flooded ~ arm3, data = a, FUN = function(z) round(100 * mean(z), 1))
  out$sources <- data.frame(source = c("TV", "Radio", "Megaphone", "Elected representative visit", "Government official visit",
                                       "NGO/Kudumbashree visit", "Family/friends visit"),
                            n = c(sum(d$src_tv), sum(d$src_radio), sum(d$src_mega), sum(d$src_elected),
                                  sum(d$src_govt), sum(d$src_ngo), sum(d$src_family)))
  wd <- do.call(rbind, lapply(split(a, droplevels(a$ward)), function(x)
    data.frame(ward = x$ward[1], n = nrow(x), share_none = mean(x$arm3 == "none"), share_ip = mean(x$arm3 == "inperson"))))
  out$ward_distribution <- data.frame(
    measure = c("wards", "wards with no 'none' households", "wards with only 'none' households",
                "wards with no in-person households", "wards with only in-person households"),
    n = c(nrow(wd), sum(wd$share_none == 0), sum(wd$share_none == 1), sum(wd$share_ip == 0), sum(wd$share_ip == 1)))
  out$wards_by_district_tertile <- as.data.frame(with(unique(d[, c("ward", "dist", "terstring")]), table(dist, terstring)))
  out$selfevac_by_arm <- as.data.frame(with(a[a$evac == 1, ], table(arm3, self_evac)))
  out
}

# Balance and overlap population for the primary three-arm weights
balance_threearm <- function(d, covs, arm = "arm3") {
  a <- d[!is.na(d[[arm]]) & cc_rows(d, covs, "evac"), ]; a[[arm]] <- droplevels(a[[arm]])
  P <- ps_threearm(a, arm, covs, "re", nAGQ = 0)
  z <- as.integer(a[[arm]]); w <- gow(P, z)
  X <- design_matrix(a, covs)
  rows <- list()
  for (v in colnames(X)) {
    x <- X[, v]
    m_u <- tapply(x, z, mean); m_w <- sapply(1:3, function(k) wmean(x[z == k], w[z == k]))
    sd_pool <- sqrt(mean(tapply(x, z, var)))
    rows[[v]] <- data.frame(covariate = v,
      mean_none = m_u[1], mean_broad = m_u[2], mean_ip = m_u[3],
      maxSMD_unweighted = max(abs(outer(m_u, m_u, "-"))) / sd_pool,
      wmean_none = m_w[1], wmean_broad = m_w[2], wmean_ip = m_w[3],
      maxSMD_weighted = max(abs(outer(m_w, m_w, "-"))) / sd_pool)
  }
  bal <- do.call(rbind, rows); rownames(bal) <- NULL
  ess <- sapply(1:3, function(k) sum(w[z == k])^2 / sum(w[z == k]^2))
  ov <- data.frame(arm = levels(a[[arm]]), n = as.numeric(table(z)), sum_weights = tapply(w, z, sum), ESS = ess)
  # overlap population: covariate means pooled across arms under the weights vs the full sample
  pop <- data.frame(covariate = colnames(X), sample_mean = colMeans(X),
                    overlap_population_mean = apply(X, 2, function(x) wmean(x, w)))
  wards_w <- tapply(w, droplevels(a$ward), sum)
  ov_w <- data.frame(measure = c("share of total weight in wards with all three arms present",
                                 "wards carrying 50% of total weight"),
                     value = c(sum(wards_w[tapply(z, droplevels(a$ward), function(q) length(unique(q)) == 3)]) / sum(w),
                               which(cumsum(sort(wards_w, decreasing = TRUE)) / sum(w) >= 0.5)[1]))
  list(balance = bal, overlap_arms = ov, overlap_population = pop, overlap_wards = ov_w, P = P, z = z, w = w, a = a)
}

# Why 1.36 became 4.11: the decomposition grid (Aim 1, submitted definition and submitted 5-covariate PS).
# Every GLMM is fitted at nAGQ = 30, as the Methods state. With OW weights on lme4 < 2.0, Laplace (nAGQ = 1) can land on a
# second, boundary solution (ward variance 0, OR about 2.8 without covariates, 3.2 with them); see the README.
decomposition_grid <- function(d) {
  x <- d; x$any <- as.integer(x$learnedevac == 1)
  c5 <- COVS_PRIM
  ps <- suppressWarnings(glmer(as.formula(paste("any ~", c5, "+ (1|ward)")), data = x, family = binomial))
  e <- predict(ps, type = "response"); x$ow <- ifelse(x$any == 1, 1 - e, e)
  x$ow_norm <- ave(x$ow, x$any, FUN = function(v) v / mean(v))          # normalized to n within each arm
  ci <- function(b, s) c(OR = exp(b), lo = exp(b - 1.96 * s), hi = exp(b + 1.96 * s))
  row <- function(label, fit) {
    wmsg <- attr(fit, "warn_msgs"); if (is.null(wmsg)) wmsg <- ""
    if (inherits(fit, "glmerMod")) { cm <- fit@optinfo$conv$lme4$messages; if (length(cm)) wmsg <- paste(c(wmsg, cm), collapse = " | ") }
    cf <- if (inherits(fit, "glmerMod")) coef(summary(fit)) else coef(summary(fit))
    v <- if (inherits(fit, "glmerMod")) as.numeric(VarCorr(fit)$ward) else NA
    r <- ci(cf["any", 1], cf["any", 2])
    data.frame(model = label, OR = r[1], lo95 = r[2], hi95 = r[3], ward_var = v,
               fit_warnings = gsub("non-integer #successes in a binomial glm!", "", wmsg, fixed = TRUE))
  }
  x$.one <- 1
  catchw <- function(expr) { msgs <- character(); f <- withCallingHandlers(expr, warning = function(w) {
      msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") }, message = function(m) {
      msgs <<- c(msgs, trimws(conditionMessage(m))); invokeRestart("muffleMessage") })
    attr(f, "warn_msgs") <- paste(unique(msgs), collapse = " | "); f }
  gl <- function(f, w = ".one") { x$.w <- x[[w]]; catchw(glm(f, data = x, family = binomial, weights = .w)) }
  gm <- function(f, w = ".one", q = 30) { x$.w <- x[[w]]; catchw(glmer(f, data = x, family = binomial, weights = .w, nAGQ = q)) }
  fa <- as.formula(paste("evac ~ any +", c5)); fu <- evac ~ any
  fma <- as.formula(paste("evac ~ any +", c5, "+ (1|ward)")); fmu <- evac ~ any + (1 | ward)
  out <- rbind(
    row("1 GLM, unweighted, no covariates (crude)", gl(fu)),
    row("2 GLM, unweighted, 5 covariates [Table 3 col 1: 1.359]", gl(fa)),
    row("3 GLMM, unweighted, no covariates", gm(fmu)),
    row("4 GLMM, unweighted, 5 covariates", gm(fma)),
    row("5 GLM, OW, no covariates (model SE)", gl(fu, "ow")),
    row("6 GLM, OW, 5 covariates (model SE)", gl(fa, "ow")),
    row("7 GLMM, OW raw weights, no covariates [Table 3 col 2: 4.105]", gm(fmu, "ow")),
    row("8 GLMM, OW raw weights, 5 covariates", gm(fma, "ow")),
    row("9 GLMM, OW normalized to n per arm, no covariates", gm(fmu, "ow_norm")),
    row("10 GLMM, OW normalized to n per arm, 5 covariates", gm(fma, "ow_norm")))
  # marginal (Hajek) OR in the overlap population for the same weights
  r1 <- wmean(x$evac[x$any == 1], x$ow[x$any == 1]); r0 <- wmean(x$evac[x$any == 0], x$ow[x$any == 0])
  out <- rbind(out, data.frame(model = "11 Marginal OR from OW Hajek risks (the ATO on the OR scale)",
                               OR = (r1 / (1 - r1)) / (r0 / (1 - r0)), lo95 = NA, hi95 = NA, ward_var = NA, fit_warnings = ""))
  v7 <- out$ward_var[7]
  out <- rbind(out, data.frame(model = "12 Row 7 attenuated by the Zeger factor sqrt(1 + 0.346 * ward var)",
                               OR = exp(log(out$OR[7]) / sqrt(1 + 0.346 * v7)), lo95 = NA, hi95 = NA, ward_var = NA, fit_warnings = ""))
  out$sum_weights_note <- c(rep(NA, 4), rep(sum(x$ow), 4), rep(nrow(x), 2), NA, NA)
  rownames(out) <- NULL
  out
}

# Cross-checks on the primary point estimate: Laplace PS, and a ward-RE multinomial (mclogit::mblogit)
crosschecks <- function(d) {
  a <- d[!is.na(d$arm3) & cc_rows(d, COVS_PRIM, "evac"), ]; a$arm3 <- droplevels(a$arm3)
  lap <- est_threearm(a, "arm3", COVS_PRIM, nAGQ = 1)
  mb <- tryCatch({
    suppressPackageStartupMessages(library(mclogit))
    m <- mblogit(as.formula(paste("arm3 ~", COVS_PRIM)), random = ~ 1 | ward, data = a,
                 control = mmclogit.control(trace = FALSE, maxit = 60))
    P <- predict(m, type = "response", conditional = TRUE)
    z <- as.integer(a$arm3); w <- gow(P, z)
    r <- sapply(1:3, function(k) wmean(a$evac[z == k], w[z == k]))
    c(r_none = r[1], r_broad = r[2], r_inperson = r[3], RD_broad_none = r[2] - r[1], RD_ip_broad = r[3] - r[2],
      RD_ip_none = r[3] - r[1], RR_broad_none = r[2] / r[1], RR_ip_broad = r[3] / r[2], RR_ip_none = r[3] / r[1], n_used = nrow(a))
  }, error = function(e) { message("mblogit failed: ", conditionMessage(e)); NULL })
  rbind(laplace_nested_logit = lap, mblogit_ward_re = mb)
}

evalues_table <- function(res) {
  rr <- res[grepl("^RR", res$quantity) | res$quantity == "RR", ]
  do.call(rbind, lapply(seq_len(nrow(rr)), function(i) {
    e <- suppressMessages(suppressWarnings(evalues.RR(rr$estimate[i], rr$lo95[i], rr$hi95[i])))
    data.frame(analysis = rr$analysis[i], quantity = rr$quantity[i], RR = rr$estimate[i],
               lo95 = rr$lo95[i], hi95 = rr$hi95[i], Evalue_point = e[2, 1],
               Evalue_CI = suppressWarnings(min(e[2, 2:3], na.rm = TRUE)))
  }))
}

plot_overlap <- function(bt, file) {
  df <- data.frame(arm = factor(levels(bt$a$arm3)[bt$z], levels = c("none", "broad", "inperson")),
                   p_none = bt$P[, 1], p_broad = bt$P[, 2], p_ip = bt$P[, 3])
  long <- rbind(data.frame(arm = df$arm, which = "P(no notice)", p = df$p_none),
                data.frame(arm = df$arm, which = "P(broadcast only)", p = df$p_broad),
                data.frame(arm = df$arm, which = "P(official in-person)", p = df$p_ip))
  long$which <- factor(long$which, levels = c("P(no notice)", "P(broadcast only)", "P(official in-person)"))
  # One row per arm received, one column per estimated arm probability: no overlapping bars.
  levels(long$arm) <- c("Received: no notice", "Received: broadcast only", "Received: official in-person")
  g <- ggplot(long, aes(p, fill = arm)) + geom_histogram(bins = 30, boundary = 0, colour = "white", linewidth = 0.1) +
    facet_grid(arm ~ which, scales = "free_y") +
    scale_fill_manual(values = c("#8c6d31", "#3b75af", "#c03d3e"), guide = "none") +
    scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1)) +
    labs(x = "Estimated probability (ward random-intercept nested logit)", y = "Households") +
    theme_bw(base_size = 10) + theme(strip.text.y = element_text(size = 8))
  ggsave(file, g, width = 10, height = 6, dpi = 200)
}

plot_forest <- function(res, file) {
  keep <- res[res$quantity %in% c("RD_broad_none", "RD_ip_broad", "RD_ip_none") &
              res$analysis %in% c("primary", "flooded", "not_flooded"), ]
  lab_c <- c(RD_broad_none = "Broadcast only vs no notice", RD_ip_broad = "Official in-person vs broadcast only",
             RD_ip_none = "Official in-person vs no notice")
  lab_a <- c(primary = "All households", flooded = "Ground floor flooded", not_flooded = "Ground floor not flooded")
  keep$contrast <- factor(lab_c[keep$quantity], levels = rev(lab_c))
  keep$set <- factor(lab_a[keep$analysis], levels = lab_a)
  g <- ggplot(keep, aes(100 * estimate, contrast)) + geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
    geom_errorbar(aes(xmin = 100 * lo95, xmax = 100 * hi95), width = 0.2, orientation = "y") + geom_point(size = 2.5) +
    facet_wrap(~ set, nrow = 1) +
    labs(x = "Risk difference in evacuation, percentage points (95% stratified ward-bootstrap CI)", y = NULL) +
    theme_bw(base_size = 10)
  ggsave(file, g, width = 10, height = 3.2, dpi = 200)
}
