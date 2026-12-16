# analyses.R: the approved specification list (C6 plan, approved by Nishant in the lane pane 2026-12-03).
# Primary: three-arm generalized OW, ward random-intercept PS, flooding + house damage in the PS, plus estimates
# within flooded and non-flooded households. Two-arm Aim 1 and Aim 2 use the same estimator.

COVS_HER   <- "ses + evac_awarerisk + elderdummy + youngdummy + highlevel_no + dist"   # kerala_ps_ow.Rmd covs
COVS_PRIM  <- paste(COVS_HER, "+ flooded + housedamage")
COVS_STRAT <- paste(COVS_HER, "+ housedamage")                    # within a flooding stratum
COVS_NOAW  <- "ses + elderdummy + youngdummy + highlevel_no + dist + flooded + housedamage"
COVS_EXT   <- paste(COVS_PRIM, "+ healthcond + hhsize_cat")   # dwelling material left out: code list does not match the instrument
# Within one district the district term is constant; within Idukki the tertile has 2 levels.
COVS_DIST  <- "ses + evac_awarerisk + elderdummy + youngdummy + highlevel_no + flooded + housedamage"

spec_list <- function(d) {
  d_aim1 <- d; d_aim1$any <- as.integer(d_aim1$learnedevac == 1)
  d_aim2 <- d[d$arm3 %in% c("broad", "inperson"), ]; d_aim2$ip <- as.integer(d_aim2$arm3 == "inperson")
  d_s4 <- d; d_s4$arm3[d_s4$self_evac & d_s4$evac == 1 & !is.na(d_s4$arm3)] <- "none"
  # s4b: only the in-person self-evacuees move to "none" (the unfavourable case for both in-person contrasts)
  d_s4b <- d; d_s4b$arm3[d_s4b$self_evac & d_s4b$evac == 1 & d_s4b$arm3 %in% "inperson"] <- "none"
  # s5: flooded vs non-flooded difference, both strata estimated inside the same ward resample
  flood_diff <- function(x) {
    a <- est_threearm(x[x$flooded == 1, ], "arm3", COVS_STRAT); b <- est_threearm(x[x$flooded == 0, ], "arm3", COVS_STRAT)
    q <- c("RD_broad_none", "RD_ip_broad", "RD_ip_none")
    setNames(b[q] - a[q], paste0("diff_notflooded_minus_flooded_", q))
  }
  list(
    primary       = list(data = d, fun = function(x) est_threearm(x, "arm3", COVS_PRIM), group = "Primary",
                         desc = "Three arms; ward-RE PS with flooding and house damage"),
    flooded       = list(data = d[d$flooded == 1, ], fun = function(x) est_threearm(x, "arm3", COVS_STRAT), group = "Primary (stratified)",
                         desc = "Within households whose ground floor flooded"),
    not_flooded   = list(data = d[d$flooded == 0, ], fun = function(x) est_threearm(x, "arm3", COVS_STRAT), group = "Primary (stratified)",
                         desc = "Within households whose ground floor did not flood"),
    aim1_any      = list(data = d_aim1, fun = function(x) est_twoarm(x, "any", COVS_PRIM), group = "Two-arm",
                         desc = "Aim 1: any notice (submitted definition, family included) vs none"),
    aim1_flooded     = list(data = d_aim1[d_aim1$flooded == 1, ], fun = function(x) est_twoarm(x, "any", COVS_STRAT), group = "Two-arm (stratified)",
                            desc = "Aim 1: any notice vs none, within flooded households"),
    aim1_not_flooded = list(data = d_aim1[d_aim1$flooded == 0, ], fun = function(x) est_twoarm(x, "any", COVS_STRAT), group = "Two-arm (stratified)",
                            desc = "Aim 1: any notice vs none, within households not flooded"),
    aim2_flooded     = list(data = d_aim2[d_aim2$flooded == 1, ], fun = function(x) est_twoarm(x, "ip", COVS_STRAT), group = "Two-arm (stratified)", 
                            desc = "Aim 2: official in-person vs broadcast only, within flooded households"),
    aim2_not_flooded = list(data = d_aim2[d_aim2$flooded == 0, ], fun = function(x) est_twoarm(x, "ip", COVS_STRAT), group = "Two-arm (stratified)", 
                            desc = "Aim 2: official in-person vs broadcast only, within households not flooded"),
    aim2_ip       = list(data = d_aim2, fun = function(x) est_twoarm(x, "ip", COVS_PRIM), group = "Two-arm",
                         desc = "Aim 2: official in-person vs broadcast only"),
    s1b_flood_only = list(data = d, fun = function(x) est_threearm(x, "arm3", paste(COVS_HER, "+ flooded")), group = "Sensitivity",
                         desc = "s1b: her covariates + ground-floor flooding, no house damage"),
    s4b_selfevac_ip = list(data = d_s4b, fun = function(x) est_threearm(x, "arm3", COVS_PRIM), group = "Sensitivity",
                         desc = "s4b (bound): only in-person evacuees answering 'I evacuated myself' reclassified as no notice"),
    s5_flood_diff = list(data = d, fun = flood_diff, group = "Primary (stratified)",
                         desc = "s5: non-flooded minus flooded risk difference, joint ward bootstrap"),
    s0_her_covs   = list(data = d, fun = function(x) est_threearm(x, "arm3", COVS_HER), group = "Sensitivity",
                         desc = "s0: her covariates, no flooding terms"),
    s2_excl_text  = list(data = d[!d$not_affected_text, ], fun = function(x) est_threearm(x, "arm3", COVS_PRIM), group = "Sensitivity",
                         desc = "s2: excluding households that wrote 'flood did not affect us'"),
    s3_no_aware   = list(data = d, fun = function(x) est_threearm(x, "arm3", COVS_NOAW), group = "Sensitivity",
                         desc = "s3: prior awareness dropped from the PS"),
    s4_selfevac   = list(data = d_s4, fun = function(x) est_threearm(x, "arm3", COVS_PRIM), group = "Sensitivity",
                         desc = "s4: all evacuees answering 'I evacuated myself' reclassified as no notice (favours in-person vs broadcast; see s4b)"),
    s6_asked      = list(data = d_aim1, fun = function(x) est_twoarm(x, "asked", COVS_PRIM), group = "Sensitivity",
                         desc = "s6: 'asked to evacuate' (item 4.3) as the treatment, two arms"),
    s7a_her_def   = list(data = d, fun = function(x) est_threearm(x, "arm3_her", COVS_PRIM), group = "Sensitivity",
                         desc = "s7a: all households with a family/friends visit excluded (her Aim 2 definition)"),
    s7b_sub_def   = list(data = d, fun = function(x) est_threearm(x, "arm3_sub", COVS_PRIM), group = "Sensitivity",
                         desc = "s7b: family/friends visits counted as in-person (submitted definition)"),
    s8a_no_ward   = list(data = d, fun = function(x) est_threearm(x, "arm3", COVS_PRIM, ward = "none"), group = "Sensitivity",
                         desc = "s8a: covariate-only PS (district, no ward term)"),
    s8b_ward_fe   = list(data = d, fun = function(x) est_threearm(x, "arm3", COVS_PRIM, ward = "fe"), group = "Sensitivity",
                         desc = "s8b: ward fixed-effect PS"),
    s11_ernakulam = list(data = d[d$dist == "Ernakulam", ], fun = function(x) est_threearm(x, "arm3", COVS_DIST), group = "Subgroup",
                         desc = "s11: Ernakulam only (exploratory)"),
    s11_idukki    = list(data = d[d$dist == "Idukki", ], fun = function(x) est_threearm(x, "arm3", COVS_DIST), group = "Subgroup",
                         desc = "s11: Idukki only (exploratory)"),
    s12_ext_covs  = list(data = d, fun = function(x) est_threearm(x, "arm3", COVS_EXT), group = "Sensitivity",
                         desc = "s12: extended PS (+ health condition, household size)"),
    s14_augmented = list(data = d, fun = function(x) est_threearm_aug(x, "arm3", COVS_PRIM), group = "Sensitivity",
                         desc = "s14: augmented (doubly robust) generalized OW, primary PS + logistic outcome model"),
    s14_aug_not_flooded = list(data = d[d$flooded == 0, ], fun = function(x) est_threearm_aug(x, "arm3", COVS_STRAT), group = "Sensitivity",
                         desc = "s14: augmented estimator within non-flooded households"),
    s13_any_member = list(data = d, fun = function(x) est_threearm(x, "arm3", COVS_PRIM, outcome = "evac_any"), group = "Sensitivity",
                         desc = "s13: outcome = any member evacuated"),
    ipw_aim1 = list(data = d_aim1, fun = function(x) est_twoarm_ipw(x, "any", COVS_PRIM), group = "Sensitivity",
                    desc = "IPW (trimmed at 99th percentile), Aim 1: any notice vs none"),
    ipw_threearm = list(data = d, fun = function(x) est_threearm_ipw(x, "arm3", COVS_PRIM), group = "Sensitivity",
                        desc = "IPW (trimmed at 99th percentile), three-arm")
  )
}
