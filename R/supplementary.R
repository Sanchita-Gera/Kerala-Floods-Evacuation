library(dplyr)
library(ggplot2)
library(lme4)
library(sandwich)
library(performance)
library(tableone)
library(knitr)
library(cobalt)

data <- read.csv("kerala_df.csv")
bd <- "."
for (f in c("prepare.R", "estimators.R", "analyses.R", "diagnostics.R")) source(file.path(bd, "R", f))
d <- prepare_data("kerala_df.csv")  
out <- file.path(bd, "output_district_only")       

#### Descriptive ####
### Exclude ### 
#evac_learnedevac8 #I was not here during floods 
data <- data[data$evac_learnedevac8 != 1 | is.na(data$evac_learnedevac8), ]
nrow(data)

### Notification ### 
#learnedevac #learned about the need to evacuate from any source 
table(data$learnedevac, useNA = "always") #3,442 any notice vs 1,277 no notice 
table(data$evac_learnedevac0) #nobody told me
table(data$evac_askedevac) #were you asked to evacuate? (not using)

### In-person notification ### 
#evac_learnedevac3 #govt visiting home 
#evac_learnedevac4 #ngo visiting home 
#evac_learnedevac5 #family/friends visiting home 
#evac_learnedevac7 # elected reps visiting home 

### Broad-notification ###
#evac_learnedevac1 #radio 
#evac_learnedevac2 #television 
#evac_learnedevac6 #megaphone 

### Covariates ###
data$ses <- ifelse(data$ses == "Less than Rs. 10,000", 1, 0)
table(data$ses) #household monthly income (before the flood) - "Less than Rs. 10.000"
data$evac_awarerisk <- ifelse(data$evac_awarerisk == "Yes", 1, 0)
table(data$evac_awarerisk) #prior awareness of risk of flooding 
table(data$elderdummy)
table(data$youngdummy)
data$highlevel <- ifelse(data$highlevel == "Yes", 1, 0)
table(data$highlevel) #house has an upper level
data$terstring <- factor(data$terstring, levels = 1:3, labels = c("Low", "Medium", "High"))
table(data$terstring) #flood inundation tertile
table(data$demo_hh_num) #total number of household members after the flood 
data$healthcond <- ifelse(data$healthcond == "Yes", 1, 0)
table(data$healthcond) #pre-existing health conditions
table(data$livelihood_have_savings0) #household had no savings before the flood
data$debtbeforeyes <- ifelse(data$debtbeforeyes == "Yes", 1,
                      ifelse(data$debtbeforeyes == "No",  0, NA))
table(data$debtbeforeyes) #household had debt (any amount)
table(data$livelihood_insurance0) #household had no insurance (of any kind)
data$housedamage <- ifelse(data$housedamage == "Yes", 1, 0) 
table(data$housedamage) #house was damaged by the flood 
data$flooded <- ifelse(data$evac_floodground == "Yes", 1, 0) 
table(data$flooded) #was there flooding on the ground floor

table(data$evac_evactime, useNA = "always")
sum(data$evac_evactime == "")

### Outcome ###
data$evac <- ifelse(data$evac == "Yes", 1, 0) #did all evacuate 

### Missingness ###
vars <- c("dist", "ward", "demo_hh_num", "elderdummy", "youngdummy", "highlevel", "healthcond", "ses",
          "livelihood_have_savings0", "debtbeforeyes", "livelihood_insurance0", "evac_awarerisk",
          "evac_floodground", "housedamage", paste0("evac_learnedevac", 0:8), "evac")

raw  <- read.csv("kerala_df.csv", stringsAsFactors = FALSE)[, vars]
miss <- data.frame(variable  = vars,
                   n_missing = sapply(raw, function(x) sum(is.na(x) | x == "")))
miss$pct_missing <- round(100 * miss$n_missing / nrow(raw), 1)

#### Tables ####
### Table 1 ###
data$demo_hh_num_cat <- cut(data$demo_hh_num, breaks = c(0, 2, 5, Inf), labels = c("1-2", "3-5", "6+"))
table(data$demo_hh_num_cat)

data$highlevel_no <- ifelse(data$highlevel == 1, 0, 1)
data$livelihood_have_savings_y <- ifelse(data$livelihood_have_savings0 == 1, 0, 1)

data$housedamage <- as.numeric(as.character(data$housedamage))

data$notif_type <- ifelse(
  data$evac_learnedevac3 == 1 | data$evac_learnedevac4 == 1 |
    data$evac_learnedevac7 == 1, "In-person",
  ifelse(data$evac_learnedevac5 == 1, "Family/friends",
         ifelse(
           data$evac_learnedevac1 == 1 | data$evac_learnedevac2 == 1 |
             data$evac_learnedevac6 == 1, "Broad only",
           ifelse(
             data$learnedevac == 0, "None", "Source not reported")))) 

data$notif_type <- factor(data$notif_type, 
                          levels = c("None", "Broad only", "In-person", "Family/friends", "Source not reported"))

ip <- data$notif_type %in% "In-person"
data$ip_govt    <- ifelse(ip, as.numeric(data$evac_learnedevac3 %in% 1), NA)
data$ip_ngo     <- ifelse(ip, as.numeric(data$evac_learnedevac4 %in% 1), NA)
data$ip_elected <- ifelse(ip, as.numeric(data$evac_learnedevac7 %in% 1), NA)
attr(data$ip_govt,    "label") <- "In-person: government"
attr(data$ip_ngo,     "label") <- "In-person: NGO/Kudumbashree"
attr(data$ip_elected, "label") <- "In-person: elected representatives"

covar2 <- c("notif_type",
              "ip_govt",   
              "ip_ngo", 
              "ip_elected",        
              "demo_hh_num_cat",          
              "elderdummy",               
              "youngdummy",               
              "highlevel_no",             
              "healthcond",               
              "ses",                      
              "livelihood_have_savings_y", 
              "debtbeforeyes",            
              "livelihood_insurance0",    
              "evac_awarerisk",    
              "flooded",                 
              "housedamage",
              "dist")

cat_vars <- covar2

tab <- tableone::CreateTableOne(
  vars       = covar2,
  factorVars = cat_vars,
  strata     = "evac",
  data       = data,
  test       = TRUE)

print(tab,
      exact = c("notif_type", "ip_ngo"),
      smd = TRUE,
      showAllLevels = TRUE,
      digits        = 1,
      pDigits       = 3,
      missing       = TRUE,
      varLabels     = TRUE,
      printToggle   = TRUE)

### Table S3 ###
ch <- data[, paste0("evac_learnedevac", c(1, 2, 6, 3, 4, 5, 7))] == 1
ch[is.na(ch)] <- FALSE
colnames(ch) <- c("Radio", "TV", "Megaphone", "Govt", "NGO", "Family/friends", "Elected")
crossprod(ch * 1)
sum(rowSums(ch[, 4:7]) > 0 & rowSums(ch[, 1:3]) == 0)

### Table S4 ###
data_broad <- data[data$notif_type %in% "Broad only", ]

covar3 <- c("demo_hh_num_cat",
            "elderdummy",
            "youngdummy",
            "highlevel_no",
            "healthcond",
            "ses",
            "livelihood_have_savings_y",
            "debtbeforeyes",
            "livelihood_insurance0",
            "evac_awarerisk",
            "flooded",
            "housedamage",
            "dist")

cat_vars <- covar3

tab_broad <- tableone::CreateTableOne(
  vars       = covar3,
  factorVars = cat_vars,
  strata     = "evac",
  data       = data_broad,  
  test       = TRUE)

print(tab_broad,
      smd = TRUE, 
      showAllLevels = TRUE,
      digits        = 1,
      pDigits       = 3,
      missing       = TRUE,
      printToggle   = TRUE)


### Table S5 ###
data2 <- data[data$learnedevac == 1, ]
data2$inperson_off <- ifelse(rowSums(data2[, c("evac_learnedevac3", "evac_learnedevac4", "evac_learnedevac7")] == 1, na.rm = TRUE) > 0, 1, 0)

tab_ip_2 <- tableone::CreateTableOne(
  vars       = covar3,
  factorVars = cat_vars,
  strata     = "evac",
  data       = data2[data2$inperson_off == 1, ],  
  test       = TRUE)

print(tab_ip_2,
      smd = TRUE, 
      showAllLevels = TRUE,
      digits        = 1,
      pDigits       = 3,
      missing       = TRUE,
      printToggle   = TRUE)

### Aim 1 balance table ###
a1 <- d
a1$any <- as.integer(a1$learnedevac == 1)
a1 <- a1[cc_rows(a1, COVS_PRIM, "evac"), ]

e <- ps_binary(a1, "any", COVS_PRIM, "re", 0)
w <- ifelse(a1$any == 1, 1 - e, e)          
X <- design_matrix(a1, COVS_PRIM)

bal1 <- do.call(rbind, lapply(colnames(X), function(v) {
  x   <- X[, v]
  m1  <- mean(x[a1$any == 1]);  m0  <- mean(x[a1$any == 0])
  w1  <- wmean(x[a1$any == 1], w[a1$any == 1]);  w0 <- wmean(x[a1$any == 0], w[a1$any == 0])
  sdp <- sqrt((var(x[a1$any == 1]) + var(x[a1$any == 0])) / 2)
  data.frame(covariate = v,
             mean_none = m0, mean_notice = m1, SMD_unweighted = (m1 - m0) / sdp,
             wmean_none = w0, wmean_notice = w1, SMD_weighted = (w1 - w0) / sdp)
}))

kable(bal1, digits = 3, caption = "Aim 1 balance: any notice vs no notice, before and after overlap weighting")

#### Figures ####
### Aim 1 propensity-score plot ###
ps1 <- data.frame(p = e,
                  group = factor(a1$any, levels = 0:1, labels = c("Received: no notice", "Received: any notice")),
                  which = "P(any notice)")
p_ps1 <- ggplot(ps1, aes(p, fill = group)) +
  geom_histogram(bins = 30, boundary = 0, colour = "white", linewidth = 0.1) +
  facet_grid(group ~ which, scales = "free_y") +
  scale_fill_manual(values = c("#8c6d31", "#3b75af"), guide = "none") +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1)) +
  labs(x = "Estimated probability (ward random-intercept logit)", y = "Households") +
  theme_bw(base_size = 10) + theme(strip.text.y = element_text(size = 8))
p_ps1
ggsave("fig_overlap_aim1.png", p_ps1, width = 6, height = 5, dpi = 200)

### Aim 1 forest plot ###
r <- read.csv(file.path(out, "results_all.csv"))
f1 <- r[r$analysis == "aim1_any" & r$quantity == "RD", ]
f1$contrast <- "Any notice vs no notice"
f1$set <- "All households"
p_f1 <- ggplot(f1, aes(100 * estimate, contrast)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
  geom_errorbar(aes(xmin = 100 * lo95, xmax = 100 * hi95), width = 0.2, orientation = "y") +
  geom_point(size = 2.5) +
  facet_wrap(~ set, nrow = 1) +
  labs(x = "Risk difference in evacuation, percentage points (95% stratified ward-bootstrap CI)", y = NULL) +
  theme_bw(base_size = 10)+
  theme(axis.title.x = element_text(size = 8))
p_f1
ggsave("fig_forest_aim1.png", p_f1, width = 6, height = 2, dpi = 200)

### Aim 2 balance table ###
a2 <- d[d$arm3 %in% c("broad", "inperson"), ]
a2$ip <- as.integer(a2$arm3 == "inperson")
a2 <- a2[cc_rows(a2, COVS_PRIM, "evac"), ]
e2 <- ps_binary(a2, "ip", COVS_PRIM, "re", 0)
ww2 <- ifelse(a2$ip == 1, 1 - e2, e2)
X2 <- design_matrix(a2, COVS_PRIM)

bal2tab <- do.call(rbind, lapply(colnames(X2), function(v) {
  x <- X2[, v]; t <- a2$ip
  m1 <- mean(x[t == 1]); m0 <- mean(x[t == 0])
  w1 <- wmean(x[t == 1], ww2[t == 1]); w0 <- wmean(x[t == 0], ww2[t == 0])
  sdp <- sqrt((var(x[t == 1]) + var(x[t == 0])) / 2)
  data.frame(covariate = v, mean_broad = m0, mean_inperson = m1, SMD_unweighted = (m1 - m0) / sdp,
             wmean_broad = w0, wmean_inperson = w1, SMD_weighted = (w1 - w0) / sdp)
}))
kable(bal2tab, digits = 3, caption = "Aim 2 balance: official in-person vs broad only")

### Aim 2 propensity-score plot ###
ps2 <- data.frame(p = e2,
                  group = factor(a2$ip, levels = 0:1, labels = c("Received: broad only", "Received: official in-person")),
                  which = "P(official in-person)")
p_ps2 <- ggplot(ps2, aes(p, fill = group)) +
  geom_histogram(bins = 30, boundary = 0, colour = "white", linewidth = 0.1) +
  facet_grid(group ~ which, scales = "free_y") +
  scale_fill_manual(values = c("#8c6d31", "#3b75af"), guide = "none") +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1)) +
  labs(x = "Estimated probability (ward random-intercept logit)", y = "Households") +
  theme_bw(base_size = 10) + theme(strip.text.y = element_text(size = 8))
p_ps2
ggsave("fig_overlap_aim2.png", p_ps2, width = 6, height = 5, dpi = 200)


### Aim 2 forest plot ###
f2 <- r[r$analysis == "aim2_ip" & r$quantity == "RD", ]
f2$contrast <- "Official in-person vs broad only"
f2$set <- "Notified households"
p_f2 <- ggplot(f2, aes(100 * estimate, contrast)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey50") +
  geom_errorbar(aes(xmin = 100 * lo95, xmax = 100 * hi95), width = 0.2, orientation = "y") +
  geom_point(size = 2.5) +
  facet_wrap(~ set, nrow = 1) +
  labs(x = "Risk difference in evacuation, percentage points (95% stratified ward-bootstrap CI)", y = NULL) +
  theme_bw(base_size = 10) +
  theme(axis.title.x = element_text(size = 8))
p_f2
ggsave("fig_forest_aim2.png", p_f2, width = 6, height = 2, dpi = 200)

### Love plots ###
love_cobalt <- function(bal, subtitle, file) {
  love.plot(bal,
            thresholds = NULL,
            abs        = TRUE,
            var.names  = c(youngdummy       = "Household had members under 5 years",
                           highlevel_no     = "House had no upper level",
                           elderdummy       = "Household had members over 65 years",
                           ses              = "Household income < Rs. 10,000/mo",
                           evac_awarerisk   = "Prior awareness of risk",
                           flooded          = "Ground floor flooded",
                           housedamage      = "House damaged by flood",
                           dist_Ernakulam   = "District: Ernakulam",
                           dist_Idukki      = "District: Idukki"),
            sample.names = c("Unweighted", "Overlap-weighting", "IPW (trimmed)"),
            colors       = c("#8c6d31", "#3b75af", "#c03d3e")) +
    labs(x = "Standardized mean difference", subtitle = subtitle) +
    scale_x_continuous(limits = c(-0.05, 0.65), breaks = seq(0, 0.6, 0.1)) +
    theme_minimal() +
    theme(legend.title = element_text(size = 8), legend.text = element_text(size = 7),
          axis.text = element_text(size = 8), axis.title = element_text(size = 8),
          axis.line = element_blank(),
          plot.title = element_text(hjust = 0.5, face = "bold", size = 10),
          plot.subtitle = element_text(hjust = 0.5, size = 7),
          legend.position = "right",
          panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5)) +
    guides(color = guide_legend(title = "Weight Type"))
  ggsave(file, width = 9, height = 4, dpi = 300)
}

### Aim 1 ###
ipw  <- ifelse(a1$any == 1, 1 / e, 1 / (1 - e))
ipw_t <- pmin(ipw, quantile(ipw, 0.99))

bal1 <- bal.tab(as.formula(paste("any ~", COVS_PRIM)), data = a1,
                weights = list(OW = w, IPW_trim = ipw_t),
                method = "weighting", un = TRUE, binary = "std", s.d.denom = "pooled")
love_cobalt(bal1, "Households with any notice vs no notice", "fig_love_aim1.png")

### Aim 2 ###
ipw2 <- ifelse(a2$ip == 1, 1 / e2, 1 / (1 - e2)); ipw2t <- pmin(ipw2, quantile(ipw2, 0.99))
bal2 <- bal.tab(as.formula(paste("ip ~", COVS_PRIM)), data = a2,
                weights = list(OW = ww2, IPW_trim = ipw2t),
                method = "weighting", un = TRUE, binary = "std", s.d.denom = "pooled")
love_cobalt(bal2, "Official in-person vs broad only", "fig_love_aim2.png")

### Three arm primary analysis ###
bt <- balance_threearm(d, COVS_PRIM)
ipw3  <- 1 / bt$P[cbind(seq_len(nrow(bt$P)), bt$z)]
ipw3t <- pmin(ipw3, quantile(ipw3, 0.99))

bal3 <- bal.tab(as.formula(paste("arm3 ~", COVS_PRIM)), data = bt$a,
                weights = list(OW = bt$w, IPW_trim = ipw3t),
                method = "weighting", un = TRUE, binary = "std", s.d.denom = "pooled")
love_cobalt(bal3, "No notice vs broad only vs official in-person", "fig_love_threearm.png")

#### Additional analysis ####
### Propensity-model ICC and wards at 0%/100% ###
a <- d[!is.na(d$arm3) & cc_rows(d, COVS_PRIM, "evac"), ]
a$arm3 <- droplevels(a$arm3)
a$t1 <- as.integer(a$arm3 != "none")
m1 <- glmer(as.formula(paste("t1 ~", COVS_PRIM, "+ (1 | ward)")), data = a, family = binomial, nAGQ = 0)
performance::icc(m1)

sub <- a[a$t1 == 1, ]
sub$t2 <- as.integer(sub$arm3 == "inperson")
m2 <- glmer(as.formula(paste("t2 ~", COVS_PRIM, "+ (1 | ward)")), data = sub, family = binomial, nAGQ = 0)
performance::icc(m2)

performance::icc(glmer(as.formula(paste("any ~", COVS_PRIM, "+ (1 | ward)")), data = a1, family = binomial, nAGQ = 0))
performance::icc(glmer(as.formula(paste("ip ~", COVS_PRIM, "+ (1 | ward)")), data = a2, family = binomial, nAGQ = 0))
wa1 <- tapply(a1$any, a1$ward, mean); c(none_all = sum(wa1 == 0, na.rm = TRUE), all_notified = sum(wa1 == 1, na.rm = TRUE), wards = sum(!is.na(wa1)))
wa2 <- tapply(a2$ip, a2$ward, mean); c(none_inperson = sum(wa2 == 0, na.rm = TRUE), all_inperson = sum(wa2 == 1, na.rm = TRUE), wards = sum(!is.na(wa2)))

### Wards with 0% / 100% ###
w1 <- tapply(a$t1, a$ward, mean); c(none_all = sum(w1 == 0), all_notified = sum(w1 == 1), wards = length(w1))
w2 <- tapply(sub$t2, sub$ward, mean); c(none_inperson = sum(w2 == 0, na.rm = TRUE), all_inperson = sum(w2 == 1, na.rm = TRUE), wards = sum(!is.na(w2)))

### How evacuees left and who helped ###
ev  <- d[d$evac %in% 1 & !is.na(d$arm3), ]
how <- paste0("evac_howevac", c(1:4, 99))
who <- paste0("evac_whohelpedevac", c(1:8, 99))

t_how <- c(colSums(ev[, how], na.rm = TRUE), nothing_picked = sum(rowSums(ev[, how], na.rm = TRUE) == 0))
t_who <- c(colSums(ev[, who], na.rm = TRUE), nothing_picked = sum(rowSums(ev[, who], na.rm = TRUE) == 0))

cbind(n = t_how, pct = round(100 * t_how / nrow(ev), 1))
cbind(n = t_who, pct = round(100 * t_who / nrow(ev), 1))
