# prepare.R: read the lead author's analysis file and build every variable the revision uses.
# Variable names follow kerala_ps_ow.Rmd wherever that file defines them.

prepare_data <- function(path) {
  d <- read.csv(path, stringsAsFactors = FALSE)
  n_raw <- nrow(d)
  # Same exclusion as kerala_ps_ow.Rmd: "I was not here during floods"
  d <- d[d$evac_learnedevac8 != 1 | is.na(d$evac_learnedevac8), ]

  # ---- covariates (as in kerala_ps_ow.Rmd) ----
  d$ses            <- as.integer(d$ses == "Less than Rs. 10,000")          # instrument 2.1: income per month BEFORE the flood
  d$evac_awarerisk <- as.integer(d$evac_awarerisk == "Yes")                # 4.2 "Prior to the flood, were you aware ..."
  d$highlevel_no   <- 1L - as.integer(d$highlevel == "Yes")
  d$terstring      <- factor(d$terstring, levels = 1:3, labels = c("Low", "Medium", "High"))
  d$dist           <- factor(d$dist)
  d$healthcond     <- as.integer(d$healthcond == "Yes")
  d$housedamage    <- as.integer(d$housedamage == "Yes")
  d$hhsize_cat     <- cut(d$demo_hh_num, c(0, 2, 5, Inf), labels = c("1-2", "3-5", "6+"))
  d$concrete       <- as.integer(d$demo_infrastructure5 %in% 1)              # 1.1 dwelling material: concrete
  # ---- household flood exposure (instrument 4.12): ground floor flooded, any response level ----
  d$flooded        <- as.integer(d$evac_floodground == "Yes")

  # ---- outcome (4.7): all members evacuated, as in kerala_ps_ow.Rmd ----
  d$evac     <- as.integer(d$evac == "Yes")
  d$evac_any <- as.integer(d$evac == 1 | d$evac_whoevacuated2 == 1)        # sensitivity: any member evacuated

  # ---- notice sources (4.5) ----
  s <- function(k) d[[paste0("evac_learnedevac", k)]] %in% 1
  d$src_radio <- s(1); d$src_tv <- s(2); d$src_govt <- s(3); d$src_ngo <- s(4)
  d$src_family <- s(5); d$src_mega <- s(6); d$src_elected <- s(7)
  d$official_ip <- d$src_govt | d$src_ngo | d$src_elected
  d$broadcast   <- d$src_radio | d$src_tv | d$src_mega

  # Primary three-arm exposure: none / broadcast only / official in-person (govt, NGO, elected; with or without family).
  # Notified households whose only in-person contact was family/friends, or with no source recorded, are not in any arm.
  d$arm3 <- ifelse(d$learnedevac == 0, "none",
            ifelse(d$official_ip, "inperson",
            ifelse(d$broadcast & !d$src_family, "broad", NA)))
  d$arm3 <- factor(d$arm3, levels = c("none", "broad", "inperson"))
  # Submitted definition (family/friends counted as in-person): sensitivity s7b
  d$arm3_sub <- factor(ifelse(d$learnedevac == 0, "none",
                       ifelse(d$official_ip | d$src_family, "inperson",
                       ifelse(d$broadcast, "broad", NA))), levels = c("none", "broad", "inperson"))
  # Her Aim 2 definition: every household with a family/friends visit excluded: sensitivity s7a
  d$arm3_her <- d$arm3
  d$arm3_her[d$src_family] <- NA

  # "Asked to evacuate" (4.3): sensitivity s6
  d$asked <- as.integer(d$evac_askedevac == "Yes")

  # Free text "flood did not affect us/our area" under 4.5 Other (sensitivity s2). Keyword list checked by hand.
  t <- tolower(ifelse(is.na(d$evac_learnedevacother), "", d$evac_learnedevacother))
  d$not_affected_text <- grepl("not aff|no effect|not effect|no affect|not affect|flood not|floodnot|don.t face|bathakamalla|marendi vannilla|nashttapetilla", t)

  # "I evacuated myself" answer to 4.8 (option not in the instrument copy we hold; meaning to confirm with the lead author)
  d$self_evac <- d$evac_firstnotice %in% "I evacuated myself"

  d$ward    <- factor(d$ward)
  d$stratum <- factor(paste(d$dist, d$terstring, sep = ":"))
  attr(d, "n_raw") <- n_raw
  d
}
