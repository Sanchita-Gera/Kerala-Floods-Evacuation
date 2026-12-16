# desc_targeting.R: who received a notice, by household characteristic (lane 6: tertile rows removed) (descriptive; answers the
# Abstract's targeting sentence). Rates are crude shares of households; the ward-cluster CI is a percentile ward bootstrap
# within district only (B = 2,000).
args <- commandArgs(trailingOnly = TRUE)
data_path <- if (length(args) >= 1) args[1] else "kerala_df.csv"
out_path  <- if (length(args) >= 2) args[2] else "desc_notice_by_characteristic.csv"
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))))
source(file.path(here, "R", "prepare.R"))
d <- prepare_data(data_path)
d$stratum <- factor(as.character(d$dist))   # lane 7: wards resampled within district only
d$any_notice <- as.integer(d$learnedevac == 1)
d$off_ip     <- as.integer(d$learnedevac == 1 & d$official_ip)
rows <- list(
  # lane 6: the ward flood-tertile rows are dropped (the tertile is no longer reported); lane 7: bootstrap strata are district only
  c("flooded", "1"), c("flooded", "0"),
  c("ses", "1"), c("ses", "0"),
  c("healthcond", "1"), c("healthcond", "0"),
  c("evac_awarerisk", "1"), c("evac_awarerisk", "0"))
stat <- function(dd) unlist(lapply(rows, function(r) {
  x <- dd[!is.na(dd[[r[1]]]) & as.character(dd[[r[1]]]) == r[2], ]
  c(mean(x$any_notice), mean(x$off_ip))
}))
est <- stat(d)
set.seed(20261204)
wards_by_stratum <- split(as.character(unique(d[, c("ward", "stratum")])$ward), unique(d[, c("ward", "stratum")])$stratum)
idx <- split(seq_len(nrow(d)), as.character(d$ward))
B <- 2000
draws <- replicate(B, {
  w <- unlist(lapply(wards_by_stratum, function(ws) sample(ws, length(ws), replace = TRUE)))
  stat(d[unlist(idx[w], use.names = FALSE), ])
})
out <- do.call(rbind, lapply(seq_along(rows), function(i) {
  x <- d[!is.na(d[[rows[[i]][1]]]) & as.character(d[[rows[[i]][1]]]) == rows[[i]][2], ]
  j <- 2 * i - 1
  data.frame(variable = rows[[i]][1], level = rows[[i]][2], n = nrow(x),
             any_notice_pct = round(100 * est[j], 1),
             any_lo = round(100 * quantile(draws[j, ], .025), 1), any_hi = round(100 * quantile(draws[j, ], .975), 1),
             official_inperson_pct = round(100 * est[j + 1], 1),
             ip_lo = round(100 * quantile(draws[j + 1, ], .025), 1), ip_hi = round(100 * quantile(draws[j + 1, ], .975), 1))
}))
write.csv(out, out_path, row.names = FALSE)
print(out, row.names = FALSE)
