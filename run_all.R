!/usr/bin/env Rscript
# Kerala evacuation paper, revision analysis: run everything.
#   Rscript run_all.R [--data PATH] [--out DIR] [--B 2000] [--Bsens 500] [--cores 4] [--seed 20261204] [--strata dist] [--only NAMES] [--quick]
# --quick: B = Bsens = 20, for a smoke test. The csv is read in place; nothing is written next to it.
setwd("C:/Users/sanch/Dropbox/Desktop/Public Health Masters/Harvard/Research/Balsari Lab/Kerala/Data/kerala_revision_code")
args <- c("--data", "../kerala_df.csv", "--out", "output_new", "--cores", "32", "--strata", "dist")
opt <- function(name, default) { i <- match(paste0("--", name), args); if (is.na(i)) default else args[i + 1] }
quick <- "--quick" %in% args
ONLY  <- opt("only", "")   # comma-separated spec names: run only these bootstraps (skips descriptives/diagnostics)
DATA  <- opt("data", "kerala_df.csv")
OUT   <- opt("out", "output")
B     <- if (quick) 20L else as.integer(opt("B", 2000))
BSENS <- if (quick) 20L else as.integer(opt("Bsens", 500))
CORES <- as.integer(opt("cores", 4))
SEED  <- as.integer(opt("seed", 20261204))
STRATA <- opt("strata", "dist_tertile")       
here <- function(...) file.path(".", ...)
for (f in c("prepare.R", "estimators.R", "analyses.R", "diagnostics.R")) source(here("R", f))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE, mode = "0700")
logf <- file.path(OUT, "run_log.txt")
say <- function(...) { m <- paste0(format(Sys.time(), "%H:%M:%S "), ...); cat(m, "\n"); cat(m, "\n", file = logf, append = TRUE) }
wcsv <- function(x, name) write.csv(x, file.path(OUT, name), row.names = FALSE)
status <- data.frame(step = character(), ok = logical(), seconds = numeric(), note = character())
step <- function(name, expr) {
  t0 <- Sys.time(); say("start ", name)
  r <- tryCatch({ force(expr); "" }, error = function(e) conditionMessage(e))
  status[nrow(status) + 1, ] <<- list(name, r == "", as.numeric(difftime(Sys.time(), t0, units = "secs")), r)
  say(if (r == "") "done  " else "FAILED ", name, if (r != "") paste(":", r) else "")
}
say("B=", B, " Bsens=", BSENS, " cores=", CORES, " seed=", SEED, if (quick) " QUICK" else "")

d <- prepare_data(DATA)
if (STRATA == "dist") d$stratum <- factor(as.character(d$dist))   
say("rows: raw ", attr(d, "n_raw"), ", analysed ", nrow(d))

if (!nzchar(ONLY)) step("descriptives", { ds <- descriptives(d); for (n in names(ds)) wcsv(ds[[n]], paste0("desc_", n, ".csv")) })
if (!nzchar(ONLY)) step("balance_overlap_primary", {
  bt <- balance_threearm(d, COVS_PRIM)
  wcsv(bt$balance, "primary_balance.csv"); wcsv(bt$overlap_arms, "primary_overlap_arms_ESS.csv")
  wcsv(bt$overlap_population, "primary_overlap_population.csv"); wcsv(bt$overlap_wards, "primary_overlap_wards.csv")
  plot_overlap(bt, file.path(OUT, "fig_overlap_primary.png"))
})
if (!nzchar(ONLY)) step("decomposition_grid", wcsv(decomposition_grid(d), "decomposition_grid_aim1.csv"))
if (!nzchar(ONLY)) step("crosschecks", { cc <- crosschecks(d); wcsv(data.frame(fit = rownames(cc), cc), "primary_crosschecks.csv") })

specs <- spec_list(d)
if (nzchar(ONLY)) specs <- specs[strsplit(ONLY, ",")[[1]]]
res <- list()
for (nm in names(specs)) {
  s <- specs[[nm]]; Bn <- if (nm == "primary") B else BSENS
  step(paste0("boot_", nm), {
    bs <- strat_ward_boot(s$data, s$fun, Bn, seed = SEED, cores = CORES)
    r <- summarise_boot(bs, nm, Bn)
    r$group <- s$group; r$description <- s$desc
    res[[nm]] <- r
    saveRDS(bs$t, file.path(OUT, paste0("boot_draws_", nm, ".rds")))
  })
  if (length(res)) wcsv(do.call(rbind, res), "results_all.csv")   # written as it goes
}
allres <- do.call(rbind, res)
step("evalues", wcsv(evalues_table(allres[allres$analysis %in% c("primary", "flooded", "not_flooded", "aim1_any", "aim1_flooded", "aim2_not_flooded", "aim2_flooded", "aim1_not_flooded", "aim2_ip", "ipw_aim1", "ipw_threearm"), ]),
                    "evalues_main.csv"))
if (!nzchar(ONLY)) step("forest_plot", plot_forest(allres, file.path(OUT, "fig2_forest_RD.png")))
wcsv(status, "run_status.csv")
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
say("finished; failed steps: ", sum(!status$ok))