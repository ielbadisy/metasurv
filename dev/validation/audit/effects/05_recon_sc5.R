# Drill-down: scenario 5 of 04_reconstructkm.R (noise = 2), number-at-risk mismatch.
src <- readLines(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "04_reconstructkm.R"))
eval(parse(text = src[1:which(grepl("^res <- NULL", src)) - 1]))
sc <- 5; a <- sim_arm(200, .08, 10 + sc); b <- sim_arm(200, .05, 20 + sc)
tr <- TRISK[TRISK <= min(max(a$time), max(b$time))]; ra <- nrisk_at(a, tr)
pa <- digitise(a, 2, 1, sc)
ma <- withCallingHandlers(reconstructkm(pa$time, pa$surv, tr, ra), warning = function(w) {cat("WARN:", conditionMessage(w), "\n"); invokeRestart("muffleWarning")})
ga <- guyot(pa, tr, ra); names(ga)[1:2] <- c("time", "status")
print(rbind(trisk = tr, true = ra, pkg = nrisk_at(ma, tr), guyot = nrisk_at(ga, tr)))
# patients at exactly a risk time
print(table(ma$time[ma$time %in% tr]))
# compare with preprocessed (IPDfromKM cleans data differently) by feeding pkg the IPDfromKM-preprocessed points
pr <- suppressWarnings(preprocess(dat = pa, trisk = tr, nrisk = ra, maxy = 1))
str(pr$preprocessdat)
mp <- reconstructkm(pr$preprocessdat$time, pr$preprocessdat$surv, tr, ra)
print(rbind(pkg_on_prep = nrisk_at(mp, tr)))
gt <- getIPD(pr, 1)$IPD; cat("identical to Guyot on same cleaned input:", isTRUE(all.equal(sort(mp$time), sort(gt[[1]]))),
  " events", sum(mp$status), sum(gt[[2]]), "\n")
print(rbind(guyot_on_prep = nrisk_at(gt, tr)))
# first interval detail
pp <- pr$preprocessdat; cat("points in [0,4):", sum(pp$time < 4), " S at last pt <4:", tail(pp$surv[pp$time < 4], 1),
  " implied censor:", 200 * tail(pp$surv[pp$time < 4], 1) - 148, "\n")
print(head(pp[pp$time > 3.5 & pp$time < 4.6, ], 20))
cat("pkg clean_km points at ~4:\n"); km <- msurv_clean_km(pa$time, pa$surv, tr); print(cbind(km$time, km$surv)[km$time > 3.5 & km$time < 4.6, ])
