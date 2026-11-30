# commontau(): min over study x arm of max observed time; fixed-model level; subgroup with factor levels unused/unsorted.
source("dev/validation/audit/core/setup.R")
dd <- data.frame(study = rep(c("s1","s2"), each = 6), arm = rep(c(0,1), 6), time = c(5,7,9,3,NA,12, 4,8,2,10,6,1))
cat("commontau:", commontau(dd), " expected:", min(tapply(dd$time, paste(dd$study, dd$arm), max, na.rm = TRUE)), "\n")
x <- fit(DATA$bcg, model = "fixed", level = 0.8); r <- rma(yi, vi, data = DATA$bcg, method = "EE", level = 80)
cat("fixed level 0.8:", tol(x$fixed$ci, c(r$ci.lb, r$ci.ub)), "\n")
g <- factor(c("b","a","c")[(seq_len(13) %% 3) + 1], levels = c("c","b","a","zz"))
s <- subgroup(fit(DATA$bcg), g); print(s$groups[, 1:5])
for (l in c("a","b","c")) cat(l, fit(DATA$bcg[g == l, ])$random$estimate, "\n")
