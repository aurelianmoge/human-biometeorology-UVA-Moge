# =============================================================================
# 04_export_curves.R - the pooled and regional curves of the paper's figures and acclimatization analysis,
# from the saved two-stage models (models/pooled_Tmin.rds, stage1_Tmin.rds). The exposure basis is rebuilt with
# splines::ns and the same knots (regional P10, P75, P90), as dlnm::onebasis(fun = "ns") builds it.
# Output: tables/03_curves/pooled_curves_fine.csv   pooled cumulative curves on a fine grid, centred at the MMT
#         tables/03_curves/pooled_curves_median.csv centred at the median Tmin (as DeGuzman et al. 2026)
#         tables/03_curves/regional_mmt.csv         regional MMT, own data (stage 1) and pooled (BLUP), 1,000 draws
# =============================================================================
source("2. Scripts/00_setup/config.R")
STAGE <- "03_curves"; set.seed(20261201)                # seed of the published draws
P  <- read_model("pooled_Tmin"); S1 <- read_model("stage1_Tmin")
basis <- function(x, q) ns(x, knots = q[sapply(c(.10, .75, .90), pidx)], Boundary.knots = range(q))
mmt_of <- function(B, cf, x, inr) x[inr][which.min((B %*% cf)[inr])]
centred <- function(p, centre, n) {                    # pooled curve on the statewide average percentile scale
  q <- p$tavg; x <- seq(q[pidx(.001)], q[pidx(.999)], length.out = n)
  X <- sweep(basis(x, q), 2, basis(centre, q), "-")
  data.table(temp = x, pct = approx(q, PCT, x, ties = mean)$y, logrr = drop(X %*% p$coef), se = sqrt(rowSums((X %*% p$vcov) * X)))
}

## 1. pooled curves centred at the MMT, and at the median
fine <- rbindlist(lapply(names(P), function(k) {
  p <- P[[k]]; xm <- p$tavg[pidx(p$mmt)]
  cbind(group = sub("\\|.*", "", k), window = sub(".*\\|", "", k), centred(p, xm, 400), mmt_pct = p$mmt, mmt_temp = xm)
}))
write_tab(fine, STAGE, "pooled_curves_fine")
med <- rbindlist(lapply(GROUPS, function(g) {
  p <- P[[paste0(g, "|cum")]]; cbind(group = g, centred(p, p$tavg[pidx(.5)], 300), median_temp = p$tavg[pidx(.5)])
}))
write_tab(med, STAGE, "pooled_curves_median")

## 2. regional MMTs: stage 1 (the region's own data) and BLUP (shrunk to the pooled curve), with 1,000 draws
reg <- rbindlist(lapply(S1, function(s) {
  k <- paste0(s$group, "|cum"); if (is.null(s$red$cum) || is.null(P[[k]])) return(NULL)
  q <- s$pct; x <- seq(q[pidx(.001)], q[pidx(.999)], length.out = 300); pc <- approx(q, PCT, x, ties = mean)$y
  B <- basis(x, q); inr <- which(pc >= .01 & pc <= .99)
  est <- list(stage1 = list(cf = s$red$cum$coef, V = s$red$cum$vcov),
              blup = list(cf = P[[k]]$blup[[s$region]]$blup, V = P[[k]]$blup[[s$region]]$vcov))
  rbindlist(lapply(names(est), function(e) {
    cf <- est[[e]]$cf; m <- mmt_of(B, cf, x, inr)
    mb <- apply(mvrnorm(1000, cf, est[[e]]$V), 1, function(c) mmt_of(B, c, x, inr))
    data.table(region = s$region, group = s$group, estimate = e, mmt_C = m, mmt_lo = quantile(mb, .025), mmt_hi = quantile(mb, .975),
               mmt_pct = approx(x, pc, m)$y)
  }))
}))
write_tab(reg, STAGE, "regional_mmt")
cat("pooled", nrow(fine), "median", nrow(med), "regional", nrow(reg), "\n")
