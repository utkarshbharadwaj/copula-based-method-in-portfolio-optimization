## =====================================================================
## Robustness checks: execution delay, break-even cost, sub-periods
## Run after copula_portfolio.R, from the same folder:  Rscript robustness.R
## Uses ARMA-GARCH margins with a Gaussian copula and analytic moments
## (mean mu_t, covariance D_t C D_t) in place of simulation.
## =====================================================================
s <- readLines("copula_portfolio.R")
eval(parse(text = s[seq_len(grep("^## ---------- 5\\.", s) - 1)]))
oos <- (CFG$window + 1):n
blocks <- split(oos, ceiling(seq_along(oos) / CFG$refit))
one <- function(b) {
  days <- blocks[[b]]; t0 <- days[1] - 1; win <- (t0 - CFG$window + 1):t0; k <- length(days)
  f <- lapply(1:d, function(j) fit_garch(R[win, j], SPECS$arma))
  p <- lapply(1:d, function(j) forecast_path(f[[j]], R[win, j], R[days[-k], j]))
  mu <- matrix(unlist(lapply(p, `[[`, "mu")), k, d)
  sg <- matrix(unlist(lapply(p, `[[`, "sigma")), k, d)
  C <- cor(sapply(f, `[[`, "z"))
  W <- array(0, c(k, 4, d))        # CET forecast, CET hist, GMV forecast, GMV hist
  for (i in 1:k) {
    X <- R[(days[i] - CFG$window):(days[i] - 1), ]
    V <- C * tcrossprod(sg[i, ])
    W[i, 1, ] <- w_cet(mu[i, ], V); W[i, 2, ] <- w_cet(colMeans(X), cov(X))
    W[i, 3, ] <- w_gmv(V);          W[i, 4, ] <- w_gmv(cov(X))
  }
  W
}
res <- if (.Platform$OS.type == "windows") lapply(seq_along(blocks), one) else
  mclapply(seq_along(blocks), one, mc.cores = CFG$cores)
W <- array(0, c(length(oos), 4, d)); i0 <- 0
for (a in res) { W[i0 + seq_len(dim(a)[1]), , ] <- a; i0 <- i0 + dim(a)[1] }

S <- exp(R[oos, ] / 100) - 1; od <- dates[oos]; N <- length(oos)
## daily simple portfolio returns; lag = trading delay in days
ret <- function(j, lag = 0, cost = 0) {
  w <- W[, j, ]
  if (lag) w <- w[c(rep(1, lag), 1:(N - lag)), ]
  rowSums(w * S) - cost * c(0, rowSums(abs(diff(w))))
}
ann <- function(x) 100 * (prod(1 + x)^(252 / length(x)) - 1)
sr  <- function(x) sqrt(252) * mean(x) / sd(x)

## stationary block bootstrap (mean block 10 days) for a Sharpe difference
boot_ci <- function(a, b, B = 5000, L = 10) {
  set.seed(1)
  d <- replicate(B, {
    start <- sample.int(N, N, TRUE); new <- runif(N) < 1 / L; new[1] <- TRUE
    g <- cumsum(new); pos <- seq_len(N) - ave(seq_len(N), g, FUN = min)
    i <- (start[which(new)][g] + pos - 1) %% N + 1
    sr(a[i]) - sr(b[i])
  })
  quantile(d, c(.025, .975))
}

rows <- NULL
for (rule in c("CET", "GMV")) for (lag in 0:2) {
  j <- if (rule == "CET") 1 else 3
  a <- ret(j, lag); h <- ret(j + 1, lag); ci <- boot_ci(a, h)
  rows <- rbind(rows, c(rule, lag, sprintf("%.1f", c(ann(h), ann(a),
    ann(ret(j + 1, lag, CFG$cost)), ann(ret(j, lag, CFG$cost)))),
    sprintf("%.2f", sr(a) - sr(h)), sprintf("[%.2f, %.2f]", ci[1], ci[2])))
}
writeLines(c("\\begin{table}[H]", "\\centering\\small",
  "\\caption{Effect of a trading delay on ARMA--GARCH forecast portfolios (daily rebalancing)}\\label{tab:delay}",
  "\\resizebox{\\textwidth}{!}{%", "\\begin{tabular}{lcrrrrrc}", "\\toprule",
  " & Delay & \\multicolumn{2}{c}{Before costs} & \\multicolumn{2}{c}{After 10 bp} & \\multicolumn{2}{c}{Sharpe difference} \\\\",
  "Rule & (days) & Historical & Forecast & Historical & Forecast & Estimate & 95\\% interval \\\\", "\\midrule",
  paste(apply(rows, 1, paste, collapse = " & "), "\\\\"), "\\bottomrule", "\\end{tabular}}",
  "\\par\\smallskip{\\footnotesize Returns are annualised, \\%. The Sharpe difference (forecast minus historical) is before costs; the interval is from 5000 stationary block bootstrap samples.}",
  "\\end{table}"), "output/tab_delay.tex")

per <- cut(od, as.Date(c("2012-01-01", "2016-01-01", "2020-01-01", "2023-01-01", "2027-01-01")),
           labels = c("2012--15", "2016--19", "2020--22", "2023--26"))
sub <- t(sapply(levels(per), function(p) { i <- per == p
  sprintf("%.1f", c(ann(ret(2)[i]), ann(ret(1)[i]), ann(ret(1, 1)[i]), ann(rowMeans(S)[i]))) }))
writeLines(c("\\begin{table}[H]", "\\centering\\small",
  "\\caption{Annualised return (\\%) of the CET portfolio by period, before costs}\\label{tab:sub}",
  "\\begin{tabular}{lrrrr}", "\\toprule",
  "Period & Historical & Forecast & Forecast, 1-day delay & Equal weight \\\\", "\\midrule",
  paste(levels(per), apply(sub, 1, paste, collapse = " & "), sep = " & ", collapse = " \\\\\n"),
  "\\\\", "\\bottomrule", "\\end{tabular}", "\\end{table}"), "output/tab_sub.tex")

f <- function(c) sum(log1p(ret(1, 0, c))) - sum(log1p(ret(2, 0, c)))
cat("CET break-even cost (bp):", round(1e4 * uniroot(f, c(0, .005))$root, 2), "\n")
print(rows); print(sub); cat("DONE\n")
