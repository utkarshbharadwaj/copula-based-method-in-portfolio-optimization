## =====================================================================
## GARCH-EVT-copula portfolio optimisation on NIFTY 50 stocks
## Replication of Sahamkhadam, Stephan & Ostermark (2018), IJF 34(3)
##
## Run from the folder that contains main.tex:   Rscript copula_portfolio.R
## Outputs (tables, figures, text used by main.tex) go to ./output
## Finished blocks are cached in ./cache, so an interrupted run resumes.
## =====================================================================

# install.packages(c("rugarch","spd","copula","quantmod","quadprog","lpSolve"))
suppressPackageStartupMessages({
  library(rugarch); library(spd); library(copula)
  library(quadprog); library(lpSolve); library(parallel)
})

## ---------- 0. Settings ----------------------------------------------
env <- function(x, d) as.numeric(Sys.getenv(x, d))
CFG <- list(
  tickers = c("RELIANCE.NS","HDFCBANK.NS","ICICIBANK.NS","INFY.NS","TCS.NS",
              "ITC.NS","LT.NS","SBIN.NS","HINDUNILVR.NS","BHARTIARTL.NS"),
  index   = "^NSEI",
  from    = "2007-09-25", to = "2026-09-01",   # period of the Yahoo link
  window  = 1260,                              # estimation window (paper)
  nsim    = env("NSIM", 10000),                # simulated scenarios (paper)
  refit   = env("REFIT", 5),                   # re-estimate every k days (paper: 1)
  beta    = 0.90,                              # CVaR level (paper)
  tail    = 0.10,                              # EVT tail fraction (paper)
  cost    = 0.0010,                            # 10 bp per unit traded (extension)
  cores   = env("CORES", max(1, detectCores() - 1)),
  seed    = 2026
)
dir.create("data",   showWarnings = FALSE)
dir.create("output", showWarnings = FALSE)

## ---------- 1. Data ---------------------------------------------------
get_prices <- function() {
  if (file.exists("data/prices.csv"))
    return(read.csv("data/prices.csv", check.names = FALSE))
  suppressPackageStartupMessages(library(quantmod))
  pull <- function(s) {
    for (k in 1:3) {
      x <- tryCatch(getSymbols(s, src = "yahoo", from = CFG$from, to = CFG$to,
                               auto.assign = FALSE), error = function(e) NULL)
      if (!is.null(x)) break
      Sys.sleep(5)
    }
    if (is.null(x)) stop("Download failed for ", s)
    out <- data.frame(Date = as.character(index(x)), v = as.numeric(Ad(x)))
    names(out)[2] <- s
    out
  }
  L <- lapply(c(CFG$tickers, CFG$index), pull)
  P <- Reduce(function(a, b) merge(a, b, by = "Date", all = TRUE), L)
  write.csv(P, "data/prices.csv", row.names = FALSE)
  P
}

P <- get_prices()
P <- P[order(P$Date), ]
S <- as.matrix(P[, CFG$tickers])
keep <- complete.cases(S) & rowSums(S <= 0, na.rm = TRUE) == 0
idx <- zoo::na.locf(P[[CFG$index]], na.rm = FALSE)[keep]
S <- S[keep, ]; dates <- as.Date(P$Date[keep])
R <- 100 * diff(log(S))                 # daily log returns in percent
dates <- dates[-1]
## drop non-trading rows that Yahoo fills with the previous price
live <- rowSums(R != 0) > 0
R <- R[live, ]; dates <- dates[live]
idx_ret <- diff(log(idx))[live] * 100
names_short <- sub("\\.NS$", "", CFG$tickers)
colnames(R) <- names_short
n <- nrow(R); d <- ncol(R)
stopifnot(n > CFG$window + 250)
big <- which(abs(R) > 25, arr.ind = TRUE)
if (nrow(big)) {
  cat("CHECK these returns beyond 25% (possible Yahoo adjustment errors):\n")
  print(data.frame(date = dates[big[, 1]], stock = names_short[big[, 2]], ret = R[big]))
}
cat("Returns:", n, "days,", format(dates[1]), "to", format(dates[n]), "\n")

## ---------- 2. Marginal models ---------------------------------------
spec_of <- function(arma, dist) ugarchspec(
  variance.model = list(model = "sGARCH", garchOrder = c(1, 1)),
  mean.model = list(armaOrder = if (arma) c(1, 1) else c(0, 0), include.mean = TRUE),
  distribution.model = dist)

## GARCH(1,1) with Student-t errors; ARMA(1,1)-GARCH(1,1) with normal errors
SPECS <- list(garch = spec_of(FALSE, "std"), arma = spec_of(TRUE, "norm"))

fit_garch <- function(x, spec) {
  f <- tryCatch(suppressWarnings(ugarchfit(spec, x, solver = "hybrid")),
                error = function(e) NULL)
  ok <- !is.null(f) && convergence(f) == 0
  if (ok) {
    cf <- coef(f)
    z <- as.numeric(residuals(f, standardize = TRUE))
    e <- as.numeric(residuals(f)); s <- as.numeric(sigma(f))
  } else {                                   # fallback: constant mean and variance
    cf <- c(mu = mean(x), omega = var(x), alpha1 = 0, beta1 = 0, shape = 8)
    e <- x - mean(x); s <- rep(sd(x), length(x)); z <- e / s
  }
  get <- function(k) if (k %in% names(cf)) unname(cf[k]) else 0
  list(ok = ok, z = z, e_last = tail(e, 1), h_last = tail(s, 1)^2,
       mu = get("mu"), ar = get("ar1"), ma = get("ma1"), omega = get("omega"),
       alpha = get("alpha1"), beta = get("beta1"),
       shape = if ("shape" %in% names(cf)) unname(cf["shape"]) else NA)
}

## one-step-ahead mean and volatility for days (end of window + 1 ... + k),
## updating the recursion with realised returns while parameters stay fixed
forecast_path <- function(m, x_window, x_new) {
  k <- length(x_new) + 1
  mu <- sg <- numeric(k)
  r <- tail(x_window, 1); e <- m$e_last; h <- m$h_last
  for (i in 1:k) {
    mu[i] <- m$mu + m$ar * (r - m$mu) + m$ma * e
    h <- m$omega + m$alpha * e^2 + m$beta * h
    sg[i] <- sqrt(h)
    if (i < k) { r <- x_new[i]; e <- r - mu[i] }
  }
  list(mu = mu, sigma = sg)
}

## Semi-parametric margin: GPD tails + Gaussian-kernel centre (spd package)
fit_spd <- function(z) spdfit(z, upper = 1 - CFG$tail, lower = CFG$tail,
                              tailfit = "GPD", type = "mle",
                              kernelfit = "normal", information = "observed")
clamp <- function(u) pmin(pmax(u, 1e-6), 1 - 1e-6)

## ---------- 3. Copulas ------------------------------------------------
FAMILIES <- c("Gaussian", "Student-t", "Clayton", "Frank", "Gumbel")

make_pd <- function(S) {
  e <- eigen(S, symmetric = TRUE)
  if (min(e$values) > 1e-6) return(S)
  S <- e$vectors %*% diag(pmax(e$values, 1e-6)) %*% t(e$vectors)
  cov2cor(S)
}

fit_copula <- function(U, family) {
  p <- ncol(U)
  ll <- function(cop) {
    v <- sum(dCopula(U, cop, log = TRUE))
    if (is.finite(v)) v else -1e10
  }
  if (family == "Gaussian") {
    S <- make_pd(cor(qnorm(U)))
    cop <- normalCopula(P2p(S), dim = p, dispstr = "un")
    return(list(cop = cop, ll = ll(cop), npar = p * (p - 1) / 2,
                par = c(avg_rho = mean(P2p(S)))))
  }
  if (family == "Student-t") {          # Sigma from Kendall's tau, nu by profile ML
    S <- make_pd(sin(pi / 2 * pcaPP::cor.fk(U)))
    mk <- function(nu) tCopula(P2p(S), dim = p, dispstr = "un", df = nu, df.fixed = TRUE)
    o <- optimize(function(v) ll(mk(v)), c(2.5, 60), maximum = TRUE, tol = 0.05)
    return(list(cop = mk(o$maximum), ll = o$objective, npar = p * (p - 1) / 2 + 1,
                par = c(avg_rho = mean(P2p(S)), nu = o$maximum)))
  }
  mk <- switch(family,
               Clayton = function(th) claytonCopula(th, dim = p),
               Frank   = function(th) frankCopula(th, dim = p),
               Gumbel  = function(th) gumbelCopula(th, dim = p))
  rng <- switch(family, Clayton = c(0.01, 10), Frank = c(0.05, 25), Gumbel = c(1.001, 8))
  o <- optimize(function(th) ll(mk(th)), rng, maximum = TRUE, tol = 1e-3)
  list(cop = mk(o$maximum), ll = o$objective, npar = 1, par = c(theta = o$maximum))
}

## ---------- 4. Allocation rules --------------------------------------
w_clean <- function(w) { w[w < 1e-8] <- 0; w / sum(w) }

w_gmv <- function(S) {
  p <- ncol(S)
  w_clean(solve.QP(2 * S + diag(1e-8, p), rep(0, p),
                   cbind(1, diag(p)), c(1, rep(0, p)), meq = 1)$solution)
}

## maximum Sharpe ratio (risk-free rate 0); GMV if no asset has positive mean
w_cet <- function(mu, S) {
  p <- length(mu)
  if (max(mu) <= 1e-8) return(w_gmv(S))
  y <- solve.QP(2 * S + diag(1e-8, p), rep(0, p),
                cbind(mu / max(mu), diag(p)), c(1, rep(0, p)), meq = 1)$solution
  w_clean(y)
}

## Rockafellar-Uryasev minimum CVaR, solved by cutting planes (exact LP
## solution, far faster than one constraint per scenario)
w_mincvar <- function(X, beta = CFG$beta, w0 = NULL, tol = 1e-4, itmax = 300) {
  p <- ncol(X); m <- max(1, round(nrow(X) * (1 - beta)))
  w <- if (is.null(w0)) rep(1 / p, p) else w0
  G <- NULL; best <- Inf; wbest <- w
  for (it in 1:itmax) {
    loss <- -drop(X %*% w)
    q <- sort(loss, partial = length(loss) - m + 1)[length(loss) - m + 1]
    worst <- which(loss >= q)
    if (length(worst) > m) worst <- worst[order(loss[worst], decreasing = TRUE)[1:m]]
    val <- mean(loss[worst])
    if (val < best) { best <- val; wbest <- w }
    G <- rbind(G, -colMeans(X[worst, , drop = FALSE]))
    ## variables: w (p), z+, z-    minimise z subject to z >= G w
    A <- rbind(c(rep(1, p), 0, 0), cbind(-G, 1, -1))
    s <- lp("min", c(rep(0, p), 1, -1), A, c("=", rep(">=", nrow(G))), c(1, rep(0, nrow(G))))
    if (s$status != 0) break
    if (best - s$objval < tol) break
    w <- s$solution[1:p]
  }
  w_clean(wbest)
}

OPT <- c("GMV", "MinCVaR", "CET")
weights_for <- function(X, prev = NULL) {
  mu <- colMeans(X); S <- cov(X)
  rbind(GMV = w_gmv(S), MinCVaR = w_mincvar(X, w0 = prev), CET = w_cet(mu, S))
}

## ---------- 5. Rolling-window back-test -------------------------------
MARG <- c("ARMA-GARCH-EVT", "GARCH-EVT", "GARCH-STD")
MODELS <- c("Historical", as.vector(t(outer(MARG, FAMILIES, paste))))
oos <- (CFG$window + 1):n               # out-of-sample days
blocks <- split(oos, ceiling(seq_along(oos) / CFG$refit))

run_block <- function(b) {
  days <- blocks[[b]]; t0 <- days[1] - 1
  win <- (t0 - CFG$window + 1):t0
  set.seed(CFG$seed + b)
  k <- length(days)
  W <- array(0, c(k, length(MODELS), 3, d),
             dimnames = list(NULL, MODELS, OPT, names_short))
  ## historical benchmark: re-optimised every day on the last 1260 returns
  prev <- NULL
  for (i in 1:k) {
    X <- R[(days[i] - CFG$window):(days[i] - 1), ]
    W[i, "Historical", , ] <- weights_for(X, prev)
    prev <- W[i, "Historical", "MinCVaR", ]
  }
  ## marginals
  fits <- lapply(SPECS, function(sp) lapply(1:d, function(j) fit_garch(R[win, j], sp)))
  paths <- lapply(fits, function(f) lapply(1:d, function(j)
    forecast_path(f[[j]], R[win, j], R[days[-k], j])))
  failures <- sum(!unlist(lapply(fits, function(f) sapply(f, `[[`, "ok"))))
  
  for (mg in MARG) {
    key <- if (mg == "ARMA-GARCH-EVT") "arma" else "garch"
    f <- fits[[key]]
    if (mg == "GARCH-STD") {
      U <- sapply(f, function(m) pdist("std", m$z, shape = m$shape))
      inv <- function(u, j) qdist("std", u, shape = f[[j]]$shape)
    } else {
      sp <- lapply(f, function(m) fit_spd(m$z))
      U <- sapply(1:d, function(j) pspd(f[[j]]$z, sp[[j]]))
      inv <- function(u, j) qspd(u, sp[[j]])
    }
    U <- clamp(U)
    mu  <- matrix(unlist(lapply(paths[[key]], `[[`, "mu")),    k, d)
    sig <- matrix(unlist(lapply(paths[[key]], `[[`, "sigma")), k, d)
    stopifnot(sapply(paths[[key]], function(q) length(q$mu) == k))
    for (fam in FAMILIES) {
      cf <- fit_copula(U, fam)
      V <- clamp(rCopula(CFG$nsim, cf$cop))
      Z <- sapply(1:d, function(j) inv(V[, j], j))     # simulated residuals
      name <- paste(mg, fam); prev <- NULL
      for (i in 1:k) {
        X <- sweep(sweep(Z, 2, sig[i, ], "*"), 2, mu[i, ], "+")
        W[i, name, , ] <- weights_for(X, prev)
        prev <- W[i, name, "MinCVaR", ]
      }
    }
  }
  list(W = W, days = days, failures = failures)
}

cache <- file.path("cache", sprintf("refit%d_nsim%d_n%d", CFG$refit, CFG$nsim, n))
dir.create(cache, recursive = TRUE, showWarnings = FALSE)
do_block <- function(b) {
  f <- file.path(cache, sprintf("block%05d.rds", b))
  if (!file.exists(f)) saveRDS(run_block(b), f)
  f
}

cat("Back-test:", length(oos), "days,", length(blocks), "estimation blocks,",
    CFG$cores, "core(s)\n")
t_start <- Sys.time()
if (CFG$cores > 1) {
  cl <- makeCluster(CFG$cores)
  invisible(clusterEvalQ(cl, suppressPackageStartupMessages({
    library(rugarch); library(spd); library(copula); library(quadprog); library(lpSolve) })))
  clusterExport(cl, ls(globalenv()))
  files <- unlist(parLapplyLB(cl, seq_along(blocks), do_block, chunk.size = 1))
  stopCluster(cl)
} else {
  files <- vapply(seq_along(blocks), do_block, "")
}
cat("Back-test finished in", format(round(Sys.time() - t_start, 1)), "\n")

res <- lapply(files, readRDS)
W <- array(0, c(length(oos), length(MODELS), 3, d),
           dimnames = list(NULL, MODELS, OPT, names_short))
for (r in res) W[match(r$days, oos), , , ] <- r$W
failures <- sum(sapply(res, `[[`, "failures"))

## ---------- 6. Portfolio returns and rebalancing ----------------------
od <- dates[oos]; Ro <- R[oos, ]
ym <- format(od, "%Y"); mo <- as.integer(format(od, "%m"))
period <- list(
  daily = seq_along(od), weekly = format(od, "%G-%V"), monthly = format(od, "%Y-%m"),
  quarterly = paste(ym, (mo - 1) %/% 3), semiannually = paste(ym, (mo - 1) %/% 6),
  annually = ym)
## index of the day whose weights are in force (first day of each period)
hold <- lapply(period, function(g) match(g, g))
FREQ <- names(period)

ann_stats <- function(r, turn) {        # r: daily percent log returns
  s <- exp(r / 100) - 1
  wealth <- 100 * cumprod(1 + s)
  c(AnnRet = unname(100 * (tail(wealth / 100, 1)^(252 / length(r)) - 1)),
    SD = sd(r), P1 = unname(quantile(r, 0.01)), P99 = unname(quantile(r, 0.99)),
    Sharpe = sqrt(252) * mean(r) / sd(r),
    MaxDD = 100 * max(1 - wealth / cummax(pmax(wealth, 100))),
    Wealth = unname(tail(wealth, 1)), Turnover = 252 * mean(turn),
    NetWealth = unname(tail(100 * cumprod(1 + s - CFG$cost * turn), 1)))
}

## weights drift with prices between rebalancings are ignored (target weights
## are restored daily), so turnover counts only changes of the target
port <- function(model, opt, freq) {
  w <- W[hold[[freq]], model, opt, ]
  r <- 100 * log1p(rowSums(w * (exp(Ro / 100) - 1)))
  turn <- c(0, rowSums(abs(diff(w))))
  list(r = r, turn = turn)
}

grid <- expand.grid(model = MODELS, freq = FREQ, opt = OPT, stringsAsFactors = FALSE)
stats <- t(mapply(function(m, o, f) { p <- port(m, o, f); ann_stats(p$r, p$turn) },
                  grid$model, grid$opt, grid$freq))
grid <- cbind(grid, stats); rownames(grid) <- NULL
write.csv(grid, "output/all_288_strategies.csv", row.names = FALSE)

ref_stats <- rbind(
  "Equal weight (1/N)" = ann_stats(100 * log1p(rowMeans(exp(Ro / 100) - 1)), rep(0, length(od))),
  "NIFTY 50 index"     = ann_stats(replace(idx_ret[oos], is.na(idx_ret[oos]), 0), rep(0, length(od))))

## ---------- 7. Regressions (paper eq. 25, Table 5) --------------------
reg <- list()
for (o in OPT) for (y in c("SD", "P1", "P99")) {
  g <- grid[grid$opt == o, ]
  g$model <- factor(g$model, levels = MODELS)
  g$freq  <- factor(g$freq, levels = rev(FREQ))    # reference: annually
  reg[[paste(o, y)]] <- lm(reformulate(c("model", "freq"), y), data = g)
}

## ---------- 8. LaTeX tables -------------------------------------------
tex <- function(x) gsub("&", "\\\\&", gsub("_", "\\\\_", x))
fmt <- function(x, k = 3) formatC(x, format = "f", digits = k)
write_tab <- function(file, M, caption, label, note = NULL, size = "\\small", align = NULL) {
  if (is.null(align)) align <- paste0("l", strrep("r", ncol(M) - 1))
  body <- apply(M, 1, function(z) paste(tex(z), collapse = " & "))
  writeLines(c("\\begin{table}[H]", "\\centering", size,
               paste0("\\caption{", caption, "}\\label{", label, "}"),
               "\\resizebox{\\ifdim\\width>\\textwidth\\textwidth\\else\\width\\fi}{!}{%",
               paste0("\\begin{tabular}{", align, "}"), "\\toprule",
               paste(paste(colnames(M), collapse = " & "), "\\\\"), "\\midrule",
               paste(body, "\\\\"), "\\bottomrule", "\\end{tabular}}",
               if (!is.null(note)) paste0("\\par\\smallskip{\\footnotesize ", note, "}"),
               "\\end{table}"), file)
}

## 8.1 descriptive statistics
desc <- t(apply(R, 2, function(x) {
  z <- (x - mean(x)) / sqrt(mean((x - mean(x))^2))
  S <- mean(z^3); K <- mean(z^4) - 3
  c(mean(x), sd(x), S, K, length(x) / 6 * (S^2 + K^2 / 4))
}))
write_tab("output/tab_desc.tex",
          data.frame(Series = rownames(desc), `Mean (\\%)` = fmt(desc[, 1]), `Std.\\ dev.\\ (\\%)` = fmt(desc[, 2]),
                     Skewness = fmt(desc[, 3], 2), `Excess kurtosis` = fmt(desc[, 4], 2),
                     JB = fmt(desc[, 5], 0), check.names = FALSE),
          "Descriptive statistics of daily log returns", "tab:desc")

## 8.2 full-sample GARCH and EVT estimates, copula fits
full <- lapply(SPECS, function(sp) lapply(1:d, function(j) fit_garch(R[, j], sp)))
g <- full$garch; a <- full$arma
pick <- function(L, k) fmt(sapply(L, `[[`, k))
write_tab("output/tab_garch.tex",
          data.frame(Series = names_short, `$\\mu$` = pick(g, "mu"), `$\\omega$` = pick(g, "omega"),
                     `$\\alpha_1$` = pick(g, "alpha"), `$\\beta_1$` = pick(g, "beta"), `$\\nu$` = fmt(sapply(g, `[[`, "shape"), 2),
                     `$\\mu$ ` = pick(a, "mu"), `$\\phi$` = pick(a, "ar"), `$\\theta$` = pick(a, "ma"),
                     `$\\omega$ ` = pick(a, "omega"), `$\\alpha_1$ ` = pick(a, "alpha"), `$\\beta_1$ ` = pick(a, "beta"),
                     check.names = FALSE),
          "Full-sample estimates: GARCH(1,1)-$t$ (columns 2--6) and ARMA(1,1)-GARCH(1,1)-normal (columns 7--12)",
          "tab:garch")

evt <- t(sapply(g, function(m) {
  s <- fit_spd(m$z)
  up <- s@fit$upperFit@fit$par.ests; lo <- s@fit$lowerFit@fit$par.ests
  th <- s@threshold
  c(th$upper, up[["xi"]], up[["beta"]], th$lower, lo[["xi"]], lo[["beta"]])
}))
write_tab("output/tab_evt.tex",
          data.frame(Series = names_short, `$u^R$` = fmt(evt[, 1]), `$\\xi^R$` = fmt(evt[, 2]),
                     `$\\beta^R$` = fmt(evt[, 3]), `$u^L$` = fmt(evt[, 4]), `$\\xi^L$` = fmt(evt[, 5]),
                     `$\\beta^L$` = fmt(evt[, 6]), check.names = FALSE),
          "Full-sample GPD tail estimates for GARCH(1,1) standardised residuals", "tab:evt")

sp <- lapply(g, function(m) fit_spd(m$z))
U <- clamp(sapply(1:d, function(j) pspd(g[[j]]$z, sp[[j]])))
cf <- lapply(FAMILIES, function(f) fit_copula(U, f)); names(cf) <- FAMILIES
aic <- sapply(cf, function(x) 2 * x$npar - 2 * x$ll)
write_tab("output/tab_copula.tex",
          data.frame(Copula = FAMILIES,
                     Estimate = sapply(cf, function(x) paste(sprintf("$%s=%.3f$",
                                                                     c(avg_rho = "\\bar\\rho", nu = "\\nu", theta = "\\theta")[names(x$par)], x$par), collapse = ", ")),
                     Parameters = sapply(cf, `[[`, "npar"), `Log-likelihood` = fmt(sapply(cf, `[[`, "ll"), 1),
                     AIC = fmt(aic, 1), check.names = FALSE),
          "Full-sample copula fits to the GARCH--EVT probability transforms", "tab:copfit",
          align = "llrrr")

## 8.3 performance (daily rebalancing), one table per optimiser
onames <- c(GMV = "GMV", MinCVaR = "Min-CVaR", CET = "CET")
for (o in OPT) {
  g1 <- grid[grid$opt == o & grid$freq == "daily", ]
  M <- rbind(as.matrix(g1[, colnames(ref_stats)]), ref_stats)
  write_tab(sprintf("output/tab_perf_%s.tex", o),
            data.frame(Strategy = c(g1$model, rownames(ref_stats)), `Return` = fmt(M[, "AnnRet"], 2),
                       SD = fmt(M[, "SD"]), P1 = fmt(M[, "P1"]), P99 = fmt(M[, "P99"]),
                       Sharpe = fmt(M[, "Sharpe"], 2), `Max DD` = fmt(M[, "MaxDD"], 1),
                       Wealth = fmt(M[, "Wealth"], 0), Turnover = fmt(M[, "Turnover"], 1),
                       `Net wealth` = fmt(M[, "NetWealth"], 0), check.names = FALSE),
            paste0("Out-of-sample performance of ", onames[o], " portfolios, daily rebalancing"),
            paste0("tab:perf", o),
            note = "Return: annualised, \\%. SD, P1, P99: daily, \\%. Max DD: maximum drawdown, \\%. Wealth: value of an initial 100. Turnover: annual, in units of portfolio value. Net wealth: after 10 basis points per unit traded.")
}

## 8.4 regression table, split by optimiser so that it fits the page
stars <- function(p) ifelse(p < .01, "***", ifelse(p < .05, "**", ifelse(p < .1, "*", "")))
terms_lab <- c(paste0("model", MODELS[-1]), paste0("freq", rev(FREQ)[-1]), "(Intercept)")
row_lab <- c(MODELS[-1], paste("Rebalancing", rev(FREQ)[-1]), "Constant")
for (o in OPT) {
  cols <- lapply(c("SD", "P1", "P99"), function(y) {
    s <- coef(summary(reg[[paste(o, y)]]))[terms_lab, ]
    sprintf("%.3f$^{%s}$ (%.3f)", s[, 1], stars(s[, 4]), s[, 2])
  })
  M <- data.frame(Term = row_lab, SD = cols[[1]], P1 = cols[[2]], P99 = cols[[3]])
  M <- rbind(M, c("$R^2$", sapply(c("SD", "P1", "P99"), function(y) fmt(summary(reg[[paste(o, y)]])$r.squared))))
  body <- apply(M, 1, paste, collapse = " & ")     # cells already contain LaTeX
  writeLines(c("\\begin{table}[H]", "\\centering\\footnotesize",
               sprintf("\\caption{Regression of risk measures on modelling choices, %s portfolios (96 strategies)}\\label{tab:reg%s}", onames[o], o),
               "\\begin{tabular}{lrrr}", "\\toprule", "Term & SD & P1 & P99 \\\\", "\\midrule",
               paste(body, "\\\\"), "\\bottomrule", "\\end{tabular}",
               "\\par\\smallskip{Standard errors in parentheses. Reference: historical returns, annual rebalancing. $^{*}p<0.1$, $^{**}p<0.05$, $^{***}p<0.01$.}",
               "\\end{table}"), sprintf("output/tab_reg_%s.tex", o))
}

## ---------- 9. Figures ------------------------------------------------
pdf("output/fig_returns.pdf", 9, 10)
par(mfrow = c(5, 2), mar = c(2.5, 3.5, 2, 1))
for (j in 1:d) plot(dates, R[, j], type = "l", main = names_short[j], xlab = "", ylab = "%")
invisible(dev.off())

for (o in OPT) {
  show <- c("Historical", paste("ARMA-GARCH-EVT", FAMILIES))
  M <- sapply(show, function(m) 100 * cumprod(1 + expm1(port(m, o, "daily")$r / 100)))
  cols <- c("black", "#0072B2", "#D55E00", "#009E73", "#E69F00", "#CC79A7")
  pdf(sprintf("output/fig_wealth_%s.pdf", o), 9, 5)
  par(mar = c(3, 4, 1, 1))
  matplot(od, M, type = "l", lty = 1, col = cols, xaxt = "n", xlab = "", ylab = "Wealth (start = 100)", log = "y")
  at <- seq(as.Date(cut(od[1], "year")), od[length(od)], by = "2 years")
  axis.Date(1, at = at, format = "%Y")
  legend("topleft", show, col = cols, lty = 1, bty = "n", cex = 0.8)
  invisible(dev.off())
}

## ---------- 10. Text of the results, built from the numbers -----------
dg <- grid[grid$freq == "daily", ]
val <- function(o, m, k) dg[dg$opt == o & dg$model == m, k]
fc <- MODELS[-1]
count <- function(o, k, better, set = fc) sum(sapply(set, function(m) better(val(o, m, k), val(o, "Historical", k))))
best <- function(o, k, f = which.max) { x <- dg[dg$opt == o, ]; x$model[f(x[[k]])] }
arma <- paste("ARMA-GARCH-EVT", FAMILIES)

lines <- c(
  sprintf("The sample has %d daily returns from %s to %s, and the out-of-sample period has %d days starting %s. Marginals and copulas are re-estimated every %d trading day(s) with %s scenarios. The GARCH optimiser failed to converge in %d of %d fits; those used a constant mean and variance.",
          n, format(dates[1], "%d %B %Y"), format(dates[n], "%d %B %Y"), length(oos), format(od[1], "%d %B %Y"),
          CFG$refit, format(CFG$nsim, big.mark = ","), failures, length(blocks) * d * 2), "",
  sprintf("In the full sample, excess kurtosis ranges from %.1f to %.1f, so every series is far from normal (Table~\\ref{tab:desc}). The %s copula has the lowest AIC (Table~\\ref{tab:copfit}).",
          min(desc[, 4]), max(desc[, 4]), FAMILIES[which.min(aic)]), "")
for (o in OPT) lines <- c(lines,
                          sprintf("\\paragraph{%s portfolios.} With daily rebalancing, %d of the 15 forecasting strategies end with more wealth than the historical benchmark (%d after transaction costs), %d have a lower standard deviation and %d have a higher first percentile, meaning a milder left tail. The highest final wealth belongs to %s (%.0f, against %.0f for the benchmark and %.0f for equal weights). The lowest standard deviation belongs to %s (%.3f\\%%, benchmark %.3f\\%%).",
                                  onames[o], count(o, "Wealth", `>`), count(o, "NetWealth", `>`), count(o, "SD", `<`), count(o, "P1", `>`),
                                  best(o, "Wealth"), max(val(o, dg$model[dg$opt == o], "Wealth")), val(o, "Historical", "Wealth"),
                                  ref_stats[1, "Wealth"], best(o, "SD", which.min), min(dg$SD[dg$opt == o]), val(o, "Historical", "SD")), "")
writeLines(lines, "output/results_text.tex")

verdict <- function(k, total) if (k == total) "is supported" else if (k == 0) "is not supported" else "is only partly supported"
c1 <- count("CET", "Wealth", `>`, arma)
ell <- paste(rep(c("ARMA-GARCH-EVT", "GARCH-EVT", "GARCH-STD"), each = 2), c("Gaussian", "Student-t"))
arc <- as.vector(outer(c("ARMA-GARCH-EVT", "GARCH-EVT", "GARCH-STD"), c("Clayton", "Frank", "Gumbel"), paste))
msd <- function(set) mean(sapply(set, function(m) val("MinCVaR", m, "SD")))
c3 <- count("GMV", "Wealth", `<=`) + count("MinCVaR", "Wealth", `<=`)
c4 <- count("CET", "SD", `<`)
writeLines(c("\\begin{itemize}[leftmargin=1.5em]",
             sprintf("\\item \\textbf{CET with ARMA--GARCH--EVT--copula forecasts beats the historical benchmark in wealth.} This %s: %d of 5 copulas do so before costs.", verdict(c1, 5), c1),
             sprintf("\\item \\textbf{Elliptical copulas reduce Min-CVaR volatility more than Archimedean ones.} This %s: the average daily standard deviation is %.3f\\%% for elliptical and %.3f\\%% for Archimedean copulas.",
                     if (msd(ell) < msd(arc)) "is supported" else "is not supported", msd(ell), msd(arc)),
             sprintf("\\item \\textbf{Forecasting does not add wealth for GMV and Min-CVaR portfolios.} This %s: %d of 30 forecasting strategies fail to beat the benchmark.", verdict(c3, 30), c3),
             sprintf("\\item \\textbf{Forecasting lowers the risk of the CET portfolio.} This %s: %d of 15 strategies have a lower standard deviation than the historical CET portfolio.", verdict(c4, 15), c4),
             "\\end{itemize}"), "output/conclusion_text.tex")

writeLines(capture.output(sessionInfo()), "output/session_info.txt")
cat("Done. Now compile main.tex twice.\n")