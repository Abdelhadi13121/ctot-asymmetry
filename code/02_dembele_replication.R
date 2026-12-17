## Table 6: re-estimation of the asymmetric growth model of Dembele et al. (2026a, Economics Bulletin 46(1))
## Their model (EB 46(1), Table III, within estimator, country-clustered SEs, no time effects):
##   dg_it = a_i + lambda * g_{i,t-1} + b_neg * ctot_neg_it + b_pos * ctot_pos_it + e_it, 1981-2023, 77 commodity-dependent countries
## Their asymmetry claim rests on b_neg significant and b_pos not; they report no test of b_neg = b_pos.
## Their country list is not in the published paper; proxy: the 77 countries with the most volatile xm_gdp fixed-weight changes 1981-2023.
suppressMessages(library(data.table)); set.seed(20261216)  # run from the repository root
p <- fread("data/panel_ctot_weights_1975_2024.csv"); setorder(p, iso3, year)
q <- quantile(p$gdp_growth, c(.01, .99), na.rm = TRUE); p[, g := pmin(pmax(gdp_growth, q[1]), q[2])]
VERS <- c("ctot_xm_gdp_fw", "ctot_xm_gdp_rw", "ctot_xm_fw", "ctot_xm_rw")
for (v in VERS) p[, paste0("s_", v) := 100 * (log(get(v)) - log(shift(get(v)))), by = iso3]
p[, `:=`(gl = shift(g), dg = g - shift(g)), by = iso3]
p <- p[year %between% c(1981, 2023)]
vol <- p[, .(v = sd(s_ctot_xm_gdp_fw, na.rm = TRUE), n = sum(!is.na(s_ctot_xm_gdp_fw) & !is.na(dg))), by = iso3][n >= 20 & !is.na(v)]
DEP77 <- vol[order(-v)][1:77, iso3]
resid_fe <- function(M, fe) { X <- model.matrix(~ 0 + ., data = fe); qrX <- qr(X); qr.resid(qrX, M) }
B <- 999
fit_one <- function(d, v, yfe) {
  s <- d[[paste0("s_", v)]]; sc <- sd(p[[paste0("s_", v)]], na.rm = TRUE)
  d <- d[, .(iso3, year, y = dg, gl, sneg = pmin(s, 0) / sc, spos = pmax(s, 0) / sc)]; d <- na.omit(d)
  fe <- if (yfe) d[, .(c = factor(iso3), t = factor(year))] else d[, .(c = factor(iso3))]
  R <- resid_fe(as.matrix(d[, .(y, gl, sneg, spos)]), fe); y <- R[, 1]; X <- R[, -1]
  ## reparametrise for the difference: y = gl + bpos*s + (bneg-bpos)*sneg, with s = sneg + spos
  Xd <- cbind(gl = X[, "gl"], s = X[, "sneg"] + X[, "spos"], sneg = X[, "sneg"])
  dfc <- function(G, N, K) G / (G - 1) * (N - 1) / (N - K)
  cr <- function(Xm, e, cl, j) { XtXi <- solve(crossprod(Xm)); S <- rowsum(Xm * as.vector(e), cl); V <- XtXi %*% crossprod(S) %*% XtXi * dfc(length(unique(cl)), nrow(Xm), ncol(Xm) + ncol(fe)); sqrt(V[j, j]) }
  est <- function(Xm, j) { b <- solve(crossprod(Xm), crossprod(Xm, y)); e <- y - Xm %*% b; list(b = b[j], e = e, fit = Xm %*% b) }
  ## t-stats and p-values
  tp <- function(Xm, j, cl) { r <- est(Xm, j); se <- cr(Xm, r$e, cl, j); c(b = r$b, p = 2 * pt(-abs(r$b / se), length(unique(cl)) - 1)) }
  ## restricted wild cluster bootstrap by year (Rademacher), H0: coefficient j = 0
  wild <- function(Xm, j) {
    t0 <- { r <- est(Xm, j); r$b / cr(Xm, r$e, d$year, j) }
    X0 <- Xm[, -j, drop = FALSE]; b0 <- solve(crossprod(X0), crossprod(X0, y)); f0 <- X0 %*% b0; e0 <- y - f0
    yrs <- unique(d$year); idx <- match(d$year, yrs)
    tb <- replicate(B, { w <- sample(c(-1, 1), length(yrs), TRUE)[idx]; yb <- f0 + e0 * w
      bb <- solve(crossprod(Xm), crossprod(Xm, yb)); eb <- yb - Xm %*% bb
      XtXi <- solve(crossprod(Xm)); S <- rowsum(Xm * as.vector(eb), d$year); se <- sqrt((XtXi %*% crossprod(S) %*% XtXi)[j, j] * dfc(length(yrs), nrow(Xm), ncol(Xm) + ncol(fe)))
      bb[j] / se })
    mean(abs(tb) >= abs(t0)) }
  out <- list()
  for (k in c("sneg", "spos")) { j <- which(colnames(X) == k)
    out[[k]] <- c(tp(X, j, d$iso3), p_year = unname(tp(X, j, d$year)["p"]), p_wild = wild(X, j)) }
  jd <- which(colnames(Xd) == "sneg")
  out$diff <- c(tp(Xd, jd, d$iso3), p_year = unname(tp(Xd, jd, d$year)["p"]), p_wild = wild(Xd, jd))
  data.table(term = c("fall slope (sneg)", "rise slope (spos)", "difference (fall - rise)"),
             b = sapply(out, `[`, "b"), p_country = sapply(out, `[`, "p"), p_year = sapply(out, `[`, "p_year"), p_wild_year = sapply(out, `[`, "p_wild"),
             N = nrow(d), G = uniqueN(d$iso3), T = uniqueN(d$year)) }
RES <- rbindlist(lapply(c(FALSE, TRUE), function(yfe) rbindlist(lapply(c("dep77", "all"), function(smp) rbindlist(lapply(VERS, function(v) {
  d <- if (smp == "dep77") p[iso3 %in% DEP77] else p
  fit_one(d, v, yfe)[, `:=`(index = v, sample = smp, year_fe = yfe)] }))))))
setcolorder(RES, c("sample", "year_fe", "index", "term"))
fwrite(RES, "output/T12_dembele_asymmetry.csv")
print(RES[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)], nrows = 100)
