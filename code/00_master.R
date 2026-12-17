################################################################################
##  00_master.R -- produces every table and figure of Sections 3-6 (except Table 6)
##
##  Question: is the boom/bust asymmetry in the growth response to commodity
##  terms-of-trade (CToT) changes robust to (i) the construction of the IMF CToT
##  index and (ii) inference with controlled size?
##
##  Conventions (every exhibit):
##   * Data      panel_ctot_weights_1975_2024.csv (193 countries x 1975-2024,
##               balanced calendar). CToT: IMF PCTOT (Gruss & Kebhaj 2019), four
##               published variants: xm / xm_gdp weighting x rolling (H_RW_IX) /
##               fixed (H_FW_IX). xm_gdp already scales price changes by net
##               commodity exports relative to GDP, so it is the exposure-weighted
##               shock; no separate exposure design is used.
##   * Shock     s_it = 100 * dlog CToT_it ; s+ = max(s,0), s- = min(s,0); both
##               divided by ONE scale per index = sd(s) over the full panel.
##               Coefficients are slopes per 1-sd index change. Boom response to
##               +1 sd = b_boom; response to -1 sd = -b_bust.
##   * Outcome   real GDP growth (WDI, %), winsorised at pooled 1st/99th pct;
##               cumulative response C_h = sum_{j=0..h} g_{t+j}, h = 0..5 (pp).
##   * Controls  two lags of ANNUAL growth (g_{t-1}, g_{t-2}); country and year FE.
##               Macro set adds lagged inflation 100*log(1+pi/100) (pi clipped at
##               -99%) and lagged trade openness. Trade openness (WDI
##               NE.TRD.GNFS.ZS) is absent for several large commodity exporters
##               (Nigeria, Jamaica, Liberia, Trinidad & Tobago: all years), so the
##               macro sample is not random; lags-only results are therefore shown
##               on both the full and the macro (common) sample.
##   * Designs   ALL (main): all countries with the index.
##               DEP (ex post): top quartile of full-period volatility of
##               xm_gdp_fw changes; volatile-exporter subsample of Section 4.2.
##   * Estimand  diff_h = b_bust_h - b_boom_h (> 0: busts larger than booms).
##   * Inference BASELINE = restricted wild cluster bootstrap, Rademacher weights
##               drawn per YEAR and shared across countries and horizons, B = 999;
##               pointwise p and joint sup-t p over h = 0..5; 90% CIs by
##               inverting the same restricted test (bisection). Choice based on
##               T4 (size).
##               Reported for comparison only: year, country, two-way CR (HC1) and
##               Driscoll-Kraay (Bartlett, lag 3; estimation T = 46 at h = 2,
##               shocks serially uncorrelated, pooled within-country AR(1) ~ 0).
##   * Size      permutation Monte Carlo (shock years permuted jointly across
##               countries; fresh wild weights per replication), R = 500.
##
##  Outputs: output/*.csv, output/*.png, output/settings_log.txt
################################################################################
t_start <- Sys.time()
suppressMessages({library(data.table); library(sandwich); library(ggplot2)})
setDTthreads(4); options(warn = 1)
OUT   <- Sys.getenv("CTOT_OUT", "output"); dir.create(OUT, showWarnings = FALSE)
SEED  <- 20261213; set.seed(SEED)
B     <- 999          # wild bootstrap draws (main inference)
B_SC  <- 199          # wild draws per specification-curve cell
B_MC  <- 199          # wild draws inside each size-Monte-Carlo replication
R_MC  <- 500          # permutations in the size Monte Carlo
R_EP  <- 200          # permutations in the size check of the episode test (T10c)
WINS  <- 0.01
H     <- 0:5
DK_L  <- 3
VERS  <- c("ctot_xm_gdp_fw","ctot_xm_gdp_rw","ctot_xm_fw","ctot_xm_rw")
LAB   <- c(ctot_xm_gdp_fw="xm_gdp, fixed weights", ctot_xm_gdp_rw="xm_gdp, rolling weights",
           ctot_xm_fw="xm, fixed weights",         ctot_xm_rw="xm, rolling weights")
LOG   <- file(file.path(OUT, "settings_log.txt"), open = "wt")
say   <- function(...) { txt <- sprintf(...); cat(txt, "\n"); cat(txt, "\n", file = LOG) }
NGT   <- list()       # N/G/T per exhibit, written to the log at the end
reg_ngt <- function(name, dt) if (all(c("N","G","Tn") %in% names(dt)))
  NGT[[name]] <<- dt[, .(exhibit = name, N_min = min(N), N_max = max(N), G_min = min(G), G_max = max(G),
                         T_min = min(Tn), T_max = max(Tn))]

## ---------------------------------------------------------------- data -------
p <- fread("data/panel_ctot_weights_1975_2024.csv"); setorder(p, iso3, year)
stopifnot(p[, .N, by = iso3][, all(N == 50)])
## no internal gaps in growth within a country's observed span (needed for levels in T8)
gap <- p[, { ok <- which(!is.na(gdp_growth)); if (length(ok)) any(is.na(gdp_growth[min(ok):max(ok)])) else FALSE }, by = iso3]
stopifnot(!any(gap$V1))

nc <- fread("data/noncommodity_gdp_1970_2023.csv"); setorder(nc, iso3, year)
nc[, flag_l1 := shift(flag_any), by = iso3]                  # growth at t uses the level at t-1
nc <- nc[flag_any == 0 & flag_l1 %in% 0, .(iso3, year, g_nc = g_noncommodity_va)]
p <- merge(p, nc, by = c("iso3","year"), all.x = TRUE); setorder(p, iso3, year)

wz <- function(x, a = WINS) { q <- quantile(x, c(a, 1 - a), na.rm = TRUE); pmin(pmax(x, q[1]), q[2]) }
p[, g     := wz(gdp_growth)]
p[, g_raw := gdp_growth]
p[, g_log := 100 * log1p(gdp_growth / 100)]
p[, g_logw := wz(g_log)]
p[, g_ncw := wz(g_nc)]
p[, infl_l1 := shift(100 * log1p(pmax(cpi_infl, -99) / 100)), by = iso3]
p[trade_open == 0, trade_open := NA_real_]     # WDI reports exactly 0 for Venezuela 1991-2011: source error
p[, open_l1 := shift(trade_open), by = iso3]
for (k in 1:3) p[, paste0("gl", k) := shift(g, k), by = iso3]

## shocks: raw (s_), innovations (i_: country AR(2) residuals, full-sample
## coefficients), orthogonalised (o_: s minus the part predicted by g_{t-1..t-3},
## slopes from a regression with country and year FE; FE means are NOT removed,
## so the sign of o keeps its meaning)
for (v in VERS) p[, paste0("s_", v) := 100 * (log(get(v)) - log(shift(get(v)))), by = iso3]
for (v in VERS) {
  sv <- paste0("s_", v)
  p[, paste0("i_", v) := {
    x <- get(sv); r <- rep(NA_real_, .N)
    ok <- !is.na(x) & !is.na(shift(x)) & !is.na(shift(x, 2))
    if (sum(ok) >= 15) { m <- lm(x ~ shift(x) + shift(x, 2)); r[as.integer(names(resid(m)))] <- resid(m) }
    r }, by = iso3]
  dd <- p[, .(rid = .I, x = get(sv), gl1, gl2, gl3, iso3, year)][complete.cases(x, gl1, gl2, gl3)]
  m  <- lm(x ~ gl1 + gl2 + gl3 + factor(iso3) + factor(year), dd)
  gam <- coef(m)[c("gl1","gl2","gl3")]
  p[, paste0("o_", v) := NA_real_][dd$rid, paste0("o_", v) := dd$x - drop(as.matrix(dd[, .(gl1, gl2, gl3)]) %*% gam)]
}
SC <- sapply(c("s","i","o"), function(k) sapply(VERS, function(v) sd(p[[paste0(k, "_", v)]], na.rm = TRUE)))
## pooled quantiles for shock winsorisation (raw shocks; scale stays SC["s"])
QS <- lapply(VERS, function(v) list(`0.01` = quantile(p[[paste0("s_", v)]], c(.01, .99), na.rm = TRUE),
                                     `0.025` = quantile(p[[paste0("s_", v)]], c(.025, .975), na.rm = TRUE)))
names(QS) <- VERS
## top-1% bust events: country-years whose squared scaled negative part is in the top 1% of all country-years
TOP <- sapply(VERS, function(v) { sn <- pmin(p[[paste0("s_", v)]], 0) / SC[v, "s"]; unname(quantile(sn[!is.na(p$g)]^2, .99, na.rm = TRUE)) })
stopifnot(!anyNA(TOP), identical(names(TOP), VERS))

## legacy ex-post set
vol <- p[, .(v = sd(s_ctot_xm_gdp_fw, na.rm = TRUE)), by = iso3][!is.na(v)]
DEPSET <- vol[v >= quantile(v, .75), iso3]

## leave-one-out world growth, lags 1..5 (country-specific loadings enter the regressions)
p[, `:=`(S_ = sum(g, na.rm = TRUE), n_ = sum(!is.na(g))), by = year]
p[, wg := (S_ - fifelse(is.na(g), 0, g)) / (n_ - !is.na(g))][, c("S_","n_") := NULL]
for (k in 1:5) p[, paste0("wg", k) := shift(wg, k), by = iso3]

build <- function(d, y) {
  d <- copy(d); d[, Y := get(y)]
  for (k in 1:6) d[, paste0("Yl", k) := shift(Y, k), by = iso3]
  d[, C0 := Y]; for (h in 1:5) d[, paste0("C", h) := Reduce(`+`, shift(Y, 0:h, type = "lead")), by = iso3]
  d
}
PG <- build(p, "g"); PRAW <- build(p, "g_raw"); PLOG <- build(p, "g_log"); PLOGW <- build(p, "g_logw"); PNC <- build(p, "g_ncw")

## ------------------------------------------------------- core machinery ------
mk <- function(dd, xv) {
  X <- model.matrix(as.formula(paste("~", paste(c(xv, "factor(iso3)", "factor(year)"), collapse = "+"))), dd)
  q <- qr(X); if (q$rank < ncol(X)) X <- X[, sort(q$pivot[seq_len(q$rank)]), drop = FALSE]
  X
}
fitlc <- function(dd, yv, xv) {
  X <- mk(dd, xv); y <- dd[[yv]]; XtXi <- solve(crossprod(X)); b <- drop(XtXi %*% crossprod(X, y))
  e <- drop(y - X %*% b)
  list(X = X, y = y, b = b, e = e, XtXi = XtXi, n = nrow(X), k = ncol(X), yr = dd$year, cty = dd$iso3, dd = dd)
}
Avec <- function(F, cvec) drop(F$X %*% (F$XtXi %*% cvec))
cvec <- function(F, w) { c0 <- setNames(numeric(F$k), colnames(F$X)); c0[names(w)] <- w; c0 }
v_cl <- function(A, E, cl, n, k) { G <- length(unique(cl)); S <- rowsum(A * E, cl)
  G / (G - 1) * (n - 1) / (n - k) * colSums(S^2) }
v_hc <- function(A, E, n, k) n / (n - k) * colSums((A * E)^2)
v_dk <- function(A, E, yr, L = DK_L) { S <- rowsum(A * E, yr); S <- S[order(as.numeric(rownames(S))), , drop = FALSE]
  v <- colSums(S^2); TT <- nrow(S)
  for (l in 1:L) v <- v + 2 * (1 - l / (L + 1)) * colSums(S[-(1:l), , drop = FALSE] * S[1:(TT - l), , drop = FALSE]); v }
ses <- function(F, A) { E <- as.matrix(F$e)
  c(year = sqrt(v_cl(A, E, F$yr, F$n, F$k)), country = sqrt(v_cl(A, E, F$cty, F$n, F$k)),
    twoway = sqrt(pmax(v_cl(A, E, F$yr, F$n, F$k) + v_cl(A, E, F$cty, F$n, F$k) - v_hc(A, E, F$n, F$k), 0)),
    dk = sqrt(v_dk(A, E, F$yr))) }
pn <- function(t) 2 * pnorm(-abs(t))
resid_mat <- function(F, Yb) Yb - F$X %*% (F$XtXi %*% crossprod(F$X, Yb))

YEARS <- 1975:2024
rad <- function(Bn) matrix(sample(c(-1, 1), length(YEARS) * Bn, TRUE), length(YEARS), Bn, dimnames = list(YEARS, NULL))
W   <- rad(B)
WSC <- rad(B_SC)
## restricted wild bootstrap-t (cluster = year) for H0: c'beta = 0; X0 imposes the restriction
wild_r <- function(F, A, X0, WW = W) {
  q0 <- qr(X0); yh0 <- qr.fitted(q0, F$y); e0 <- qr.resid(q0, F$y)
  Yb <- yh0 + e0 * WW[as.character(F$yr), , drop = FALSE]
  tb <- colSums(A * Yb) / sqrt(v_cl(A, resid_mat(F, Yb), F$yr, F$n, F$k))
  t0 <- sum(A * F$y) / sqrt(v_cl(A, as.matrix(F$e), F$yr, F$n, F$k))
  list(t0 = t0, tb = tb, p = mean(abs(tb) >= abs(t0)))
}
## confidence interval by inverting the restricted wild test (cluster = year).
## H0: c'beta = th, imposed by regressing y - th*reg on X0 (reg has A'reg = 1).
## Bounds found by bisection; s.e. reported as half-width / z.
inv_ci <- function(F, A, X0, reg, lev = .90, WW = W, tol = .01, maxit = 10) {
  stopifnot(abs(sum(A * reg) - 1) < 1e-8)
  q0 <- qr(X0); Wi <- WW[as.character(F$yr), , drop = FALSE]
  est <- sum(A * F$y); se0 <- sqrt(v_cl(A, as.matrix(F$e), F$yr, F$n, F$k)); a <- 1 - lev
  pfun <- function(th) {
    e0 <- qr.resid(q0, F$y - th * reg); Yb <- (F$y - e0) + e0 * Wi
    tb <- (colSums(A * Yb) - th) / sqrt(v_cl(A, resid_mat(F, Yb), F$yr, F$n, F$k))
    mean(abs(tb) >= abs((est - th) / se0))
  }
  bound <- function(dir) {
    inner <- est; step <- 1.5 * se0; outer <- est + dir * step; k <- 0
    while (pfun(outer) >= a && k < 6) { inner <- outer; step <- 2 * step; outer <- est + dir * step; k <- k + 1 }
    for (i in seq_len(maxit)) { if (abs(outer - inner) < tol * se0) break
      mid <- (inner + outer) / 2; if (pfun(mid) >= a) inner <- mid else outer <- mid }
    (inner + outer) / 2
  }
  lo <- bound(-1); hi <- bound(1)
  c(lo = lo, hi = hi, se_boot = (hi - lo) / 2 / qnorm(1 - a / 2))
}

## shock regressors. coefficient map: boom = b_sa ; bust = b_sa + b_sn ; diff = b_sn
add_shocks <- function(d, v, design, kind = "s", swins = 0, drop_top = FALSE) {
  s <- d[[paste0(kind, "_", v)]]
  if (swins > 0) { q <- QS[[v]][[as.character(swins)]]; s <- pmin(pmax(s, q[1]), q[2]) }
  if (drop_top) { snr <- pmin(d[[paste0("s_", v)]], 0) / SC[v, "s"]; d <- d[is.na(snr) | snr^2 < TOP[v]]
                  s <- s[is.na(snr) | snr^2 < TOP[v]] }
  s <- s / SC[v, kind]
  d[, `:=`(sa = s, sn = pmin(s, 0), sp = pmax(s, 0))]
  if (design == "dep") d <- d[iso3 %in% DEPSET]
  d
}

## one LP horizon
lp_one <- function(D, v, design, h, ctrl = c("Yl1","Yl2"), keep = ctrl, kind = "s", swins = 0, drop_top = FALSE,
                   fx = character(0), fx_vars = character(0), boot = TRUE, ci = FALSE, ci_diff_only = FALSE,
                   WW = W, extra_filter = NULL) {
  d <- add_shocks(copy(D), v, design, kind, swins, drop_top)
  if (!is.null(extra_filter)) { d[, h_ := h]; keep_rows <- d[, eval(extra_filter)]; d <- d[keep_rows] }
  yv <- paste0("C", h)
  need <- unique(c("iso3","year", yv, "sa","sn","sp", keep, ctrl, fx_vars))
  dd <- na.omit(d[, ..need])
  F  <- fitlc(dd, yv, c("sa","sn", ctrl, fx))
  Ab <- Avec(F, cvec(F, c(sa = 1))); An <- Avec(F, cvec(F, c(sa = 1, sn = 1))); Ad <- Avec(F, cvec(F, c(sn = 1)))
  est <- c(boom = sum(Ab * F$y), bust = sum(An * F$y), diff = sum(Ad * F$y))
  S <- rbind(boom = ses(F, Ab), bust = ses(F, An), diff = ses(F, Ad))
  out <- data.table(version = v, design = design, h = h,
    b_boom = est["boom"], b_bust = est["bust"], diff = est["diff"],
    se_diff_year = S["diff","year"], p_diff_year = pn(est["diff"] / S["diff","year"]),
    p_diff_country = pn(est["diff"] / S["diff","country"]), p_diff_twoway = pn(est["diff"] / S["diff","twoway"]),
    p_diff_dk = pn(est["diff"] / S["diff","dk"]), p_boom_year = pn(est["boom"] / S["boom","year"]),
    p_bust_year = pn(est["bust"] / S["bust","year"]),
    G = uniqueN(dd$iso3), Tn = uniqueN(dd$year), N = nrow(dd))
  wb <- NULL
  if (boot) {
    X <- F$X
    wd  <- wild_r(F, Ad, X[, colnames(X) != "sn", drop = FALSE], WW)
    wbm <- wild_r(F, Ab, X[, colnames(X) != "sa", drop = FALSE], WW)
    wbs <- wild_r(F, An, cbind(sp = dd$sp, X[, !colnames(X) %in% c("sa","sn"), drop = FALSE]), WW)
    out[, `:=`(p_diff = wd$p, p_boom = wbm$p, p_bust = wbs$p)]
    wb <- wd
  }
  if (ci) {
    X <- F$X
    X0d <- X[, colnames(X) != "sn", drop = FALSE]; X0b <- X[, colnames(X) != "sa", drop = FALSE]
    X0n <- cbind(sp = dd$sp, X[, !colnames(X) %in% c("sa","sn"), drop = FALSE])
    cd_ <- inv_ci(F, Ad, X0d, dd$sn, WW = WW)
    out[, `:=`(diff_lo = cd_["lo"], diff_hi = cd_["hi"], se_diff_boot = cd_["se_boot"])]
    if (!ci_diff_only) { cb_ <- inv_ci(F, Ab, X0b, dd$sa, WW = WW); cn_ <- inv_ci(F, An, X0n, dd$sn, WW = WW)
      out[, `:=`(boom_lo = cb_["lo"], boom_hi = cb_["hi"], bust_lo = cn_["lo"], bust_hi = cn_["hi"])] }
  }
  list(row = out, wb = wb, F = F)
}
lp_path <- function(D, v, design, ...) {
  L <- lapply(H, function(h) lp_one(D, v, design, h, ...))
  r <- rbindlist(lapply(L, `[[`, "row"))
  if (!is.null(L[[1]]$wb)) { t0 <- sapply(L, function(x) x$wb$t0); tb <- sapply(L, function(x) x$wb$tb)
    r[, p_joint := mean(apply(abs(tb), 1, max) >= max(abs(t0)))] }
  r
}

## ----------------------------------------- check fast SEs against sandwich --
local({
  d <- add_shocks(copy(PG), "ctot_xm_gdp_fw", "all"); dd <- na.omit(d[, .(iso3, year, C2, sa, sn, sp, Yl1, Yl2)])
  m <- lm(C2 ~ sa + sn + Yl1 + Yl2 + factor(iso3) + factor(year), dd); F <- fitlc(dd, "C2", c("sa","sn","Yl1","Yl2"))
  S <- ses(F, Avec(F, cvec(F, c(sn = 1)))); cl <- as.data.frame(dd[, .(iso3, year)])
  ref <- c(year = sqrt(vcovCL(m, cluster = dd$year, type = "HC1")["sn","sn"]),
           country = sqrt(vcovCL(m, cluster = dd$iso3, type = "HC1")["sn","sn"]),
           twoway = sqrt(vcovCL(m, cluster = cl, type = "HC1")["sn","sn"]),
           dk = sqrt(vcovPL(m, cluster = cl, lag = DK_L, adjust = FALSE)["sn","sn"]))
  say("SE check (fast vs sandwich), diff at h=2, xm_gdp_fw, ALL:")
  for (nm in names(ref)) say("  %-8s fast %.5f  sandwich %.5f", nm, S[nm], ref[nm])
  stopifnot(max(abs(S - ref) / ref) < 1e-6)
})
say("Run started %s | seed %d | B=%d | B_SC=%d | B_MC=%d | R_MC=%d | winsor %.3f | DK lag %d",
    format(t_start), SEED, B, B_SC, B_MC, R_MC, WINS, DK_L)
say("Shock scale sd(100*dlog CToT), full panel: %s", paste(sprintf("%s=%.3f", sub("ctot_","",VERS), SC[, "s"]), collapse = "  "))
say("Innovation scale: %s | orthogonalised scale: %s", paste(sprintf("%.3f", SC[, "i"]), collapse = " "), paste(sprintf("%.3f", SC[, "o"]), collapse = " "))
say("Legacy DEP set: %d countries | within-country AR(1) of shocks: %s", length(DEPSET),
    paste(sapply(VERS, function(v) sprintf("%s=%.3f", sub("ctot_","",v),
      { d <- p[, .(x = get(paste0("s_", v)), xl = shift(get(paste0("s_", v)))), by = iso3][complete.cases(x, xl)]
        d[, `:=`(x = x - mean(x), xl = xl - mean(xl)), by = iso3]; coef(lm(x ~ xl - 1, d)) })), collapse = " "))

## ===================================== T1 data, index comparison, tails =====
T1 <- rbindlist(lapply(VERS, function(v) {
  s <- p[[paste0("s_", v)]]; ok <- !is.na(s) & !is.na(p$g)
  data.table(index = LAB[v], countries = uniqueN(p$iso3[ok]), first = min(p$year[ok]), last = max(p$year[ok]),
             obs = sum(ok), sd_shock = SC[v, "s"], share_positive = mean(s[ok] > 0),
             p5 = quantile(s[ok], .05), p95 = quantile(s[ok], .95))
}))
cmp <- rbindlist(lapply(c("xm_gdp","xm"), function(ix) {
  a <- p[[paste0("s_ctot_", ix, "_fw")]]; b <- p[[paste0("s_ctot_", ix, "_rw")]]; ok <- !is.na(a) & !is.na(b)
  big_a <- a[ok] < -sd(a[ok]); big_b <- b[ok] < -sd(b[ok])
  data.table(index = ix, corr_fw_rw = cor(a[ok], b[ok]), same_sign = mean(sign(a[ok]) == sign(b[ok])),
             large_busts_fw = sum(big_a), large_busts_rw = sum(big_b), large_busts_both = sum(big_a & big_b))
}))
tails <- rbindlist(lapply(VERS, function(v) {
  s <- p[!is.na(get(paste0("s_", v))) & !is.na(g), get(paste0("s_", v))] / SC[v, "s"]
  sn2 <- pmin(s, 0)^2; sp2 <- pmax(s, 0)^2; top <- function(x, q) sum(sort(x, TRUE)[seq_len(ceiling(q * length(x)))]) / sum(x)
  data.table(index = LAB[v], kurtosis = mean((s - mean(s))^4) / var(s)^2, max_abs_sd = max(abs(s)),
             bust_share_top1 = top(sn2, .01), bust_share_top5 = top(sn2, .05),
             boom_share_top1 = top(sp2, .01), boom_share_top5 = top(sp2, .05), n_top1 = ceiling(.01 * length(s)))
}))
fwrite(T1, file.path(OUT, "T1_data_summary.csv")); fwrite(cmp, file.path(OUT, "T1b_fixed_vs_rolling.csv"))
fwrite(tails, file.path(OUT, "T1c_shock_tails.csv"))
say("T1 written. Bust-side variation in top 1%% of country-years: %s", paste(sprintf("%.2f", tails$bust_share_top1), collapse = " "))

## ====================================== T2 baseline (ALL main, DEP legacy) ===
base <- rbindlist(lapply(c("all","dep"), function(des) rbindlist(lapply(VERS, function(v)
  lp_path(PG, v, des, ci = TRUE)))))
fwrite(base, file.path(OUT, "T2_baseline.csv")); reg_ngt("T2", base)
say("T2: ALL wild p<.05 at %d of 24 horizon cells; joint p (ALL) = %s | legacy DEP xm_gdp_rw joint p = %.3f",
    base[design == "all", sum(p_diff < .05)],
    paste(base[design == "all", sprintf("%.3f", p_joint[1]), by = version]$V1, collapse = ", "),
    base[design == "dep" & version == "ctot_xm_gdp_rw", p_joint[1]])

## residual cross-sectional dependence: CD without year FE; with year FE vs simulated iid null
cd_stat <- function(e, cty, yr) {
  w <- dcast(data.table(iso3 = cty, year = yr, e = e), year ~ iso3, value.var = "e"); M <- as.matrix(w[, -1])
  N <- ncol(M); s <- 0; cnt <- 0
  for (i in 1:(N - 1)) for (j in (i + 1):N) { ok <- !is.na(M[, i]) & !is.na(M[, j])
    if (sum(ok) >= 10) { s <- s + sqrt(sum(ok)) * cor(M[ok, i], M[ok, j]); cnt <- cnt + 1 } }
  N2 <- (1 + sqrt(1 + 8 * cnt)) / 2; sqrt(2 / (N2 * (N2 - 1))) * s
}
CD <- rbindlist(lapply(c(0, 3), function(h) {
  F <- lp_one(PG, "ctot_xm_gdp_fw", "all", h, boot = FALSE)$F; dd <- F$dd; yv <- paste0("C", h)
  Xn <- model.matrix(as.formula(paste("~ sa + sn + Yl1 + Yl2 + factor(iso3)")), dd)   # no year FE
  e_noy <- drop(dd[[yv]] - Xn %*% qr.coef(qr(Xn), dd[[yv]]))
  FE <- model.matrix(~ factor(iso3) + factor(year), dd); qf <- qr(FE)
  sim <- replicate(20, cd_stat(qr.resid(qf, rnorm(nrow(dd))), dd$iso3, dd$year))
  data.table(h = h, CD_without_yearFE = cd_stat(e_noy, dd$iso3, dd$year), CD_with_yearFE = cd_stat(F$e, dd$iso3, dd$year),
             CD_null_mean_iid_after_FE = mean(sim), CD_null_sd = sd(sim))
}))
fwrite(CD, file.path(OUT, "T2b_residual_CD.csv"))
say("CD without year FE: %s | with year FE: %s | iid null after FE: %s", paste(round(CD$CD_without_yearFE, 1), collapse = ", "),
    paste(round(CD$CD_with_yearFE, 2), collapse = ", "), paste(round(CD$CD_null_mean_iid_after_FE, 2), collapse = ", "))

## ==================================== T3 specification curve (wild p) =======
BENCH <- base[design == "dep" & version == "ctot_xm_gdp_rw", .(h, bench = diff)]   # legacy diff by horizon
grid <- CJ(version = VERS, design = c("all","dep"), wins = c(0, .01), swins = c(0, .01, .025),
           spec = c("lags_full","lags_common","macro_common"), period = c("1975-2024","1990-2024"), h = H)
cache <- list()
sc <- rbindlist(lapply(seq_len(nrow(grid)), function(i) {
  G <- grid[i]; key <- as.character(G$wins)
  if (is.null(cache[[key]])) { d <- copy(p); d[, gw := if (G$wins > 0) wz(gdp_growth, G$wins) else gdp_growth]
    cache[[key]] <<- build(d, "gw") }
  D <- cache[[key]]; if (G$period == "1990-2024") D <- D[year >= 1990]
  ctrl <- if (G$spec == "macro_common") c("Yl1","Yl2","infl_l1","open_l1") else c("Yl1","Yl2")
  keep <- if (G$spec == "lags_full") c("Yl1","Yl2") else c("Yl1","Yl2","infl_l1","open_l1")
  r <- lp_one(D, G$version, G$design, G$h, ctrl = ctrl, keep = keep, swins = G$swins, boot = TRUE, ci = TRUE,
              ci_diff_only = TRUE, WW = WSC)$row
  cbind(G[, .(wins, swins, spec, period)], r)
}))
sc <- merge(sc, BENCH, by = "h"); setorder(sc, version, design, wins, swins, spec, period, h)
sc[, `:=`(ci_excl_zero = diff_lo > 0 | diff_hi < 0, ci_excl_bench = diff_hi < bench | diff_lo > bench)]
fwrite(sc, file.path(OUT, "T3_specification_curve.csv")); reg_ngt("T3", sc)
say("T3: %d specifications (B=%d each) | wild p<.05: bust>boom %d, boom>bust %d | 90%% CI excludes legacy diff (same h): %.1f%% of all, %.1f%% of ALL design",
    nrow(sc), B_SC, sc[, sum(p_diff < .05 & diff > 0)], sc[, sum(p_diff < .05 & diff < 0)],
    100 * sc[, mean(ci_excl_bench)], 100 * sc[design == "all", mean(ci_excl_bench)])
say("T3: share of ALL-design 90%% CIs excluding the legacy diff, by h: %s | CI excludes zero but wild p >= .05: %d cells",
    paste(sc[design == "all", sprintf("h%d %.1f%%", h[1], 100 * mean(ci_excl_bench)), by = h]$V1, collapse = ", "),
    sc[, sum(ci_excl_zero & p_diff >= .05)])

## =============================================== T4 size Monte Carlo ========
## permuted shock years (same permutation for all countries); fresh wild weights each replication
IDX <- matrix(seq_len(nrow(PG)), 50)                       # rows of PG: 50 years x countries
mc_rep <- function(r) {
  perm <- c(1L, 1L + sample(49L))                           # keep 1975 (no shock) in place
  WR <- rad(B_MC)
  rbindlist(lapply(list(c("ctot_xm_gdp_fw","all"), c("ctot_xm_fw","all"), c("ctot_xm_gdp_rw","dep")), function(cf) {
    v <- cf[1]; des <- cf[2]; d <- copy(PG); sv <- paste0("s_", v)
    d[, (sv) := PG[[sv]][as.vector(IDX[perm, ])]]
    L <- lapply(H, function(h) {
      x <- lp_one(d, v, des, h, boot = FALSE)
      F <- x$F; A <- Avec(F, cvec(F, c(sn = 1)))
      wr <- wild_r(F, A, F$X[, colnames(F$X) != "sn", drop = FALSE], WR)
      list(row = x$row[, .(version, design, h, p_year = p_diff_year, p_country = p_diff_country,
                           p_twoway = p_diff_twoway, p_dk = p_diff_dk, p_wild = wr$p)], t0 = wr$t0, tb = wr$tb) })
    rr <- rbindlist(lapply(L, `[[`, "row")); tb <- sapply(L, `[[`, "tb"); t0 <- sapply(L, `[[`, "t0")
    rr[, `:=`(rep = r, p_joint_wild = mean(apply(abs(tb), 1, max) >= max(abs(t0))))]
  }))
}
MC_CACHE <- file.path(OUT, sprintf("T4_cache_v3_R%d_B%d_seed%d.rds", R_MC, B_MC, SEED))   # keyed on settings
if (file.exists(MC_CACHE)) { mc <- readRDS(MC_CACHE); say("T4: read from cache %s", basename(MC_CACHE))
} else { mc <- rbindlist(lapply(seq_len(R_MC), mc_rep)); saveRDS(mc, MC_CACHE); say("T4: computed (no cache)") }
size <- melt(mc[, .(version, design, h, rep, p_year, p_country, p_twoway, p_dk, p_wild)],
             id.vars = c("version","design","h","rep"), variable.name = "method", value.name = "p")[,
  .(reject_5 = mean(p < .05), reject_10 = mean(p < .10), R = .N), by = .(version, design, h, method)]
sj <- mc[h == 0, .(method = "p_joint_wild", h = NA_integer_, reject_5 = mean(p_joint_wild < .05),
                   reject_10 = mean(p_joint_wild < .10), R = .N), by = .(version, design)]
size <- rbind(size, sj, use.names = TRUE)[, mc_se_5 := sqrt(.05 * .95 / R)]
fwrite(size, file.path(OUT, "T4_size_montecarlo.csv")); fwrite(mc, file.path(OUT, "T4_size_montecarlo_draws.csv"))
say("T4 size (R=%d): wild by year at 5%%, ALL xm_gdp_fw h=0..5: %s | ALL xm_fw: %s | DEP xm_gdp_rw: %s | joint: %s", R_MC,
    paste(size[version == "ctot_xm_gdp_fw" & method == "p_wild", sprintf("%.3f", reject_5)], collapse = " "),
    paste(size[version == "ctot_xm_fw" & method == "p_wild", sprintf("%.3f", reject_5)], collapse = " "),
    paste(size[design == "dep" & method == "p_wild", sprintf("%.3f", reject_5)], collapse = " "),
    paste(size[method == "p_joint_wild", sprintf("%s %s %.3f", sub("ctot_","",version), design, reject_5)], collapse = ", "))

## ================================= T5 power and equivalence, by horizon =====
pw <- merge(base[, .(version, design, h, diff, diff_lo, diff_hi, se_boot = se_diff_boot, b_boom)], BENCH, by = "h")
pw[, `:=`(MDE80 = 2.80 * se_boot, bench_half_boom = 0.5 * abs(b_boom))]
pw[, `:=`(detect_legacy = MDE80 <= abs(bench), equiv_legacy = diff_lo > -abs(bench) & diff_hi < abs(bench),
          detect_halfboom = MDE80 <= bench_half_boom, equiv_halfboom = diff_lo > -bench_half_boom & diff_hi < bench_half_boom)]
setorder(pw, design, version, h); fwrite(pw, file.path(OUT, "T5_power_equivalence.csv"))
## design analysis (Gelman & Carlin 2014) for the legacy cell and the main cell
retro <- function(A, s, n = 1e5) { z <- qnorm(.975); ph <- 1 - pnorm(z - A / s); pl <- pnorm(-z - A / s)
  est <- A + s * rnorm(n); sig <- abs(est) > z * s
  c(power = ph + pl, type_S = pl / (ph + pl), exaggeration = mean(abs(est[sig])) / A) }
cells <- rbind(base[design == "dep" & version == "ctot_xm_gdp_rw" & h %in% 2:3, .(cell = "legacy DEP xm_gdp rolling", h, se = se_diff_boot, est = diff)],
               base[design == "all" & version == "ctot_xm_gdp_fw" & h %in% 2:3, .(cell = "main ALL xm_gdp fixed", h, se = se_diff_boot, est = diff)])
set.seed(SEED + 5)
RD <- rbindlist(lapply(seq_len(nrow(cells)), function(i) rbindlist(lapply(c(0.25, 0.5, 1.0), function(A) {
  r <- retro(A, cells$se[i]); data.table(cells[i], true_diff = A, power = r["power"], type_S = r["type_S"], exaggeration = r["exaggeration"]) }))))
fwrite(RD, file.path(OUT, "T5b_design_analysis.csv"))
say("T5 power: MDE80 (ALL) by h: %s | legacy diff by h: %s", paste(pw[design == "all", sprintf("%.2f", median(MDE80)), by = h]$V1, collapse = " "),
    paste(sprintf("%.2f", BENCH$bench), collapse = " "))

## ===================================== T6a placebos (pre-shock growth) ======
## outcome at t-k on shocks at t; controls dated before t-k only
plac <- function(D, v, k, kind = "s", swins = 0, drop_top = FALSE, het_world = FALSE, rich = FALSE, label = "lags") {
  d <- add_shocks(copy(D), v, "all", kind, swins, drop_top = FALSE)   # build every lag on the full panel first
  d[, `:=`(ypre = shift(Y, k), c1 = shift(Y, k + 1), c2 = shift(Y, k + 2), c3 = shift(Y, k + 3), c4 = shift(Y, k + 4),
           w1 = shift(wg, k + 1), w2 = shift(wg, k + 2), w3 = shift(wg, k + 3),
           sal = shift(sa, k + 1), snl = shift(sn, k + 1)), by = iso3]
  if (drop_top) { snr <- pmin(d[[paste0("s_", v)]], 0) / SC[v, "s"]; d <- d[is.na(snr) | snr^2 < TOP[v]] }   # then drop
  ctrl <- c("c1","c2", if (rich) c("c3","c4","sal","snl"))
  fx <- if (het_world) paste0("factor(iso3):", c("w1","w2","w3")) else character(0)
  need <- unique(c("iso3","year","ypre","sa","sn","sp", ctrl, if (het_world) c("w1","w2","w3"))); dd <- na.omit(d[, ..need])
  F <- fitlc(dd, "ypre", c("sa","sn", ctrl, fx))
  Ab <- Avec(F, cvec(F, c(sa = 1))); An <- Avec(F, cvec(F, c(sa = 1, sn = 1)))
  X0n <- cbind(sp = dd$sp, F$X[, !colnames(F$X) %in% c("sa","sn"), drop = FALSE])
  Ad <- Avec(F, cvec(F, c(sn = 1))); X0d <- F$X[, colnames(F$X) != "sn", drop = FALSE]; X0b <- F$X[, colnames(F$X) != "sa", drop = FALSE]
  ci <- if (label == "lags") c(inv_ci(F, Ab, X0b, dd$sa)[1:2], inv_ci(F, An, X0n, dd$sn)[1:2]) else rep(NA_real_, 4)
  data.table(version = v, lead = paste0("t-", k), variant = label,
             b_boom = sum(Ab * F$y), p_boom = wild_r(F, Ab, X0b)$p,
             b_bust = sum(An * F$y), p_bust = wild_r(F, An, X0n)$p,
             diff = sum(Ad * F$y), p_diff = wild_r(F, Ad, X0d)$p,
             boom_lo = ci[1], boom_hi = ci[2], bust_lo = ci[3], bust_hi = ci[4],
             p_boom_year = pn(sum(Ab * F$y) / ses(F, Ab)["year"]), p_bust_year = pn(sum(An * F$y) / ses(F, An)["year"]),
             N = nrow(dd), G = uniqueN(dd$iso3), Tn = uniqueN(dd$year))
}
PL <- rbindlist(c(
  lapply(VERS, function(v) rbindlist(lapply(1:3, function(k) plac(PG, v, k)))),
  lapply(VERS, function(v) plac(PG, v, 2, het_world = TRUE, label = "country loadings on world growth t-3..t-5")),
  lapply(VERS, function(v) plac(PG, v, 2, rich = TRUE, label = "rich dynamics")),
  lapply(VERS, function(v) plac(PG, v, 2, kind = "i", label = "innovation shock")),
  lapply(VERS, function(v) plac(PG, v, 2, kind = "o", label = "orthogonalised to past growth")),
  lapply(VERS, function(v) plac(PG, v, 2, swins = .01, label = "shocks winsorised 1/99")),
  lapply(VERS, function(v) plac(PG, v, 2, drop_top = TRUE, label = "top-1% busts dropped"))))
PL[, outcome := "GDP"]
PLn <- rbindlist(lapply(VERS, function(v) rbindlist(lapply(1:2, function(k) plac(PNC, v, k)))))[, outcome := "non-commodity VA"]
PLall <- rbind(PL, PLn); fwrite(PLall, file.path(OUT, "T6a_placebos.csv")); reg_ngt("T6a", PLall)
say("T6a placebos (wild): t-2 bust p by index = %s | rejections at 5%%: %d of %d tests",
    paste(PL[variant == "lags" & lead == "t-2", sprintf("%.3f", p_bust)], collapse = " "),
    PLall[, sum(p_boom < .05) + sum(p_bust < .05)], 2 * nrow(PLall))

## ===================================== T6b asymmetry under alternatives =====
win <- function(a, b) bquote(!(year <= .(b) & year + h_ >= .(a)))   # drop windows [t, t+h] overlapping [a, b]
HW  <- list(fx = paste0("factor(iso3):", c("wg1","wg2","wg3")), fx_vars = c("wg1","wg2","wg3"))
variants <- list(
  baseline             = list(D = PG, args = list()),
  baseline_from1978    = list(D = PG, args = list(extra_filter = quote(year >= 1978))),
  baseline_gl_sample   = list(D = PG, args = list(extra_filter = quote(!is.na(gl1) & !is.na(gl2) & !is.na(gl3)))),
  world_growth_loadings= list(D = PG, args = c(HW, list(extra_filter = quote(year >= 1978)))),
  innovation           = list(D = PG, args = list(kind = "i")),
  orthogonalised       = list(D = PG, args = list(kind = "o")),
  rich_dynamics        = list(D = PG, args = list(ctrl = c("Yl1","Yl2","Yl3","Yl4","sal1","snl1","sal2","snl2","sal3","snl3"))),
  no_lag_dep           = list(D = PG, args = list(ctrl = character(0), keep = c("Yl1","Yl2"))),
  ex_gfc_window        = list(D = PG, args = list(extra_filter = win(2008, 2009))),
  ex_2014_16_window    = list(D = PG, args = list(extra_filter = win(2014, 2016))),
  ex_covid_window      = list(D = PG, args = list(extra_filter = win(2020, 2021))),
  post_1990            = list(D = PG[year >= 1990], args = list()),
  raw_growth           = list(D = PRAW, args = list()),
  cum_log_gdp_raw      = list(D = PLOG, args = list()),
  cum_log_gdp_wins     = list(D = PLOGW, args = list()),
  shocks_wins_1        = list(D = PG, args = list(swins = .01)),
  shocks_wins_2.5      = list(D = PG, args = list(swins = .025)),
  top1_busts_dropped   = list(D = PG, args = list(drop_top = TRUE)))
## lagged signed shocks for rich dynamics (built per index inside the loop)
ALT <- rbindlist(lapply(names(variants), function(nm) rbindlist(lapply(VERS, function(v) {
  V <- variants[[nm]]; D <- V$D
  if (nm == "rich_dynamics") { D <- add_shocks(copy(PG), v, "all")
    for (k in 1:3) D[, paste0("sal", k) := shift(sa, k), by = iso3][, paste0("snl", k) := shift(sn, k), by = iso3]
    D[, (paste0("s_", v)) := PG[[paste0("s_", v)]]] }
  r <- do.call(lp_path, c(list(D = D, v = v, design = "all"), V$args), quote = TRUE)
  r[, .(variant = nm, version, h, diff, p_diff, p_joint, b_boom, p_boom, b_bust, p_bust, N, G, Tn)]
}))))
fwrite(ALT, file.path(OUT, "T6b_asymmetry_alternatives.csv")); reg_ngt("T6b", ALT)
say("T6b: %d cells; wild p<.05: %d (bust>boom %d, boom>bust %d); joint p<.05 in %d of %d paths (B=%d)", nrow(ALT),
    ALT[, sum(p_diff < .05)], ALT[, sum(p_diff < .05 & diff > 0)], ALT[, sum(p_diff < .05 & diff < 0)],
    ALT[, .(pj = p_joint[1]), by = .(variant, version)][, sum(pj < .05)], ALT[, uniqueN(paste(variant, version))], B)

ES <- rbind(PL[variant == "lags", .(version, t = -as.integer(sub("t-", "", lead)), b_boom, p_boom, b_bust, p_bust, boom_lo, boom_hi, bust_lo, bust_hi)],
            base[design == "all", .(version, t = h, b_boom, p_boom, b_bust, p_bust, boom_lo, boom_hi, bust_lo, bust_hi)])
fwrite(ES, file.path(OUT, "T6c_event_path.csv"))

## =========================================== T7 non-commodity outcome =======
NCt <- rbindlist(lapply(c("all","dep"), function(des) rbindlist(lapply(VERS, function(v) lp_path(PNC, v, des)))))
fwrite(NCt, file.path(OUT, "T7_noncommodity.csv")); reg_ngt("T7", NCt)
say("T7 non-commodity (wild): bust significant %d of %d, boom %d, difference %d; joint p<.05 in %d of 8 paths",
    NCt[, sum(p_bust < .05 & b_bust > 0)], nrow(NCt), NCt[, sum(p_boom < .05 & b_boom > 0)], NCt[, sum(p_diff < .05)],
    NCt[, .(pj = p_joint[1]), by = .(version, design)][, sum(pj < .05)])

## ========================== T8 replication: Dembele et al. (2026) LP-DiD ====
## event: first year t with mean(I_t..I_{t+4}) / mean(I_{t-5}..I_{t-1}) - 1 <= -10%
## (forward-looking definition, as in the original). Outcome: 100*(log Y_{t+h} - log Y_{t-1}).
q <- copy(p)
q[, ly  := cumsum(fifelse(is.na(g), 0, log1p(g / 100))), by = iso3][is.na(g), ly := NA]                          # winsorised growth (main)
q[, lyr := cumsum(fifelse(is.na(gdp_growth), 0, log1p(gdp_growth / 100))), by = iso3][is.na(gdp_growth), lyr := NA]  # raw growth
ev_flags <- function(v, thr = -0.10, D = q) { d <- copy(D)[, I := get(v)]
  d[, pre := frollmean(shift(I, 1), 5), by = iso3][, post := shift(frollmean(I, 5), 4, type = "lead"), by = iso3]
  d[, flag := as.integer(if (thr < 0) (post / pre - 1) <= thr else (post / pre - 1) >= thr)][, event := as.integer(flag == 1 & shift(flag, 1, fill = 0) == 0), by = iso3]
  for (k in 1:5) d[, paste0("f_l", k) := shift(flag, k), by = iso3]
  d[, recent := pmax(f_l1, f_l2, f_l3, f_l4, f_l5, na.rm = TRUE)]; d }
## persistent declines (thr = -10%, the original rule) and, for comparison, persistent rises (thr = +10%)
REP <- rbindlist(lapply(c(-0.10, 0.10), function(thr) rbindlist(lapply(c("ly", "lyr"), function(yv) rbindlist(lapply(VERS, function(v) { d <- ev_flags(v, thr)
  rbindlist(lapply(-3:9, function(h) {
    d[, yh := shift(get(yv), h, type = "lead") - shift(get(yv), 1), by = iso3]          # built on the full panel
    d[, fut := if (h > 0) Reduce(pmax, shift(flag, 0:h, type = "lead")) else flag, by = iso3]
    s <- d[year >= 1983 & year <= 2023 & !is.na(yh) & !is.na(flag) & ((event == 1 & recent %in% 0) | (fut %in% 0 & recent %in% 0))]
    m <- lm(yh ~ event + factor(year), s); V <- vcovCL(m, cluster = s$iso3, type = "HC1")
    ## restricted wild cluster bootstrap by year (same weights W as the baseline), H0: event = 0
    pw <- NA_real_
    if (sum(s$event) > 0 && h != -1) {
      X <- model.matrix(~ event + factor(year), s); F <- list(X = X, y = s$yh, XtXi = solve(crossprod(X)), n = nrow(X), k = ncol(X), yr = s$year)
      F$e <- drop(F$y - X %*% (F$XtXi %*% crossprod(X, F$y)))
      pw <- wild_r(F, Avec(F, cvec(F, c(event = 1))), X[, colnames(X) != "event", drop = FALSE])$p }
    data.table(version = v, h = h, G = uniqueN(s$iso3), Tn = uniqueN(s$year), b = 100 * coef(m)["event"], se = 100 * sqrt(V["event","event"]),
               p = pn(coef(m)["event"] / sqrt(V["event","event"])), p_wild_year = pw, events = sum(s$event), N = nrow(s),
               growth = fifelse(yv == "ly", "winsorised", "raw"), episode = fifelse(thr < 0, "decline", "rise")) })) }))))))
evo <- rbindlist(lapply(c(-0.10, 0.10), function(thr) rbindlist(lapply(c("xm","xm_gdp"), function(ix) {
  a <- ev_flags(paste0("ctot_", ix, "_fw"), thr)[event == 1 & year %between% c(1983, 2023), paste(iso3, year)]
  b <- ev_flags(paste0("ctot_", ix, "_rw"), thr)[event == 1 & year %between% c(1983, 2023), paste(iso3, year)]
  data.table(episode = fifelse(thr < 0, "decline", "rise"), index = ix, events_fixed = length(a), events_rolling = length(b),
             common = length(intersect(a, b))) }))))
fwrite(REP, file.path(OUT, "T8_dembele_replication.csv")); fwrite(evo, file.path(OUT, "T8b_event_overlap.csv")); reg_ngt("T8", REP)
say("T8 written. Event overlap: %s", paste(sprintf("%s %s fixed=%d rolling=%d common=%d", evo$episode, evo$index, evo$events_fixed,
    evo$events_rolling, evo$common), collapse = " | "))

## ============== T10 persistent episodes: declines vs rises in one regression ==
## Episodes follow the T8 rule (5-year means, threshold thr), for falls (-thr) and rises (+thr).
## Stacked LP-DiD: treated falls, treated rises and clean controls (no flagged year of either sign in t-5..t+h),
## year effects; outcome 100*(ln Y_{t+h} - ln Y_{t-1}) from winsorised growth. Asymmetry A_h = -(b_fall + b_rise):
## A_h > 0 means GDP falls more after a fall than it rises after a rise. Restricted wild bootstrap by year.
q[, lg := 100 * log1p(g / 100)][, lnc := 100 * log1p(g_ncw / 100)]
## cumulative change from t-1 to t+h; shift() returns a vector, not a list, when given one lag, so sum explicitly
yh_of <- function(x, h) { sm <- function(l) if (is.list(l)) Reduce(`+`, l) else l
  if (h >= 0) sm(shift(x, 0:h, type = "lead")) else if (h == -1) 0 * x else -sm(shift(x, 1:(-h - 1))) }
ep_flags <- function(v, thr, D = q) {
  dn <- ev_flags(v, -thr, D)[, .(iso3, year, fd = flag, ed = event, rd = recent)]
  up <- ev_flags(v,  thr, D)[, .(iso3, year, fu = flag, eu = event, ru = recent)]
  merge(merge(D[, .(iso3, year, lg, lnc)], dn, by = c("iso3","year")), up, by = c("iso3","year")) }
ep_fit <- function(E, yv, h, mode = "separate", y0 = 1983, y1 = 2023, drop_iso = character(0), WW = W, ci = "none", tests = c("asym","fall","rise")) {
  d <- copy(E); setorder(d, iso3, year)
  d[, yh := yh_of(get(yv), h), by = iso3]
  for (k in 0:max(h, 0)) d[, paste0("Fd", k) := shift(fd, k, type = "lead"), by = iso3][, paste0("Fu", k) := shift(fu, k, type = "lead"), by = iso3]
  d[, futd := do.call(pmax, .SD), .SDcols = paste0("Fd", 0:max(h, 0))][, futu := do.call(pmax, .SD), .SDcols = paste0("Fu", 0:max(h, 0))]
  d <- d[year >= y0 & year <= y1 & !is.na(yh) & !(iso3 %in% drop_iso)]
  if (mode == "separate") {
    ## as in the literature: falls against fall-clean controls, rises against rise-clean controls; the two samples are
    ## stacked with sample-specific year effects so that both effects and their sum are estimated jointly
    A <- d[(ed %in% 1 & rd %in% 0) | (futd %in% 0 & rd %in% 0)][, `:=`(fall = as.numeric(ed %in% 1), rise = 0, eq = "f")]
    B <- d[(eu %in% 1 & ru %in% 0) | (futu %in% 0 & ru %in% 0)][, `:=`(fall = 0, rise = as.numeric(eu %in% 1), eq = "r")]
    s <- rbind(A, B)
  } else {
    ## stricter: one control group clean of both signs; treated episodes with no flagged year of either sign in t-5..t-1
    s <- d[(ed %in% 1 & rd %in% 0 & ru %in% 0 & !(eu %in% 1)) | (eu %in% 1 & ru %in% 0 & rd %in% 0 & !(ed %in% 1)) |
           (futd %in% 0 & futu %in% 0 & rd %in% 0 & ru %in% 0)]
    s[, `:=`(fall = as.numeric(ed %in% 1), rise = as.numeric(eu %in% 1), eq = "j")]
  }
  s[, z := fall - rise][, fe := paste(year, eq)]
  if (sum(s$fall) < 3 || sum(s$rise) < 3) return(NULL)
  X <- model.matrix(~ z + rise + factor(fe), s); if (qr(X)$rank < ncol(X)) return(NULL)
  F <- list(X = X, y = s$yh, XtXi = solve(crossprod(X)), n = nrow(X), k = ncol(X), yr = s$year)
  F$e <- drop(F$y - X %*% (F$XtXi %*% crossprod(X, F$y)))
  ## coefficient map: b_fall = b_z ; b_rise = b_rise_reparam - b_z ; b_fall + b_rise = b_rise_reparam
  As <- Avec(F, cvec(F, c(rise = 1))); Af <- Avec(F, cvec(F, c(z = 1))); Ar <- Avec(F, cvec(F, c(rise = 1, z = -1)))
  X0s <- X[, colnames(X) != "rise", drop = FALSE]
  X0f <- cbind(rise = s$rise, X[, !colnames(X) %in% c("z","rise"), drop = FALSE])
  X0r <- cbind(fall = s$fall, X[, !colnames(X) %in% c("z","rise"), drop = FALSE])
  out <- data.table(mode = mode, h = h, b_fall = sum(Af * F$y), b_rise = sum(Ar * F$y), asym = -sum(As * F$y),
    p_asym = if ("asym" %in% tests) wild_r(F, As, X0s, WW)$p else NA_real_,
    p_fall = if ("fall" %in% tests) wild_r(F, Af, X0f, WW)$p else NA_real_,
    p_rise = if ("rise" %in% tests) wild_r(F, Ar, X0r, WW)$p else NA_real_,
    n_fall = sum(s$fall), n_rise = sum(s$rise), N = nrow(s), G = uniqueN(s$iso3),
    yrs_fall = uniqueN(s[fall == 1]$year), yrs_rise = uniqueN(s[rise == 1]$year))
  if (ci %in% c("asym", "all")) { cs <- inv_ci(F, As, X0s, s$rise, WW = WW); out[, `:=`(asym_lo = -cs["hi"], asym_hi = -cs["lo"])] }
  if (ci == "all") { cf <- inv_ci(F, Af, X0f, s$fall, WW = WW); cr <- inv_ci(F, Ar, X0r, s$rise, WW = WW)
    out[, `:=`(fall_lo = cf["lo"], fall_hi = cf["hi"], rise_lo = cr["lo"], rise_hi = cr["hi"])] }
  out
}
EPH <- c(-3, -2, 0:6)
EPI <- rbindlist(fill = TRUE, l = lapply(c(0.10, 0.20, 0.30), function(thr) rbindlist(fill = TRUE, l = lapply(VERS, function(v) { E <- ep_flags(v, thr)
  rbindlist(fill = TRUE, l = lapply(c("lg", "lnc"), function(yv) rbindlist(fill = TRUE, l = lapply(EPH, function(h) {
    cil <- if (yv != "lg" || h < 0) "none" else if (paste(v, thr) %in% c("ctot_xm_gdp_fw 0.1", "ctot_xm_fw 0.3")) "all" else if (h %in% c(2, 4, 6)) "asym" else "none"
    rbindlist(fill = TRUE, l = lapply(c("separate", "joint"), function(md) {
      r <- ep_fit(E, yv, h, mode = md, ci = if (md == "separate") cil else "none")
      if (is.null(r)) NULL else r[, `:=`(version = v, thr = thr, outcome = yv)] })) })))) }))))
fwrite(EPI, file.path(OUT, "T10_episodes.csv")); reg_ngt("T10", EPI)
## variants at h = 2, 4, 6: post-1990; without the countries that have an xm_gdp fixed-weight 10% fall (the large oil exporters)
OILSET <- unique(ev_flags("ctot_xm_gdp_fw", -0.10)[event == 1 & year %between% c(1983, 2023)]$iso3)
EPV <- rbindlist(fill = TRUE, l = lapply(c(0.10, 0.20, 0.30), function(thr) rbindlist(fill = TRUE, l = lapply(VERS, function(v) { E <- ep_flags(v, thr)
  rbindlist(fill = TRUE, l = lapply(c(2, 4, 6), function(h) rbindlist(fill = TRUE, l = list(
    { r <- ep_fit(E, "lg", h, y0 = 1990); if (!is.null(r)) r[, variant := "from 1990"] },
    { r <- ep_fit(E, "lg", h, drop_iso = OILSET); if (!is.null(r)) r[, variant := "without xm_gdp episode countries"] }))))[, `:=`(version = v, thr = thr)] }))))
fwrite(EPV, file.path(OUT, "T10b_episode_variants.csv"))
## list of 10% episodes (treated events, 1983-2023) for the text
EVL <- rbindlist(lapply(VERS, function(v) rbind(
  ev_flags(v, -0.10)[event == 1 & recent == 0 & year %between% c(1983, 2023), .(iso3, year, version = v, episode = "fall")],
  ev_flags(v,  0.10)[event == 1 & recent == 0 & year %between% c(1983, 2023), .(iso3, year, version = v, episode = "rise")])))
fwrite(EVL, file.path(OUT, "T10d_episode_events.csv"))
say("T10: episode countries (xm_gdp fixed, 10%% falls): %d: %s", length(OILSET), paste(sort(OILSET), collapse = " "))
## size of the episode asymmetry test: permute the calendar years of the index levels, one permutation for all countries
EPMC_cases <- list(c("ctot_xm_gdp_fw", "0.10"), c("ctot_xm_gdp_rw", "0.10"), c("ctot_xm_fw", "0.30"), c("ctot_xm_rw", "0.30"))
## the cache is keyed on the settings AND on the code of the episode functions, so any code change forces a rerun
EP_HASH <- local({ f <- tempfile(); writeLines(c(deparse(ev_flags), deparse(ep_flags), deparse(ep_fit), deparse(yh_of)), f); substr(unname(tools::md5sum(f)), 1, 8) })
## (a) permutation: calendar years of the index levels permuted, one permutation for all countries (destroys persistence)
## (b) circular shift: index levels moved k years along the calendar (wrapping), same k for all countries, k = 6..44;
##     keeps each country's persistence and the clustering of episodes in common years, breaks the link with growth
ep_size_rep <- function(perm, r, Wr, design) { qq <- copy(q)
  rbindlist(fill = TRUE, l = lapply(EPMC_cases, function(cs) { v <- cs[1]; thr <- as.numeric(cs[2])
    src <- q[, .(iso3, year, I0 = get(v))]; setkey(src, iso3, year)
    qq[, (v) := src[.(qq$iso3, perm[qq$year - 1974L])]$I0]
    E <- ep_flags(v, thr, qq)
    rbindlist(fill = TRUE, l = lapply(c("separate", "joint"), function(md) { rr <- ep_fit(E, "lg", 4, mode = md, WW = Wr, tests = "asym")
      if (is.null(rr)) NULL else rr[, .(rep = r, design = design, version = v, thr, mode, p_asym)] })) })) }
EPMC_file <- file.path(OUT, sprintf("T10c_cache_R%d_B%d_seed%d_%s.rds", R_EP, B_MC, SEED, EP_HASH))
if (file.exists(EPMC_file)) EPMC <- readRDS(EPMC_file) else {
  set.seed(SEED + 10)
  EPMC <- rbindlist(fill = TRUE, l = c(
    lapply(seq_len(R_EP), function(r) ep_size_rep(sample(YEARS), r, rad(B_MC), "permutation")),
    lapply(6:44, function(k) ep_size_rep(YEARS[((seq_along(YEARS) - 1L + k) %% length(YEARS)) + 1L], k, rad(B_MC), "circular shift"))))
  saveRDS(EPMC, EPMC_file) }
EPS <- EPMC[, .(reps = .N, size_asym_5 = mean(p_asym < .05), size_asym_10 = mean(p_asym < .10)), by = .(design, version, thr, mode)]
fwrite(EPS, file.path(OUT, "T10c_episode_size.csv"))
say("T10c episode asymmetry test, size at 5%% (h=4): %s", paste(sprintf("%s %s %.2f %s: %.3f (R=%d)", EPS$design, EPS$version, EPS$thr, EPS$mode, EPS$size_asym_5, EPS$reps), collapse = " | "))

## ===================== T11 size-dependent asymmetry in the annual-change LP ====
## Piecewise-linear split of rises and falls at c = 2 sd: s+ = small+ + large+, s- = small- + large-.
## Reparametrised so that each asymmetry is one coefficient: Delta_small = b(small-) - b(small+), Delta_large = b(large-) - b(large+).
CUT <- 2
lp_size <- function(D, v, h, ctrl = c("Yl1","Yl2")) {
  d <- add_shocks(copy(D), v, "all")
  d[, `:=`(ps = pmin(sp, CUT), pl = pmax(sp - CUT, 0), ns = pmax(sn, -CUT), nl = pmin(sn + CUT, 0))]
  d[, `:=`(as_ = ps + ns, al_ = pl + nl)]                         # sums carry the rise slopes; ns, nl carry the differences
  yv <- paste0("C", h); need <- unique(c("iso3","year", yv, "as_","al_","ns","nl","ps","pl", ctrl)); dd <- na.omit(d[, ..need])
  F <- fitlc(dd, yv, c("as_","ns","al_","nl", ctrl))
  A <- list(rise_s = c(as_ = 1), fall_s = c(as_ = 1, ns = 1), d_s = c(ns = 1), rise_l = c(al_ = 1), fall_l = c(al_ = 1, nl = 1), d_l = c(nl = 1))
  X <- F$X
  X0 <- list(d_s = X[, colnames(X) != "ns", drop = FALSE], d_l = X[, colnames(X) != "nl", drop = FALSE],
             rise_s = X[, colnames(X) != "as_", drop = FALSE], rise_l = X[, colnames(X) != "al_", drop = FALSE],
             fall_s = cbind(ps = dd$ps, X[, !colnames(X) %in% c("as_","ns"), drop = FALSE]),
             fall_l = cbind(pl = dd$pl, X[, !colnames(X) %in% c("al_","nl"), drop = FALSE]))
  r <- data.table(version = v, h = h, N = nrow(dd), share_large_fall = mean(dd$nl < 0), share_large_rise = mean(dd$pl > 0))
  for (nm in names(A)) { a <- Avec(F, cvec(F, A[[nm]])); r[, (paste0("b_", nm)) := sum(a * F$y)]; r[, (paste0("p_", nm)) := wild_r(F, a, X0[[nm]])$p] }
  cl <- inv_ci(F, Avec(F, cvec(F, c(nl = 1))), X0$d_l, dd$nl); r[, `:=`(d_l_lo = cl["lo"], d_l_hi = cl["hi"])]
  cs <- inv_ci(F, Avec(F, cvec(F, c(ns = 1))), X0$d_s, dd$ns); r[, `:=`(d_s_lo = cs["lo"], d_s_hi = cs["hi"])]
  r
}
SZ <- rbindlist(fill = TRUE, l = lapply(VERS, function(v) rbindlist(fill = TRUE, l = lapply(H, function(h) lp_size(PG, v, h)))))
fwrite(SZ, file.path(OUT, "T11_size_lp.csv")); reg_ngt("T11", SZ)
say("T11 size LP (cut %.0f sd): large-change asymmetry p<.05 in %d of %d cells (positive %d); small %d of %d",
    CUT, SZ[, sum(p_d_l < .05)], nrow(SZ), SZ[, sum(p_d_l < .05 & b_d_l > 0)], SZ[, sum(p_d_s < .05)], nrow(SZ))


## ================================ T9 leave-one-country-out influence =======
LOO <- function(D, v, design, h, label) {
  cs <- unique(na.omit(add_shocks(copy(D), v, design)[, .(iso3, sa)])$iso3)
  r <- rbindlist(lapply(cs, function(cc) lp_one(D[iso3 != cc], v, design, h, WW = WSC)$row[, dropped := cc]))
  r[, cell := label][]
}
INF <- rbindlist(list(LOO(PG, "ctot_xm_gdp_rw", "dep", 2, "legacy DEP xm_gdp rolling h=2"),
                      LOO(PG, "ctot_xm_gdp_rw", "dep", 3, "legacy DEP xm_gdp rolling h=3"),
                      LOO(PG, "ctot_xm_gdp_fw", "all", 2, "main ALL xm_gdp fixed h=2"),
                      LOO(PG, "ctot_xm_gdp_fw", "all", 3, "main ALL xm_gdp fixed h=3")))
fwrite(INF[, .(cell, dropped, diff, p_diff, p_diff_year, G, Tn, N)], file.path(OUT, "T9_leave_one_out.csv")); reg_ngt("T9", INF)
say("T9 (wild B=%d): %s", B_SC, paste(INF[, sprintf("%s: diff [%.2f, %.2f], wild p [%.3f, %.3f]", cell[1], min(diff), max(diff),
    min(p_diff), max(p_diff)), by = cell]$V1, collapse = " | "))

## ======================================================== FIGURES ==========
th <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), legend.position = "bottom",
                                             strip.text = element_text(face = "bold"))
COLS <- c("Index rises 1 sd" = "#1b6ca8", "Index falls 1 sd" = "#b5403a")
## Fig 1: responses to +1 sd and to -1 sd (= -b_bust), 90% wild bootstrap-t bands
f1 <- rbind(base[design == "all", .(version, h, sign = "Index rises 1 sd", b = b_boom, lo = boom_lo, hi = boom_hi)],
            base[design == "all", .(version, h, sign = "Index falls 1 sd", b = -b_bust, lo = -bust_hi, hi = -bust_lo)])
f1[, index := factor(LAB[version], levels = LAB)]; stopifnot(f1[, all(!is.na(lo) & !is.na(hi))])
g1 <- ggplot(f1, aes(h, b, colour = sign, fill = sign)) + geom_hline(yintercept = 0, linewidth = .3) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = .15, colour = NA) + geom_line(linewidth = .7) + geom_point(size = 1.3) +
  facet_wrap(~ index, nrow = 2) + scale_colour_manual(values = COLS) + scale_fill_manual(values = COLS) +
  labs(x = "Horizon h (years; h = 0 is the year of the change)", y = "Cumulative GDP growth response (pp)", colour = NULL, fill = NULL) + th
ggsave(file.path(OUT, "Fig1_irf_all_indexes.png"), g1, width = 7, height = 5.5, dpi = 300)

## Fig 2: specification curve, wild bootstrap 90% CIs, colour = wild p < .05
DLAB <- c(all = "All countries (main design)", dep = "Volatile-exporter subsample (ex post)")
sc2 <- copy(sc)[, design_lab := factor(DLAB[design], levels = DLAB)][order(design_lab, diff)][, rank := seq_len(.N), by = design_lab]
sc2[, cls := fifelse(p_diff < .05 & diff > 0, "Bust > boom, wild p < 0.05", fifelse(p_diff < .05 & diff < 0, "Boom > bust, wild p < 0.05", "Wild p >= 0.05"))]
g2 <- ggplot(sc2, aes(rank, diff, colour = cls)) + geom_hline(yintercept = 0, linewidth = .3) +
  geom_linerange(aes(ymin = diff_lo, ymax = diff_hi), alpha = .2, linewidth = .3) + geom_point(size = .9) +
  scale_colour_manual(values = c("Bust > boom, wild p < 0.05" = "#b5403a", "Boom > bust, wild p < 0.05" = "#1b6ca8", "Wild p >= 0.05" = "grey55")) +
  facet_wrap(~ design_lab, nrow = 1, scales = "free_x") +
  labs(x = sprintf("Specification (sorted by estimate; %d per design)", nrow(sc) / 2), y = "Bust minus boom slope (pp)", colour = NULL) + th
ggsave(file.path(OUT, "Fig2_specification_curve.png"), g2, width = 8, height = 4, dpi = 300)

## Fig 3: growth around a +1 sd and a -1 sd change: t < 0 placebo leads, t >= 0 cumulative responses
f3 <- rbind(ES[, .(version, t, sign = "Index rises 1 sd", b = b_boom, lo = boom_lo, hi = boom_hi, sig = p_boom < .05)],
            ES[, .(version, t, sign = "Index falls 1 sd", b = -b_bust, lo = -bust_hi, hi = -bust_lo, sig = p_bust < .05)])
f3[, seg := paste(sign, t < 0)]
pd <- position_dodge(width = .3)
f3 <- f3[version %in% c("ctot_xm_gdp_fw","ctot_xm_gdp_rw")][, index := factor(LAB[version], levels = LAB)]
f3[, sig := factor(fifelse(sig, "Wild bootstrap p < 0.05", "p >= 0.05"), levels = c("Wild bootstrap p < 0.05", "p >= 0.05"))]
g3 <- ggplot(f3, aes(t, b, colour = sign)) + geom_vline(xintercept = -.5, linetype = 2, linewidth = .3) +
  geom_hline(yintercept = 0, linewidth = .3) + geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = .35, alpha = .6, position = pd) +
  geom_line(aes(group = seg), linewidth = .7, position = pd) + geom_point(aes(shape = sig), size = 2, position = pd) +
  scale_shape_manual(values = c("Wild bootstrap p < 0.05" = 16, "p >= 0.05" = 1)) +
  facet_wrap(~ index) + scale_colour_manual(values = COLS) +
  labs(x = "Years relative to the change (t < 0: annual growth in year t; t >= 0: cumulative response)", y = "pp", colour = NULL, shape = NULL) + th
ggsave(file.path(OUT, "Fig4_pretrend_path.png"), g3, width = 7, height = 3.6, dpi = 300)


## Fig 4: GDP after persistent 10% falls and rises in the xm_gdp fixed-weight index (stacked LP-DiD, separate clean controls)
f4 <- EPI[mode == "separate" & outcome == "lg" & version == "ctot_xm_gdp_fw" & thr == 0.10 & h >= 0]
f4 <- rbind(f4[, .(h, sign = "Persistent fall of 10%", b = b_fall, lo = fall_lo, hi = fall_hi, sig = p_fall < .05)],
            f4[, .(h, sign = "Persistent rise of 10%", b = b_rise, lo = rise_lo, hi = rise_hi, sig = p_rise < .05)])
f4[, sig := factor(fifelse(sig, "Wild bootstrap p < 0.05", "p >= 0.05"), levels = c("Wild bootstrap p < 0.05", "p >= 0.05"))]
g4 <- ggplot(f4, aes(h, b, colour = sign)) + geom_hline(yintercept = 0, linewidth = .3) +
  geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = .35, alpha = .6, position = position_dodge(width = .3)) +
  geom_line(linewidth = .7, position = position_dodge(width = .3)) + geom_point(aes(shape = sig), size = 2, position = position_dodge(width = .3)) +
  scale_shape_manual(values = c("Wild bootstrap p < 0.05" = 16, "p >= 0.05" = 1)) +
  scale_colour_manual(values = c("Persistent fall of 10%" = unname(COLS[2]), "Persistent rise of 10%" = unname(COLS[1]))) +
  labs(x = "Years after the start of the episode", y = "100 x change in log GDP since t-1", colour = NULL, shape = NULL) + th + theme(legend.box = "vertical")
ggsave(file.path(OUT, "Fig3_episodes.png"), g4, width = 6, height = 3.6, dpi = 300)

## ===================================================== N/G/T + session ======
say("N/G/T by exhibit:")
for (x in NGT) say("  %-4s N %d-%d | G %d-%d | T %d-%d", x$exhibit, x$N_min, x$N_max, x$G_min, x$G_max, x$T_min, x$T_max)
say("Run finished %s | elapsed %.1f min", format(Sys.time()), as.numeric(difftime(Sys.time(), t_start, units = "mins")))
cat(capture.output(sessionInfo()), sep = "\n", file = LOG); close(LOG)
