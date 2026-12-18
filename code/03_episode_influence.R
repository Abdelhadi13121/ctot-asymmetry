## Episode influence and an alternative event definition (Section 5.3): uses the machinery of 00_master.R.
## (a) drop each country with a fall, (b) drop each collapse period, (c) prospective definition using information up to year t only.
MASTER <- if (file.exists("code/00_master.R")) "code/00_master.R" else "00_master.R"
L <- readLines(MASTER); eval(parse(text = L[1:254]))
i0 <- grep("^## event: first year t with mean", L); i1 <- grep("^EPH <- c", L); eval(parse(text = L[i0:i1]))
OUT <- if (dir.exists("output")) "output" else "frozen"
H <- 4; THR <- 0.10
one <- function(E, label, v, ...) { r <- ep_fit(E, "lg", H, mode = "separate", tests = "asym", ...)
  if (is.null(r)) data.table(check = label, version = v) else r[, .(check = label, version = v, b_fall, b_rise, asym, p_asym, n_fall, n_rise)] }
res <- list()
for (v in c("ctot_xm_gdp_fw", "ctot_xm_gdp_rw")) {
  E <- ep_flags(v, THR)
  res[[length(res) + 1]] <- one(E, "baseline", v)
  ## (a) leave one country out (countries with a fall event)
  fc <- unique(E[ed == 1 & rd %in% 0 & year %between% c(1983, 2023), iso3])
  for (c in sort(fc)) res[[length(res) + 1]] <- one(E, paste("without", c), v, drop_iso = c)
  ## (b) drop each collapse period
  res[[length(res) + 1]] <- one(E, "from 1987 (without the 1983-86 falls)", v, y0 = 1987)
  res[[length(res) + 1]] <- one(E, "up to 2012 (without the 2013-15 falls)", v, y1 = 2012)
  ## (c) prospective definition: the index in year t is at least 10% below (above) its mean over t-5..t-1
  pro <- function(thr) { d <- copy(q)[, I := get(v)]
    d[, pre := frollmean(shift(I, 1), 5), by = iso3]
    d[, flag := as.integer(if (thr < 0) (I / pre - 1) <= thr else (I / pre - 1) >= thr)][, event := as.integer(flag == 1 & shift(flag, 1, fill = 0) == 0), by = iso3]
    for (k in 1:5) d[, paste0("f_l", k) := shift(flag, k), by = iso3]
    d[, recent := pmax(f_l1, f_l2, f_l3, f_l4, f_l5, na.rm = TRUE)]; d }
  dn <- pro(-THR)[, .(iso3, year, fd = flag, ed = event, rd = recent)]; up <- pro(THR)[, .(iso3, year, fu = flag, eu = event, ru = recent)]
  Ep <- merge(merge(q[, .(iso3, year, lg, lnc)], dn, by = c("iso3", "year")), up, by = c("iso3", "year"))
  res[[length(res) + 1]] <- one(Ep, "prospective definition (information up to t)", v)
}
R <- rbindlist(res, fill = TRUE)
fwrite(R, file.path(OUT, "T13_episode_influence.csv"))
print(R[, lapply(.SD, function(x) if (is.numeric(x)) round(x, 3) else x)], nrows = 200)
