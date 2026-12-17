################################################################################
## 01_descriptives.R -- descriptive statistics and correlations for Section 2
## Same data and transformations as 00_master.R. Output: output/D1-D3.
################################################################################
suppressMessages(library(data.table))
OUT <- "output"
VERS <- c("ctot_xm_gdp_fw","ctot_xm_gdp_rw","ctot_xm_fw","ctot_xm_rw")
p <- fread("data/panel_ctot_weights_1975_2024.csv"); setorder(p, iso3, year)
nc <- fread("data/noncommodity_gdp_1970_2023.csv"); setorder(nc, iso3, year)
nc[, flag_l1 := shift(flag_any), by = iso3]
ncs <- nc[flag_any == 0 & flag_l1 %in% 0, .(iso3, year, g_nc = g_noncommodity_va)]
p <- merge(p, ncs, by = c("iso3","year"), all.x = TRUE); setorder(p, iso3, year)
for (v in VERS) p[, paste0("s_", v) := 100 * (log(get(v)) - log(shift(get(v)))), by = iso3]
p[trade_open == 0, trade_open := NA_real_]     # as in 00_master.R
p[, infl := 100 * log1p(pmax(cpi_infl, -99) / 100)]
## analysis sample: country-years with growth and the xm_gdp fixed-weight change
A <- p[!is.na(gdp_growth) & !is.na(s_ctot_xm_gdp_fw)]
vars <- c(gdp_growth = "Real GDP growth (%)", g_nc = "Non-commodity value-added growth (%)",
          s_ctot_xm_gdp_fw = "Index change, xm_gdp fixed (100 dlog)", s_ctot_xm_gdp_rw = "Index change, xm_gdp rolling",
          s_ctot_xm_fw = "Index change, xm fixed", s_ctot_xm_rw = "Index change, xm rolling",
          infl = "Inflation, 100 log(1+pi/100)", trade_open = "Trade openness (% of GDP)")
D1 <- rbindlist(lapply(names(vars), function(x) { z <- A[[x]]; ok <- !is.na(z)
  data.table(variable = vars[x], N = sum(ok), countries = uniqueN(A$iso3[ok]), mean = mean(z[ok]), sd = sd(z[ok]),
             p1 = quantile(z[ok], .01), median = median(z[ok]), p99 = quantile(z[ok], .99), min = min(z[ok]), max = max(z[ok])) }))
fwrite(D1, file.path(OUT, "D1_descriptives.csv"))
## pairwise correlations on the analysis sample
vn <- names(vars); cm <- cor(as.matrix(A[, ..vn]), use = "pairwise.complete.obs")
dimnames(cm) <- list(names(vars), names(vars))
fwrite(data.table(variable = rownames(cm), cm), file.path(OUT, "D2_correlations.csv"))
## coverage facts used in the text
cov <- data.table(
  item = c("countries in panel", "countries with any xm_gdp_fw change", "years",
           "countries with growth and xm_gdp_fw change", "country-years (analysis sample)",
           "countries never observing trade openness (analysis sample)",
           "analysis country-years without lagged inflation or openness",
           "countries with non-commodity VA growth", "country-years with non-commodity VA growth",
           "non-commodity country-years dropped by flags (in analysis sample)"),
  value = c(uniqueN(p$iso3), p[!is.na(s_ctot_xm_gdp_fw), uniqueN(iso3)], paste(range(A$year), collapse = "-"),
            uniqueN(A$iso3), nrow(A),
            A[, all(is.na(trade_open)), by = iso3][V1 == TRUE, .N],
            { q <- copy(p)[, `:=`(il = shift(infl), ol = shift(trade_open)), by = iso3]
              q[!is.na(gdp_growth) & !is.na(s_ctot_xm_gdp_fw), sum(is.na(il) | is.na(ol))] },
            A[!is.na(g_nc), uniqueN(iso3)], A[!is.na(g_nc), .N],
            { m <- merge(A[, .(iso3, year)], nc[, .(iso3, year, flag_any, flag_l1, g_noncommodity_va)], by = c("iso3","year"))
              m[!is.na(g_noncommodity_va) & !(flag_any == 0 & flag_l1 %in% 0), .N] }))
cov[, value := as.character(value)]
miss_open <- A[, all(is.na(trade_open)), by = .(iso3, country)][V1 == TRUE, paste(country, collapse = "; ")]
cov <- rbind(cov, data.table(item = "names: never observing openness", value = miss_open))
fwrite(cov, file.path(OUT, "D3_coverage.csv"))
print(D1, digits = 3); print(round(cm, 2)); print(cov)
