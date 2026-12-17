# =============================================================================
# Non-commodity real GDP from UNSD AMA (constant-price USD), 1970-2023
# Following Mati, Newiak & Wilson (2021, IMF WP/21/163).
# Data building only. No forward/back filling, no interpolation.
# Run:  Rscript noncommodity_gdp/scripts/build_noncommodity_gdp.R  (from project folder)
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(readxl) })
if (!requireNamespace("countrycode", quietly = TRUE))
  install.packages("countrycode", repos = "https://cloud.r-project.org")
library(countrycode)

args <- commandArgs(trailingOnly = FALSE)
this <- sub("^--file=", "", args[grep("^--file=", args)])
OUT  <- normalizePath(file.path(dirname(this), ".."))
RAW  <- file.path(OUT, "raw"); dir.create(RAW, showWarnings = FALSE)
log  <- character()
say  <- function(...) { m <- paste0(...); message(m); log <<- c(log, m) }

# -----------------------------------------------------------------------------
# 1. Raw file (constant 2020 prices, USD, all countries)
# -----------------------------------------------------------------------------
URL  <- "https://unstats.un.org/unsd/amaapi/api/file/6"
FILE <- "Download-GDPconstant-USD-countries.xlsx"
f <- file.path(RAW, FILE)
if (!file.exists(f)) download.file(URL, f, mode = "wb", quiet = TRUE)
title <- names(suppressMessages(read_excel(f, n_max = 0)))[1]
say("File: ", FILE, " | title row: ", title)
d <- as.data.table(suppressMessages(read_excel(f, skip = 2)))
ycols <- grep("^[0-9]{4}$", names(d), value = TRUE)
say("Years in file: ", min(ycols), "-", max(ycols), "; rows: ", nrow(d),
    "; areas: ", uniqueN(d$CountryID))

ITEMS <- c(
  "Total Value Added"                                  = "tva",
  "Gross Domestic Product (GDP)"                       = "gdp",
  "Agriculture, hunting, forestry, fishing (ISIC A-B)" = "agr_ab",
  "Mining, Manufacturing, Utilities (ISIC C-E)"        = "mmu_ce",
  "Manufacturing (ISIC D)"                             = "manuf_d")
stopifnot(all(names(ITEMS) %in% d$IndicatorName))
d <- d[IndicatorName %in% names(ITEMS)]
L <- melt(d, id.vars = c("CountryID", "Country", "IndicatorName"),
          measure.vars = ycols, variable.name = "year", value.name = "value",
          variable.factor = FALSE)
L[, `:=`(year = as.integer(year), value = suppressWarnings(as.numeric(value)),
         var = ITEMS[IndicatorName])]
L <- L[year >= 1970 & year <= 2023]

# -----------------------------------------------------------------------------
# 2. Country mapping: UN M49 numeric code -> ISO3
# -----------------------------------------------------------------------------
areas <- unique(d[, .(CountryID = as.integer(CountryID), Country)])
areas[, iso3 := suppressWarnings(countrycode(CountryID, "un", "iso3c",
                                             custom_match = c("412" = "XKX")))]
# a code maps "cleanly" only if countrycode returns an ISO3 that no other
# area in the file also maps to
areas[, dup := .N > 1, by = iso3]
areas[is.na(iso3), drop_reason := "no ISO3 (former state / aggregate)"]
areas[!is.na(iso3) & dup == TRUE, drop_reason := "ISO3 shared with another area"]
fwrite(areas, file.path(OUT, "unsd_iso3_map.csv"))
dropped <- areas[!is.na(drop_reason)]
say("Areas: ", nrow(areas), "; mapped cleanly: ", sum(is.na(areas$drop_reason)),
    "; dropped: ", nrow(dropped))
for (i in seq_len(nrow(dropped)))
  say("  dropped: ", dropped$CountryID[i], " ", dropped$Country[i], " -> ", dropped$drop_reason[i])

L[, CountryID := as.integer(CountryID)]

# Tanzania: UNSD publishes no United Republic total, only Mainland (835) and
# Zanzibar (836). TZA = Mainland + Zanzibar, item by item, ONLY in years where
# both parts are non-missing (no zero-filling of the missing part).
TZ <- dcast(L[CountryID %in% c(835L, 836L)], IndicatorName + var + year ~ CountryID,
            value.var = "value")
setnames(TZ, c("835", "836"), c("mainland", "zanzibar"))
TZ <- TZ[, .(CountryID = 834L, Country = "United Rep. of Tanzania (Mainland + Zanzibar, summed)",
             IndicatorName, year, var, value = mainland + zanzibar)]   # NA if either is NA
say("TZA built as Mainland(835) + Zanzibar(836): non-missing TVA years ",
    paste(range(TZ[var == "tva" & !is.na(value), year]), collapse = "-"))
L <- rbind(L, TZ, use.names = TRUE)
areas <- rbind(areas, data.table(CountryID = 834L, Country = TZ$Country[1], iso3 = "TZA",
                                 dup = FALSE, drop_reason = NA_character_), fill = TRUE)
areas[CountryID %in% c(835L, 836L), drop_reason := "component of TZA sum (834)"]
fwrite(areas, file.path(OUT, "unsd_iso3_map.csv"))

L <- merge(L, areas[is.na(drop_reason), .(CountryID, iso3)], by = "CountryID")

# -----------------------------------------------------------------------------
# 3. Wide, compute measures (no filling)
# -----------------------------------------------------------------------------
W <- dcast(L, iso3 + CountryID + Country + year ~ var, value.var = "value")
grid <- CJ(iso3 = unique(W$iso3), year = 1970:2023)
W <- merge(grid, W, by = c("iso3", "year"), all.x = TRUE)
W[, `:=`(CountryID = CountryID[!is.na(CountryID)][1],
         Country = Country[!is.na(Country)][1]), by = iso3]
for (v in ITEMS) if (!v %in% names(W)) W[, (v) := NA_real_]

W[, mining_util     := mmu_ce - manuf_d]
W[, noncommodity_va := tva - agr_ab - mining_util]
W[, nonresource_va  := tva - mining_util]
W[, commodity_share := (agr_ab + mining_util) / tva]

dlog <- function(x) { lx <- suppressWarnings(ifelse(!is.na(x) & x > 0, log(x), NA_real_))
                      100 * (lx - shift(lx)) }
setorder(W, iso3, year)
W[, `:=`(g_gdp             = dlog(gdp),
         g_noncommodity_va = dlog(noncommodity_va),
         g_nonresource_va  = dlog(nonresource_va)), by = iso3]
# growth only for consecutive years (grid guarantees this, kept explicit)
W[, gap := year - shift(year), by = iso3]
W[!is.na(gap) & gap != 1, c("g_gdp", "g_noncommodity_va", "g_nonresource_va") := NA_real_]
W[, gap := NULL]

# Flags
W[, flag_missing_components := as.integer(is.na(tva) | is.na(agr_ab) | is.na(mmu_ce) | is.na(manuf_d))]
W[, flag_missing_gdp        := as.integer(is.na(gdp))]
W[, flag_noncommodity_nonpos := as.integer(!is.na(noncommodity_va) & noncommodity_va <= 0)]
W[, flag_nonresource_nonpos  := as.integer(!is.na(nonresource_va) & nonresource_va <= 0)]
W[, flag_mining_util_neg     := as.integer(!is.na(mining_util) & mining_util < 0)]
W[, flag_share_out_of_range  := as.integer(!is.na(commodity_share) & (commodity_share < 0 | commodity_share > 1))]
W[, flag_any := as.integer(flag_missing_components | flag_missing_gdp | flag_noncommodity_nonpos |
                           flag_nonresource_nonpos | flag_mining_util_neg | flag_share_out_of_range)]

setnames(W, c("CountryID", "Country"), c("unsd_code", "unsd_name"))
LEVELS <- c("gdp", "tva", "agr_ab", "mmu_ce", "manuf_d", "mining_util",
            "noncommodity_va", "nonresource_va")
GROW   <- c("g_gdp", "g_noncommodity_va", "g_nonresource_va")
FLAGS  <- grep("^flag_", names(W), value = TRUE)
setcolorder(W, c("iso3", "unsd_code", "unsd_name", "year", LEVELS, GROW, "commodity_share", FLAGS))
fwrite(W, file.path(OUT, "noncommodity_gdp_1970_2023.csv"))

# -----------------------------------------------------------------------------
# 4. Coverage
# -----------------------------------------------------------------------------
cov <- rbindlist(lapply(c(LEVELS, GROW, "commodity_share"), function(v) {
  x <- W[!is.na(get(v))]
  data.table(variable = v, n_obs = nrow(x), n_countries = uniqueN(x$iso3),
             first_year = if (nrow(x)) min(x$year) else NA_integer_,
             last_year  = if (nrow(x)) max(x$year) else NA_integer_)
}))
covf <- rbindlist(lapply(FLAGS, function(v)
  data.table(variable = v, n_obs = sum(W[[v]]), n_countries = uniqueN(W[get(v) == 1, iso3]),
             first_year = if (any(W[[v]] == 1)) min(W[get(v) == 1, year]) else NA_integer_,
             last_year  = if (any(W[[v]] == 1)) max(W[get(v) == 1, year]) else NA_integer_)))
covf[, variable := paste0(variable, " (=1)")]
cov <- rbind(cov, covf)
fwrite(cov, file.path(OUT, "coverage_report.csv"))

fl <- W[flag_noncommodity_nonpos == 1 | flag_mining_util_neg == 1 | flag_share_out_of_range == 1,
        .(iso3, unsd_name, year, tva, agr_ab, mining_util, noncommodity_va, commodity_share,
          flag_noncommodity_nonpos, flag_mining_util_neg, flag_share_out_of_range)]
fwrite(fl, file.path(OUT, "flagged_country_years.csv"))
writeLines(log, file.path(OUT, "build_log.txt"))

options(width = 160)
cat("\n===== COVERAGE REPORT =====\n"); print(cov)
cat("\nCountries:", uniqueN(W$iso3), "| rows:", nrow(W), "\n")
cat("\nValue-flagged country-years by country:\n")
print(fl[, .N, by = .(iso3, unsd_name)][order(-N)])
