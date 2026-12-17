# =============================================================================
# IMF commodity terms of trade (IMF/PCTOT via DBnomics), both weighting variants
# Data building only. No forward/back filling.
# Run:  Rscript ctot_weights/scripts/build_ctot_weights.R   (from project folder)
# =============================================================================
suppressPackageStartupMessages({ library(data.table); library(jsonlite) })
if (!requireNamespace("countrycode", quietly = TRUE))
  install.packages("countrycode", repos = "https://cloud.r-project.org")
library(countrycode)

args <- commandArgs(trailingOnly = FALSE)
this <- sub("^--file=", "", args[grep("^--file=", args)])
OUT  <- normalizePath(file.path(dirname(this), ".."))
RAW  <- file.path(OUT, "raw"); dir.create(RAW, showWarnings = FALSE)
log  <- character()
say  <- function(...) { m <- paste0(...); message(m); log <<- c(log, m) }

API <- "https://api.db.nomics.world/v22"
get_json <- function(url) {
  for (i in 1:4) {
    h <- curl::new_handle(); r <- tryCatch(curl::curl_fetch_memory(url, h), error = function(e) e)
    if (inherits(r, "error")) { Sys.sleep(2 * i); next }
    if (r$status_code == 404) return(list(status = 404L))
    if (r$status_code == 200)
      return(list(status = 200L, json = fromJSON(rawToChar(r$content), simplifyVector = TRUE)))
    Sys.sleep(2 * i)
  }
  list(status = if (inherits(r, "error")) NA_integer_ else r$status_code)
}

# -----------------------------------------------------------------------------
# 1. Dataset metadata and full series listing
# -----------------------------------------------------------------------------
META_URL <- paste0(API, "/datasets/IMF/PCTOT")
meta <- get_json(META_URL)$json$datasets$docs
writeLines(toJSON(meta, auto_unbox = TRUE, pretty = TRUE), file.path(RAW, "pctot_dataset_metadata.json"))
dv <- meta$dimensions_values_labels
say("Dataset IMF/PCTOT: updated_at=", meta$updated_at, " indexed_at=", meta$indexed_at,
    " nb_series=", meta$nb_series)
say("Dimension order: ", paste(unlist(meta$dimensions_codes_order), collapse = "."))
say("INDICATOR codes: ", paste(names(dv$INDICATOR), collapse = ", "))
say("TYPE codes: ", paste(sprintf("%s=%s", names(dv$TYPE), unlist(dv$TYPE)), collapse = "; "))

LIST_URL <- paste0(API, "/series/IMF/PCTOT?observations=0&limit=1000")
listing <- list(); off <- 0
repeat {
  r <- get_json(paste0(LIST_URL, "&offset=", off))
  docs <- r$json$series$docs
  listing[[length(listing) + 1]] <- data.table(series_code = docs$series_code)
  n_found <- r$json$series$num_found
  off <- off + 1000
  Sys.sleep(0.3)
  if (off >= n_found) break
}
listing <- rbindlist(listing)
listing[, c("freq", "ref_area", "indicator", "type") := tstrsplit(series_code, ".", fixed = TRUE)]
fwrite(listing, file.path(RAW, "pctot_series_listing.csv"))
say("Series listed: ", nrow(listing), " (num_found=", n_found, ")")

areas <- data.table(ref_area = names(dv$REF_AREA), area_name = unlist(dv$REF_AREA))
areas[, in_listing := ref_area %in% listing$ref_area]
fwrite(areas, file.path(RAW, "pctot_ref_areas.csv"))
say("REF_AREA codes in metadata: ", nrow(areas), "; with at least one series: ", sum(areas$in_listing))

# -----------------------------------------------------------------------------
# 2. Download A.{area}.{xm|xm_gdp}.{H_RW_IX|H_FW_IX} for every area
# -----------------------------------------------------------------------------
INDS  <- intersect(c("xm", "xm_gdp"), names(dv$INDICATOR))
TYPES <- c("H_RW_IX", "H_FW_IX")
say("Indicators requested: ", paste(INDS, collapse = ", "))
todo <- CJ(ref_area = areas$ref_area, indicator = INDS, type = TYPES)
todo[, series_code := sprintf("A.%s.%s.%s", ref_area, indicator, type)]

res <- vector("list", nrow(todo)); calls <- vector("list", nrow(todo))
for (i in seq_len(nrow(todo))) {
  sc  <- todo$series_code[i]
  url <- sprintf("%s/series/IMF/PCTOT/%s?observations=1", API, sc)
  r   <- get_json(url)
  calls[[i]] <- data.table(series_code = sc, url = url, http_status = r$status)
  if (identical(r$status, 200L)) {
    s <- r$json$series$docs
    res[[i]] <- data.table(ref_area = todo$ref_area[i], indicator = todo$indicator[i],
                           type = todo$type[i], period = s$period[[1]],
                           value = suppressWarnings(as.numeric(s$value[[1]])))
  }
  Sys.sleep(0.3)
  if (i %% 100 == 0) message(i, "/", nrow(todo))
}
calls <- rbindlist(calls)
fwrite(calls, file.path(OUT, "download_log.csv"))
fwrite(calls[http_status != 200L | is.na(http_status)], file.path(OUT, "failed_404_log.csv"))
say("Calls: ", nrow(calls), "; 200: ", sum(calls$http_status == 200, na.rm = TRUE),
    "; 404: ", sum(calls$http_status == 404, na.rm = TRUE),
    "; other failures: ", sum(!calls$http_status %in% c(200L, 404L)))

D <- rbindlist(res)
D[, year := as.integer(period)]
D <- D[!is.na(value) & !is.na(year)]
fwrite(D, file.path(RAW, "pctot_downloaded_all_years.csv"))

# -----------------------------------------------------------------------------
# 3. ISO2 -> ISO3, drop aggregates, restrict to 1975-2024
# -----------------------------------------------------------------------------
map <- areas[, .(ref_area, area_name)]
map[, iso3 := suppressWarnings(countrycode(ref_area, "iso2c", "iso3c",
                                            custom_match = c(XK = "XKX")))]
fwrite(map, file.path(OUT, "iso2_iso3_map.csv"))
unmatched <- map[is.na(iso3)]
say("REF_AREA codes without ISO3 (treated as aggregates, dropped): ",
    if (nrow(unmatched)) paste(sprintf("%s (%s)", unmatched$ref_area, unmatched$area_name), collapse = "; ") else "none")

C <- merge(D, map[!is.na(iso3), .(ref_area, iso3)], by = "ref_area")
C <- C[year >= 1975 & year <= 2024,
       .(iso2 = ref_area, iso3, year, indicator,
         weighting = fifelse(type == "H_RW_IX", "rolling_3y", "fixed"),
         type_code = type, value)]
setorder(C, iso3, indicator, weighting, year)
fwrite(C, file.path(OUT, "ctot_both_weights.csv"))

# -----------------------------------------------------------------------------
# 4. Merge onto Kanzig panel
# -----------------------------------------------------------------------------
PANEL_IN <- file.path(OUT, "..", "kanzig_feasibility", "panel_kanzig_1975_2024.csv")
P <- fread(PANEL_IN)
C[, col := paste0("ctot_", indicator, "_", fifelse(weighting == "rolling_3y", "rw", "fw"))]
W <- dcast(C, iso3 + year ~ col, value.var = "value")
expected_cols <- as.vector(outer(paste0("ctot_", INDS), c("_rw", "_fw"), paste0))
for (v in setdiff(expected_cols, names(W))) W[, (v) := NA_real_]
PM <- merge(P, W[, c("iso3", "year", expected_cols), with = FALSE],
            by = c("iso3", "year"), all.x = TRUE)
stopifnot(nrow(PM) == nrow(P))
setorder(PM, iso3, year)
fwrite(PM, file.path(OUT, "panel_ctot_weights_1975_2024.csv"))
not_in_panel <- setdiff(unique(C$iso3), P$iso3)
say("CTOT countries not in Kanzig panel (non-sovereign, not merged): ",
    paste(not_in_panel, collapse = " "))

# -----------------------------------------------------------------------------
# 5. Coverage
# -----------------------------------------------------------------------------
cov1 <- C[, .(n_obs = .N, n_countries = uniqueN(iso3), first_year = min(year),
              last_year = max(year)), by = .(series = col, indicator, weighting, type_code)]
cov1[, file := "ctot_both_weights.csv"]
cov2 <- rbindlist(lapply(expected_cols, function(v) {
  x <- PM[!is.na(get(v))]
  data.table(series = v, n_obs = nrow(x), n_countries = uniqueN(x$iso3),
             first_year = if (nrow(x)) min(x$year) else NA_integer_,
             last_year  = if (nrow(x)) max(x$year) else NA_integer_,
             n_countries_oil_exporters = uniqueN(x[oil_exporter %in% 1L]$iso3),
             file = "panel_ctot_weights_1975_2024.csv")
}))
cov <- rbind(cov1, cov2, fill = TRUE)
fwrite(cov, file.path(OUT, "coverage_report.csv"))
writeLines(log, file.path(OUT, "build_log.txt"))

options(width = 180)
cat("\n===== COVERAGE REPORT =====\n"); print(cov)
