# IMF commodity terms of trade: rolling vs fixed weights

Built 2026-12-11 (download date) by `scripts/build_ctot_weights.R` (R 4.6.1, with the data.table, jsonlite, curl and countrycode packages).
To rebuild, run this from the project folder:
`Rscript ctot_weights/scripts/build_ctot_weights.R`.
No existing file was modified. **Nothing is forward- or back-filled.** Missing values stay missing.

## Source

- **Dataset:** IMF *Commodity Terms of Trade* (PCTOT), via DBnomics, provider `IMF`, dataset `PCTOT`.
  - DBnomics `updated_at` 2025-06-28; `indexed_at` 2025-06-29T08:11Z; 4,320 series.
  - Reference: Gruss & Kebhaj (2019), "Commodity Terms of Trade: A New Database", IMF WP/19/21.
- **Dataset metadata:** https://api.db.nomics.world/v22/datasets/IMF/PCTOT. Saved as `raw/pctot_dataset_metadata.json`.
- **Series listing:** https://api.db.nomics.world/v22/series/IMF/PCTOT?observations=0&limit=1000&offset={0,1000,...,4000}. Saved as `raw/pctot_series_listing.csv`.
- **Per-series download:** `https://api.db.nomics.world/v22/series/IMF/PCTOT/{A.<ISO2>.<indicator>.<type>}?observations=1`. There were 0.3 s pauses between calls. Every call and its HTTP status is in `download_log.csv`.

### Dimension codes (from the dataset metadata)

Series key order: `FREQ.REF_AREA.INDICATOR.TYPE`, for example `A.SA.xm.H_RW_IX`.

| Dimension | Code | Label |
|---|---|---|
| FREQ | `A` | Annual |
| INDICATOR | `xm` | Commodity net export price index; individual commodities weighted by net exports / total commodity trade |
| INDICATOR | `xm_gdp` | Commodity net export price index; individual commodities weighted by net exports / GDP |
| TYPE | `H_RW_IX` | Historical, annual, **rolling** weights (3-year rolling) |
| TYPE | `H_FW_IX` | Historical, annual, **fixed** weights |

The dataset has two other indicator pairs, which were not downloaded: `x`/`x_gdp` (exports) and `m`/`m_gdp` (imports). It also has two other types, which were not used: `R_FW_IX` and `R_RW_IX` (recent, monthly). `xm_gdp` exists, so it was downloaded in both weightings.

## Countries and failures

- The metadata lists 182 REF_AREA codes, and 180 of them have at least one series.
- 728 calls were made (182 areas × 2 indicators × 2 weightings). 720 returned 200 and **8 returned 404**. There were no other failures.
- **The 404s are Equatorial Guinea (`GQ`) and Uzbekistan (`UZ`), all four series each.** These two areas appear in the metadata's code list but have no series in the dataset at all. They are listed in `failed_404_log.csv`.
- ISO2 was mapped to ISO3 with `countrycode` (custom match XK→XKX). All 182 codes mapped, and PCTOT contains no aggregates, so nothing was dropped as an aggregate. The mapping is in `iso2_iso3_map.csv`.
- `ctot_both_weights.csv` keeps all 180 areas. Hong Kong (HKG) is not in the sovereign Känzig panel, so it does not appear in the merged file.

## Outputs

| File | Content |
|---|---|
| `ctot_both_weights.csv` | long: iso2, iso3, year, indicator, weighting (`rolling_3y`/`fixed`), type_code, value; 1975–2024 |
| `panel_ctot_weights_1975_2024.csv` | `../kanzig_feasibility/panel_kanzig_1975_2024.csv` + `ctot_xm_rw`, `ctot_xm_fw`, `ctot_xm_gdp_rw`, `ctot_xm_gdp_fw` (left join on iso3-year; 9,650 rows, unchanged) |
| `coverage_report.csv` | per series: n_obs, n_countries, first/last year (long file and merged panel; the merged rows also count oil exporters) |
| `download_log.csv`, `failed_404_log.csv` | every call with its HTTP status; the 404s |
| `build_log.txt`, `run_output.txt` | run log |
| `raw/` | metadata JSON, full series listing, REF_AREA list, all downloaded years (pre-1975 included) |

## Notes for the methods test

- Coverage is 147 countries in 1975, 151 in 1990, and 179–180 from 2000 on. In the merged panel, all 30 Känzig-panel oil exporters have all four series.
- **The two weightings do differ.**
  - For `xm`: correlation of levels 0.82; mean |log difference| 0.12.
  - For `xm_gdp`: correlation 0.89; mean |log difference| 0.027.
  - Only about 2% of country-years are identical.
- The levels are indices as published by the IMF. They were not rebased or transformed.
