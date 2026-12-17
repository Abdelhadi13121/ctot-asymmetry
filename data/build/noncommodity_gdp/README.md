# Non-commodity real GDP, 1970–2023 (UNSD AMA)

Built 2026-12-13 by `scripts/build_noncommodity_gdp.R` (R 4.6.1, with the data.table, readxl and countrycode packages).
To rebuild, run this from the project folder:
`Rscript noncommodity_gdp/scripts/build_noncommodity_gdp.R`.
No existing file was modified. **Nothing is forward- or back-filled or interpolated.** Missing values stay missing.

This follows the approach of Mati, Newiak & Wilson (2021), IMF WP/21/163.

## Source

- **UN Statistics Division, National Accounts – Analysis of Main Aggregates (AMA)**, Downloads page: https://unstats.un.org/unsd/snaama/downloads
- **The constant 2015-prices file is no longer offered.** The Downloads page now lists only constant **2020** prices. The latest constant-price USD file was used:
  - Page label: "GDP and its breakdown at constant 2020 prices in US Dollars – All countries for all years – sorted alphabetically"
  - URL: https://unstats.un.org/unsd/amaapi/api/file/6
  - Server file name: `Download-GDPconstant-USD-countries.xlsx`, saved in `raw/`. The HTTP headers are saved in `raw/headers_file6.txt`.
  - Sheet title: "GDP/breakdown at constant 2020 prices in US Dollars (all countries)"
  - Download date: 2026-12-13 (server time 17:19 GMT)
  - The file covers 1970–2024 and 220 areas. The output is restricted to 1970–2023, as requested.
  - The file has a second sheet, `Download-Footnotes-constant`, which was not used.

## Items used (exact `IndicatorName` in the file)

| Variable | IndicatorName |
|---|---|
| `tva` | Total Value Added |
| `gdp` | Gross Domestic Product (GDP) |
| `agr_ab` | Agriculture, hunting, forestry, fishing (ISIC A-B) |
| `mmu_ce` | Mining, Manufacturing, Utilities (ISIC C-E) |
| `manuf_d` | Manufacturing (ISIC D) |

## Derived variables

- `mining_util = mmu_ce − manuf_d` (mining and utilities, ISIC C+E)
- `noncommodity_va = tva − agr_ab − mining_util`
- `nonresource_va = tva − mining_util` (agriculture kept)
- `commodity_share = (agr_ab + mining_util) / tva`
- `g_gdp`, `g_noncommodity_va`, `g_nonresource_va`: 100 × Δlog, year on year. These are NA when either year is missing or ≤ 0.

All levels are in constant 2020 US dollars, in units.

## Flags (0/1, one per country-year)

| Flag | Meaning |
|---|---|
| `flag_missing_components` | any of tva, agr_ab, mmu_ce or manuf_d is missing |
| `flag_missing_gdp` | gdp is missing |
| `flag_noncommodity_nonpos` | noncommodity_va ≤ 0 |
| `flag_nonresource_nonpos` | nonresource_va ≤ 0 (no cases) |
| `flag_mining_util_neg` | manuf_d > mmu_ce, which makes mining_util negative |
| `flag_share_out_of_range` | commodity_share is below 0 or above 1 |
| `flag_any` | any of the above |

`flagged_country_years.csv` lists the value-based flags.

## Country mapping

- The UNSD `CountryID` is the UN M49 numeric code. It was mapped to ISO3 with `countrycode(..., "un", "iso3c")`, plus a custom match of 412 to XKX for Kosovo.
- A code is kept only if it maps to a unique ISO3. 210 areas map directly. Tanzania is added as a sum (see below), giving **211 countries**. The map is in `unsd_iso3_map.csv`.
- The AMA country file contains no regional aggregates.
- **Tanzania (TZA, code 834) is built as U.R. of Tanzania: Mainland (835) + Zanzibar (836).**
  - Every item is summed, including GDP, TVA, A-B, C-E and D. All derived variables are then computed from the summed levels.
  - The sum is taken **only in years where both parts are non-missing**. Zanzibar starts in 1990, so TZA covers **1990–2023**.
  - 1970–89 are left missing. Mainland-only values are not used, and Zanzibar is not zero-filled.
- **8 areas were dropped**, all former states. The two Tanzania components are used only through the TZA sum. The dropped areas are:
  - Czechoslovakia (Former)
  - Ethiopia (Former)
  - Former Netherlands Antilles
  - Sudan (Former)
  - USSR (Former)
  - Yemen Arab Republic (Former)
  - Yemen Democratic (Former)
  - Yugoslavia (Former)
- Because of this rule, the successor states start in 1990: CZE, SVK, ETH, ERI, RUS and the other post-Soviet states, and SRB and the other ex-Yugoslav states. YEM starts in 1989, SDN and SSD in 2008, and CUW in 2005. The pre-split data are not spliced on.
- Non-sovereign territories are kept, as the request only asked to drop aggregates and former states. These include HKG, MAC, PRI or BMU. Filter them when merging, for example on the `kanzig_feasibility` panel's iso3 list.

## Caveats (read before using)

1. **Tanzania (TZA) is a constructed sum.** UNSD publishes no United Republic total, so TZA = Mainland + Zanzibar for 1990–2023 (see Country mapping).
   - Both parts are in constant 2020 USD, so adding them is valid.
   - TZA's first growth rate is for 1991.
2. **The constant-price components are not strictly additive.** AMA rescales sub-aggregates, and some countries' national accounts use chain-linking. So C-E minus D can be negative. This happens in 288 country-years across 16 countries:
   - Mostly 1970s–1990s, in small or fragile economies.
   - Worst cases: COG and COD, at about −15% of TVA.
   - Cook Islands (COK) is negative in every year from 1970 to 2023.
3. **`noncommodity_va` ≤ 0 in 12 country-years.**
   - Liberia, 1970–75: mining_util is larger than TVA minus agriculture.
   - Syria, 1972 and 1998–2003.
   - In the same years the commodity share exceeds 1. These values are kept and flagged, not dropped.
4. **GDP and TVA differ.** GDP equals TVA plus net taxes on products. GDP/TVA has a median of 1.07 and ranges from 0.60 to 2.41. The non-commodity measures are built on TVA, and `g_gdp` uses GDP.
5. **The panel is balanced, 211 countries × 1970–2023.** Successor states and TZA therefore have empty rows before 1990 (or before 2008, etc.). This accounts for the 725 country-years with missing GDP. It is not lost data.
6. **The base year differs from the paper.** Mati, Newiak & Wilson used the vintage that was current then, at constant 2015 prices. Levels and shares will differ from theirs. Growth rates should be close, but they may differ wherever UNSD has revised the source data.
