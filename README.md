# Reassessing the Bust–Boom Asymmetry in Commodity Terms of Trade: Measurement, Persistence and Inference. Replication files

Data and code that reproduce every table and figure of

> Benghalem, A. and Benbouziane, M. (2026). Do commodity busts hurt more than booms help? Annual changes, persistent episodes and inference. Submitted to *Open Economies Review*.

Contact: Abdelhadi Benghalem (corresponding author), University Center of Maghnia, Tlemcen, Algeria (a.benghalem@cu-maghnia.dz). Co-author: Mohamed Benbouziane, Abou Bekr Belkaid University of Tlemcen, Algeria (mohamed.benbouziane@univ-tlemcen.dz).

## Structure

```
data/      panel_ctot_weights_1975_2024.csv   country-year panel used in all estimates
           noncommodity_gdp_1970_2023.csv     non-commodity value added (Table 10, Section 5.3)
           build/                             scripts and logs that built the two files from the source databases
code/      00_master.R                        Tables 2-5 and 7-10, Figures 1-4
           01_descriptives.R                  Table 1
           02_dembele_replication.R           Table 6
           03_episode_influence.R             Section 5.3: leave-one-country-out, collapse periods, prospective dating
output/    results of the final run (CSV tables, PNG figures, run.log, settings_log.txt)
```

## Data

| Variable | Source |
|---|---|
| Commodity terms-of-trade indexes, four versions (export–import weights or GDP weights; fixed or rolling weights) | IMF Commodity Terms of Trade database (PCTOT), vintage of 28 June 2025, retrieved via DBnomics on 11 December 2026 |
| Real GDP growth, inflation, trade openness | World Bank, World Development Indicators (`NY.GDP.MKTP.KD.ZG`, `FP.CPI.TOTL.ZG`, `NE.TRD.GNFS.ZS`) |
| Non-commodity value added | United Nations, National Accounts Main Aggregates Database |

The panel covers the 193 UN member states over 1975–2024; 179 countries have the indexes. All sources are public. `data/build/` records every download and the construction steps.

## How to run

R 4.3 with `data.table` (1.14.10), `sandwich` (3.1.0) and `ggplot2` (3.4.4). Run from the repository root:

```
Rscript code/00_master.R            # about 80 minutes with the cached simulations
Rscript code/01_descriptives.R
Rscript code/02_dembele_replication.R
Rscript code/03_episode_influence.R    # about 2 minutes
```

Results are written to `output/`. Seeds are fixed in each script. Two simulations are stored as caches in `output/` (`T4_cache_*.rds`, Table 3; `T10c_cache_*.rds`, size check of Section 5.1); delete them to rerun the simulations, which takes several hours.

## Tables and figures

| Paper | Output file |
|---|---|
| Table 1 | `D1_descriptives.csv` |
| Table 2 | `T1_data_summary.csv`, `T1b_fixed_vs_rolling.csv` |
| Table 3 | `T4_size_montecarlo.csv` |
| Table 4, Figure 1 | `T2_baseline.csv` |
| Table 5 | `T5_power_equivalence.csv`, `T5b_design_analysis.csv` |
| Table 6 | `T12_dembele_asymmetry.csv` |
| Table 7, Figure 3 | `T10_episodes.csv` |
| Table 8 | `T10_episodes.csv`, `T10c_episode_size.csv` |
| Table 9 | `T6a_placebos.csv` |
| Table 10 | `T6b_asymmetry_alternatives.csv`, `T7_noncommodity.csv` |
| Figure 2 | `T3_specification_curve.csv` |
| Figure 4 | `T6c_event_path.csv` |
| Text, Sections 5–6 | `T8_dembele_replication.csv`, `T8b_event_overlap.csv`, `T10b_episode_variants.csv`, `T10d_episode_events.csv`, `T11_size_lp.csv`, `T13_episode_influence.csv`, `T9_leave_one_out.csv`, `T2b_residual_CD.csv`, `T1c_shock_tails.csv` |

## License

Code: MIT (see `LICENSE`). Data: derived from public IMF, World Bank and United Nations sources and subject to their terms of use.
