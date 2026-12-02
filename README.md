# ERT monitoring Prinzenpark: time-lapse inversions and soil moisture

This repository contains the raw data, the notebooks and the results of the ERT monitoring at the Prinzenpark site (May 2025 – April 2026). The notebooks reproduce all results:

1. `ERT_Monitoring_Inversion.ipynb`: filtering, time-lapse inversion and temperature correction of all ERT time series → `results/`
2. `ERT_Soil_Moisture_Analysis.ipynb`: comparison with the soil moisture sensors, petrophysical calibration, time series figures and event amplitudes → `figures/`, `tables/`
3. `Fig_ERT_zoom_GPR.ipynb`: ERT section, zoom on the sensor positions and GPR radargram → `figures/fig_ert_zoom_gpr.png`
4. `Fig_WET150_bulk_EC.ipynb`: water content and bulk EC of the WET150 sensors at 1 m at the sites Georg-Westermann-Park and Georg-Westermann-Allee → `figures/fig_wet150_bulk_ec.png`, `figures/fig_wet150_bulk_ec_allee.png`
5. `python gpr_tracks.py`: tracks the GPR reflectors over TS1–TS9 and derives their water content (Topp equation) → `data/gpr_reflectors_TS1_TS9.npz` (input of `ERT_Soil_Moisture_Analysis.ipynb`; the file is already included)

All notebooks run offline from the files in `data/` (and `results/`).

