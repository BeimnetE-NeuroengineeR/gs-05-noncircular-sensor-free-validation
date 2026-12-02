# gs-05-noncircular-sensor-free-validation

## Executive Summary

This benchmark evaluates sensor-free arousal preservation (`SVD_Sensor_Free_Reg`) directly against an **independent planted ground-truth arousal trajectory** (`noncircular_arousal_r2`, avoiding circularity from BOLD-derived proxies) across four vascular noise amplitudes (`vasc_amp` in `0.30, 0.70, 1.10, 1.50`) averaged over four random seeds (`101, 202, 303, 404`) in Julia (`src/noncircular_sensor_free.jl`) and Python (`scripts/run_gs05_validation.py`).

Across all tested vascular amplitudes, `SVD_Sensor_Free_Reg` retains substantially more ground-truth arousal variance (`0.2631` to `0.3372`) than `Mean_GSR` (`0.0049` to `0.0137`) and `Lag_Adjusted_GSR` (`0.0046` to `0.0265`). However, as `vasc_amp` increases from `0.30` to `1.50`, vascular leakage (`true_vasc_r2`) for `SVD_Sensor_Free_Reg` rises from `0.0114` to `0.0931` and selectivity declines from `23.18` to `3.64`, remaining well below the `Oracle_Arousal_Protected_Reg` selectivity (`20.39` to `41.48`).

## Method & Verification

- **Julia simulation & cleanup engine (`src/noncircular_sensor_free.jl`)**: Generates `T = 240` time points (`TR = 2.0 s`) across `N = 60` parcels with planted `true_arousal` (`0.017 Hz` + `0.023 Hz`), lag-shifted vascular waves (`-2.0 s` to `+2.0 s`), and network fluctuations; evaluates `Mean_GSR`, `Lag_Adjusted_GSR`, `SVD_Sensor_Free_Reg`, and `Oracle_Arousal_Protected_Reg`.
- **Python sweep & plotting (`scripts/run_gs05_validation.py`)**: Produces `results/noncircular_validation.csv` and `figures/gs05_noncircular_validation.png`.
- **Verification gate (`tests/verify_gs05.py`)**: Confirms non-circular arousal retention gains over `Mean_GSR` and `Lag_Adjusted_GSR`, rising vascular leakage with `vasc_amp`, and higher selectivity for the oracle reference.

## Key Results Across Vascular Amplitude

- **Low vascular amplitude (`vasc_amp = 0.30`)**: `SVD_Sensor_Free_Reg` achieves `noncircular_arousal_r2 = 0.2631`, `true_vasc_r2 = 0.0114`, and `selectivity = 23.18` (vs. `Mean_GSR` arousal `R2 = 0.0049`, selectivity `0.35`; `Oracle` arousal `R2 = 0.2876`, selectivity `41.48`).
- **High vascular amplitude (`vasc_amp = 1.50`)**: `SVD_Sensor_Free_Reg` achieves `noncircular_arousal_r2 = 0.3372`, `true_vasc_r2 = 0.0931`, and `selectivity = 3.64` (vs. `Mean_GSR` arousal `R2 = 0.0137`, selectivity `0.11`; `Oracle` arousal `R2 = 0.2718`, vascular `R2 = 0.0080`, selectivity `34.51`).

## Reproducibility

```bash
python3 scripts/run_gs05_validation.py
python3 tests/verify_gs05.py
```

![gs-05 Non-Circular Validation](figures/gs05_noncircular_validation.png)
