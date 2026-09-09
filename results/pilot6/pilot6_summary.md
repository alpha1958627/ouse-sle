# Level-9 2-D OU-SE pilot6 summary

- root: `results_sipf_ouse2d_pilot6_l9_20260909`
- burn-in: `1000` steps
- film endpoint: `1000` steps.
- uncertainty: 95% CI across realization-level averages.

## Acceptance

|gate|value|target|status|
|---|---:|---:|:---:|
|valid runs per mode|6|6|PASS|
|OU temporal ACF max relative error|10.5849%|5%|FAIL|
|OU spatial ACF max relative error|0.5144%|5%|PASS|
|OU noise PSD max relative error|6.5357%|10%|PASS|

## CI diagnostics

- Temporal ACF target coverage: `100.0%`.
- Spatial ACF target coverage: `100.0%`.
- Noise PSD target coverage: `96.7%`.

The pilot is ready for 30 realizations only when all numerical runs pass and the ACF/PSD error gates pass.
The nonlinear film spectrum is a model-comparison diagnostic, not an exact identity with the paper's linear spectrum.
