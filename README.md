# pem-electrolyzer-h2

# Dynamic PEM Water Electrolyzer & H2 Buffer (MATLAB)

Standalone MATLAB model of a pressurized PEM electrolyzer plant (`4 × 12 MW`, `1,200` cells/stack, `2,500 cm²` active area) supplying `48.40 mol/s` (`174.24 kmol/h`) of steady fresh H₂ make-up to a downstream 3-bed Haber–Bosch synthesis loop.

## Main files
* `pem-electrolyzer-h2.m` — Self-contained script (with local helper functions `pem_cell_model`, `find_current_density`, and `get_eta_lhv`) that runs Parts (a)–(c) and opens Figures 1–6.
* `report.pdf` — Project specification, equations, parameter tables, and result figures.

## Key results
| Membrane | Thickness [µm] | Mean H₂ supply [mol/s] | Min. buffer `V_buf*` [m³] | Initial pressure `p0*` [bar] | SEC [kWh/kg H₂] |
| :--- | :---: | :---: | :---: | :---: | :---: |
| M1 (Nafion 117) | 178 | 54.61 | **17,309.0** | 32.0 | 67.96 |
| M2 (Nafion 115) | 127 | 55.03 | 17,777.3 | 31.7 | 67.45 |
| M3 (Thin reinforced) | 50 | 55.86 | 18,733.6 | 31.3 | **66.44** |

* Peak LHV efficiency on M1: `51.37%` (`323.15 K`), `51.38%` (`338.15 K`), and `51.39%` (`353.15 K`).
* Closed-loop PI cooling control (`40% -> 95%` power step, setpoint `348.15 K`, valve limits `0–25 kg/s` with clamping anti-windup) keeps stack temperature below `T_max,M1 = 358.15 K`.

## How to run
1. Open MATLAB (base MATLAB only; no extra toolboxes required).
2. Set the Current Folder to this repository and run `pem-electrolyzer-h2`.
