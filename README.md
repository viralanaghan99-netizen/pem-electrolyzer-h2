# pem-electrolyzer-h2

Pressurized PEM Water Electrolyzer & H₂ Buffer Model

Standalone base MATLAB simulation of four parallel 12 MW pressurized Proton Exchange Membrane (PEM) water electrolyzer stacks (1,200 series cells per stack, 2,500 cm² active cell area) supplying a constant 48.40 mol/s (174.24 kmol/h, 351.26 kg/h) hydrogen stream through an isothermal real-gas buffer vessel (313.15 K, 30.0–150.0 bar). [1]
Author: Viral Anaghan · M.Sc. Chemical and Energy Engineering
Institution: Otto-von-Guericke University Magdeburg — Institute of Apparatus and Environmental Engineering (IAUT)
Environment: Base MATLAB (no extra toolboxes required) [1]

Repository Contents

• pem_electrolyzer_buffer_model.m — Single runnable script executing all electrochemistry, thermal control, sizing, dispatch, and pressure sweeps.
• PEM_Electrolyzer_Buffer_Report.pdf — Technical project report (22 pages, including derivations, tables, and references).
• figures/ — Exported simulation figures (Figure 3-a to Figure 9-b). [1]

Quick Start

1. Open MATLAB and set the working folder to this repository.
2. Run pem_electrolyzer_buffer_model from the Command Window.
3. The script prints summary KPIs to the Command Window and generates all figure windows automatically.

Model Sections & Figures


Report Figure	Script Window	Description
Figure 3-a
	Fig 1	Polarization curves U_cell(i) for M1 at 323.15, 338.15, and 353.15 K
Figure 3-b
	Fig 2	LHV efficiency curves and peak points i_opt(T) via fminbnd (M1)
Figure 3-c
	Fig 3	Stacked cell voltage contributions (U_rev, η_act,an, η_act,cat, η_ohm) at 353.15 K
Figure 4-a
	Fig 4	Closed-loop PI cooling step response (40% → 95% of 12 MW, 0–25 kg/s valve, clamping anti-windup)
Figure 4-b
	Fig 5	Operating trajectory in the T–i plane vs. T_max,M1 = 358.15 K
Figure 5-a
	Fig 6	24-hour real-gas buffer tank pressure (30–150 bar) for M1, M2, and M3
Figure 7-a
	Fig 7	Buffer hydrogen State of Charge (SoC_H2, 0%–100%) and 4-stack staging schedule
Figure 8-a
	Fig 8a	Levelized cost of hydrogen (LCOH) vs. switching threshold P_sw (4–12 MW/stack)
Figure 8-b
	Fig 8b	Peak crossover ratio max(i_cross / i) vs. P_sw against the 2.0% operational cap
Figure 8-c
	—	Conceptual cell-to-separator-to-buffer schematic (AI-generated illustration, not to scale)
Figure 9-a
	Fig 9A	System A sweep (1–25 bar cathode + multi-stage external compression to 150 bar, M1)
Figure 9-b
	Fig 9B	System B baseline (30 bar cathode + 2-stage 30 → 150 bar booster, M1–M3)


Headline Results

• Peak LHV efficiency (M1): 51.37% (0.1438 A/cm², 323.15 K), 51.38% (0.1946 A/cm², 338.15 K), and 51.39% (0.2561 A/cm², 353.15 K).
• Thermal step response (40% → 95% of 12 MW, M1): Peaks at 352.94 K (5.21 K below 358.15 K) and settles at 348.18 K with 23.34 kg/s cooling water.
• 24-hour buffer sizing (equal 4-stack share): 17,308.4 m³ / 67.96 kWh/kg H₂ (M1), 17,776.7 m³ / 67.45 kWh/kg H₂ (M2), and 18,733.0 m³ / 66.44 kWh/kg H₂ (M3).
• Constrained switching threshold (max i_cross / i ≤ 2.0%): P_sw* = 6.00 MW/stack (7.41 EUR/kg H₂, 1.97%) for M1, 6.00 MW/stack (7.36 EUR/kg H₂, 1.96%) for M2, and 5.60 MW/stack (7.26 EUR/kg H₂, 1.98%) for M3.
• Cathode pressure & external compression (150 bar target, equal stack life): Lowest M1 cost in System A sits at 5–10 bar (7.52 EUR/kg H₂, 3 stages, 0.22%–0.44% crossover); lowest overall cost is System B (30 bar, 2 booster stages, η_iso = 62.1%) with M3 at 7.43 EUR/kg H₂ (1.26% crossover). [1]
