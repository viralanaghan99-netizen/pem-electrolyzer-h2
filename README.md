Pressurized PEM Water Electrolyzer & H₂ Buffer Model

Base MATLAB simulation of four parallel 12 MW PEM electrolyzer stacks (1,200 series cells per stack, 2,500 cm² cell area) feeding a steady 48.40 mol/s (351.26 kg/h) hydrogen stream through a 30–150 bar buffer tank (313.15 K).
Author: Viral Anaghan · M.Sc. Chemical and Energy Engineering, OVGU Magdeburg
Run: Open MATLAB in this folder and run pem_electrolyzer_buffer_model (no extra toolboxes needed).

What It Covers

• Cell physics (M1): Polarization curve, voltage loss breakdown, and peak LHV efficiency (51.37%–51.39% at 0.1438–0.2561 A/cm²).
• Thermal control (M1): PI cooling loop (0–25 kg/s valve with clamping anti-windup) during a 40% → 95% load jump on 12 MW, peaking at 352.94 K (below 358.15 K) and settling at 348.18 K.
• 24-hour buffer sizing (M1, M2, M3): Minimum tank size from 17,308.4 m³ (67.96 kWh/kg H₂, M1) to 18,733.0 m³ (66.44 kWh/kg H₂, M3).
• Dispatch & pressure trade-offs: Tracks buffer SoC_H2 (0%–100%), finds the cheapest safe stack turn-on rule under max i_cross / i ≤ 2.0% (5.60–6.00 MW/stack, 7.26–7.41 EUR/kg H₂), and compares 1–25 bar external compression against the 30 bar baseline (7.43 EUR/kg H₂ with M3).

Files

• pem_electrolyzer_buffer_model.m — Full MATLAB script (Fig 1–Fig 9B).
• PEM_Electrolyzer_Buffer_Report.pdf — Technical report with equations, tables, and plots.
