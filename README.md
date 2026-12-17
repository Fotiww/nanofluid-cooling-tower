# Nanofluid cooling tower model: Braun effectiveness-NTU with Fe3O4/water

ME 529 semester project. Braun's effectiveness-NTU model of a counterflow wet cooling
tower, validated against the C2 packing experiments of Nakhaee Sharif et al. (2025),
then used to study Fe3O4 nanoparticle loading and the sensitivity of tower
effectiveness to the tower coefficients c and n.

## Files

| File | What it does |
|---|---|
| `braun_sharif_c2.py` | The tower model (Braun et al., 1989) with CoolProp moist-air properties. Run on its own, it compares the model with Sharif's measured outlet water temperatures for water and 0.15 wt% Fe3O4 (a consistency check, since c and n were fitted to the same data). |
| `wt_sweep.py` | Loading sweep from 0 to 0.5 wt% Fe3O4. Above 0.15 wt%, c follows two assumed bounds (lower: c held at its 0.15 wt% value; upper: c follows the shape of the conductivity curve). Applies the viscosity (pump power, PER) and stability (zeta at pH 6 and 8) checks. |
| `sensitivity_cn.py` | Effectiveness as a function of c and n at three L/G ratios: 3D surfaces, contour maps with the loading paths for both bounds, and first-order Sobol indices (S_c, S_n). |
| `fix1_refit_cn.py` | Side check only: refits c and n with this model and compares with Sharif's values. Also holds `CN_MAIN`, the c and n used by fix2 to fix4 (Sharif's published values). |
| `fix2_system_cop.py` | Tower coupled to an R-134a water chiller (5 C evaporator, pressure-ratio-dependent compressor efficiency, Brunin et al. 1997). System COP with fan and pump power, evaporation and make-up water at fixed load, P-h diagram. |
| `fix3_bounds_sweeps.py` | System COP against loading (both bounds), wet-bulb temperature, L/G and cooling load, at the Kuwait design point. |
| `fix4_dosing_cost.py` | Nanoparticle losses (blowdown, drift, deposition) and dosing rate; order-of-magnitude CO2 and cost estimate. |
| `export_results.py` | Collects all results into `results.xlsx`, one sheet per analysis. |
| `chiller_loop.py` | Superseded by `fix2_system_cop.py` (constant 75% efficiency, 10 C evaporator). Kept for reference; do not report its numbers. |

All scripts import from each other; keep them in the same folder.

## Setup

Python 3.12. From the project folder:

```
python -m venv .venv
.venv\Scripts\activate          # Windows
pip install -r requirements.txt
```

or install the libraries directly:

```
pip install numpy scipy matplotlib pandas openpyxl CoolProp
```

## How to run

Run in this order:

```
python braun_sharif_c2.py      # consistency check table
python fix1_refit_cn.py        # refit side check and validation_refit.png
python wt_sweep.py             # loading sweep and wt_sweep.png
python sensitivity_cn.py       # sensitivity plots and indices (takes a few minutes)
python fix2_system_cop.py      # system COP tables and ph_diagram.png
python fix3_bounds_sweeps.py   # COP sweeps and cop_sweeps.png
python fix4_dosing_cost.py     # dosing, CO2 and cost
python export_results.py       # results.xlsx
```

## Outputs

| Output | From | Shows |
|---|---|---|
| `validation.png`, `validation_refit.png` | `braun_sharif_c2.py`, `fix1_refit_cn.py` | Model vs measured T_w,o with Sharif's c, n (and the refit as a check) |
| `wt_sweep.png` | `wt_sweep.py` | Effectiveness and T_w,o vs loading for both bounds; zeta potential vs loading |
| `eps_surface_LG*.png`, `eps_map_LG*.png` | `sensitivity_cn.py` | Effectiveness over c and n, literature range and loading paths |
| `sensitivity_indices.png` | `sensitivity_cn.py` | S_n for the literature range and the stability-limited ranges |
| `ph_diagram.png` | `fix2_system_cop.py` | R-134a cycle, states 1 to 4, water vs 0.15 wt% at Kuwait design |
| `cop_sweeps.png` | `fix3_bounds_sweeps.py` | System COP vs loading, T_wb, L/G and load |
| `results.xlsx` | `export_results.py` | All tables |

## Main results (Sharif's c and n, L/G = 1.25)

- Consistency check RMSE: 0.36 K (water), 1.00 K (Fe3O4 0.15 wt%). Refitting c and n with this model brings the nanofluid RMSE to 0.32 K, but the free fit gives n = +0.48, outside Braun's range, so the published values are kept.
- Effectiveness 0.43 (water) to 0.64 (0.15 wt%). Above 0.15 wt% the result depends on the assumed bound: 0.64 (lower) to 0.67 (upper) at 0.2 wt%.
- Effectiveness depends almost entirely on c, as expected since c spans about 13x and the effect of n vanishes near L/G = 1.
- Stability is the binding cap: above about 0.215 wt% the nanofluid is unstable at pH 6 (|zeta| < 30 mV, DI-water data). Viscosity is not limiting (+12 % at 0.5 wt%).
- Coupled chiller, 2 kW load, 5 C evaporator, 0.15 wt%:
  - Lab conditions: chiller COP 3.98 to 5.03 (+26 %), system COP with fan and pump 3.16 to 3.77 (+19 %).
  - Kuwait design (ASHRAE 2025, WB 29.0 C / MCDB 35.5 C): chiller COP 3.13 to 3.72 (+19 %), system COP 2.60 to 2.98 (+15 %).
  - Compressor power saved about 100 W against at most 3 W of extra pump power.
  - At fixed load the heat rejected falls about 4 %, and make-up water changes by about -1 % at both points.
  - COP gain per K of condensing temperature: about 3.7 to 3.8 % per K.
- System COP gain for 0.15 wt% (Kuwait base point) falls from +20 % to +13 % as T_wb rises from 18 to 32 C, from +17 % to +12 % as L/G rises from 0.625 to 1.875, and rises from +6 % to +29 % as the load on the tower rises from 1 to 3.5 kW. Changing T_db from 32 to 48 C at the Kuwait wet-bulb changes system COP by at most 0.01.
- Nanoparticle dosing at Kuwait design: about 0.6 to 14 g/h, depending on cycles of concentration (3 to 10), drift and deposition.

## Inputs and assumptions

- Test conditions from Sharif Table 2: T_w,i = 37 C, air 3.2 kg/min, water 2 to 6 kg/min.
- c and n from Sharif Table 7 (packing C2), used as the main case everywhere (`CN_MAIN`). Sharif writes Me = c (L/G)^(-n); in Braun's form NTU = c (L/G)^(1+n), so n changes sign.
- Measured T_w,o read from Sharif Fig. 14 (about +/- 0.2 C reading uncertainty).
- Inlet wet-bulb 19.1 C, back-calculated from Sharif Eq. 11 using Figs. 14 and 16 (all 10 points: 19.13 +/- 0.22 C).
- Inlet dry-bulb assumed as wet-bulb + 8 K (changes T_w,o by less than 0.05 C for offsets of 5 to 10 K).
- c and n are only measured at 0 and 0.15 wt%. Above 0.15 wt%, c follows two assumed bounds (held constant, or the shape of Sahin's conductivity data), and n is held at its 0.15 wt% value.
- Kuwait design point: ASHRAE (2025) Handbook - Fundamentals (SI), Kuwait Intl (WMO 405820, 1999-2023), 0.4 % evaporation design: WB 29.0 C, mean coincident DB 35.5 C.
- Sahin's viscosity correlation (Eq. 7) is used with the T and phi labels swapped; the printed form gives negative viscosity at 60 C.
- Zeta potential values read from Sahin Fig. 10.
- Pump penalty bounded between turbulent (mu^0.25) and laminar (mu^1) friction scaling, from Sharif's 78 W pump.
- Model assumptions: Lewis number of 1, linearised saturation enthalpy slope (C_s), uniform water distribution, no drift, steady state.

## Limitations

- Results above 0.15 wt% are extrapolations: c and n are only measured at 0 and 0.15 wt%.
- c and n are assumed independent of ambient conditions, as in standard Merkel-based practice, so results at Kuwait design conditions (T_wb = 29.0 C) extrapolate beyond Sharif's tests.
- Braun's model predicts supersaturated outlet air for inlet water above about 54 C, so it was only applied below 50 C.
- Fe3O4 validation error (RMSE 1.0 C, growing with L/G) comes from Sharif's fitted c-n correlation: Merkel numbers implied by his measured temperatures deviate from it by up to 56 % at high L/G.
- Stability rests on one study (Sahin et al., 2023). At 0.2 wt% and pH 6, |zeta| is within about 1 mV of the 30 mV criterion, inside the reading uncertainty, so 0.2 wt% needs pH control.
- The upper bound assumes tower transfer capacity rises like thermal conductivity, which was measured on well-dispersed samples; agglomeration at low pH would reduce the gain.
- COP gains depend on the cooling load relative to tower size (2 kW on Sharif's lab tower) and on fixed cycle assumptions.
- The pump penalty is an upper bound (pipe geometry not reported). Erosion, settling and magnetic deposition are not modelled.
- Evaporation concentrates the particles in the basin over time unless controlled.

## References

- Braun, J.E., Klein, S.A., Mitchell, J.W. (1989). Effectiveness models for cooling towers and cooling coils. ASHRAE Transactions 95(2).
- Nakhaee Sharif, M. et al. (2025). Case Studies in Thermal Engineering 74, 106904.
- Sahin, F. et al. (2023). Powder Technology 430, 118974.
- ASHRAE (2025). ASHRAE Handbook - Fundamentals (SI), climatic design conditions, Kuwait Intl (WMO 405820). Atlanta, GA: ASHRAE.
- Bell, I.H., Wronski, J., Quoilin, S., Lemort, V. (2014). Pure and pseudo-pure fluid thermophysical property evaluation and the open-source thermophysical property library CoolProp. Industrial & Engineering Chemistry Research 53(6), 2498-2508.