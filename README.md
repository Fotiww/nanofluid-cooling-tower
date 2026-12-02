# Nanofluid cooling tower model: Braun effectiveness-NTU with Fe3O4/water

ME 529 semester project. Braun's effectiveness-NTU model of a counterflow wet cooling
tower, validated against the C2 packing experiments of Nakhaee Sharif et al. (2025),
then used to study Fe3O4 nanoparticle loading and the sensitivity of tower
effectiveness to the tower coefficients c and n.

## Files

| File | What it does |
|---|---|
| `braun_sharif_c2.py` | The tower model (Braun et al., 1989) with CoolProp moist-air properties. Run on its own, it validates the model against Sharif's measured outlet water temperatures for water and 0.15 wt% Fe3O4. |
| `wt_sweep.py` | Loading sweep from 0 to 0.5 wt% Fe3O4. Works out c and n at each loading (linear and saturating scenarios), runs the model, and applies two caps: viscosity (PER and pump power) and colloidal stability (zeta potential at pH 6 and 8). |
| `sensitivity_cn.py` | Effectiveness as a function of c and n at three L/G ratios. Draws 3D surfaces and contour maps with the literature range and the Fe3O4 loading paths, and computes first-order Sobol indices (S_c, S_n). |

`wt_sweep.py` and `sensitivity_cn.py` import from `braun_sharif_c2.py`, and
`sensitivity_cn.py` also imports from `wt_sweep.py`. Keep all three in the same folder.

## Setup

Python 3.12. From the project folder:

```
python -m venv .venv
.venv\Scripts\activate          # Windows
pip install -r requirements.txt
```

or install the libraries directly:

```
pip install numpy scipy matplotlib pandas CoolProp
```

## How to run

Run in this order:

```
python braun_sharif_c2.py     # validation table
python wt_sweep.py            # loading sweep table and wt_sweep.png
python sensitivity_cn.py      # sensitivity table and plots (takes a few minutes)
chiller_loop.py               # chiller loop
```

## Outputs

| Output | From | Shows |
|---|---|---|
| Validation table (terminal) | `braun_sharif_c2.py` | Model vs measured T_w,o, RMSE, outlet air RH |
| `wt_sweep.png` | `wt_sweep.py` | (a) effectiveness and (b) outlet water temperature vs loading; (c) viscosity ratio and PER; (d) zeta potential vs loading |
| `eps_surface_LG*.png` | `sensitivity_cn.py` | 3D effectiveness surface over c and n, with literature range and loading paths |
| `eps_map_LG*.png` | `sensitivity_cn.py` | The same as flat contour maps |
| `sensitivity_indices.png` | `sensitivity_cn.py` | S_n for the literature range and the stability-limited ranges |
| `chiller_loop.py` | Couples the tower to a simple R134a chiller and solves the loop for COP at Sharif's lab and Kuwait design conditions. |

## Main results (Sharif conditions, L/G = 1.25)

- Validation RMSE: 0.36 C (water), 1.00 C (Fe3O4 0.15 wt%).
- Effectiveness depends almost entirely on c (S_c > 0.94 in every case); n explains at most 6 % of the variation.
- Stability is the binding cap: above about 0.215 wt% the nanofluid is unstable at pH 6 (|zeta| < 30 mV). At pH 8 it is stable up to 0.5 wt%.
- Viscosity does not limit loading: +12 % at 0.5 wt%, PER below 0.7 (limit 5), extra pump power below 10 W against more than 1 kW extra heat rejected.
- Recommended loading about 0.15 wt% without pH control; 0.2 wt% only with pH held at about 8: effectiveness 0.43 to about 0.67 (+53 to 56 %), outlet water about 4.2 C cooler than with plain water.
- Chiller COP: +24.5 % with 0.15 wt% Fe3O4 at lab conditions, +16.5 % at Kuwait design conditions (0.2 wt% adds only 2 to 3 points more).

## Inputs and assumptions

- Test conditions from Sharif Table 2: T_w,i = 37 C, air 3.2 kg/min, water 2 to 6 kg/min.
- c and n from Sharif Table 7 (packing C2). Sharif writes Me = c (L/G)^(-n); in Braun's form NTU = c (L/G)^(1+n), so n changes sign.
- Measured T_w,o read from Sharif Fig. 14 (about +/- 0.2 C reading uncertainty).
- Inlet wet-bulb 19.1 C, back-calculated from Sharif Eq. 11 using Figs. 14 and 16 (all 10 points: 19.13 +/- 0.22 C).
- Inlet dry-bulb assumed as wet-bulb + 8 K (changes T_w,o by less than 0.05 C for offsets of 5 to 10 K).
- c and n are only measured at 0 and 0.15 wt%. Above 0.15 wt%, c follows two scenarios (linear, or saturating with the shape of Sahin's conductivity data), and n is held at its 0.15 wt% value.
- Sahin's viscosity correlation (Eq. 7) is used with the T and phi labels swapped; the printed form gives negative viscosity at 60 C.
- Zeta potential values read from Sahin Fig. 10.
- Pump penalty bounded between turbulent (mu^0.25) and laminar (mu^1) friction scaling, from Sharif's 78 W pump.
- Model assumptions: Lewis number of 1, linearised saturation enthalpy slope (C_s), uniform water distribution, no drift, steady state.

## Limitations

- Results above 0.15 wt% are extrapolations: c and n are only measured at 0 and 0.15 wt%.
- c and n are assumed independent of ambient conditions, as in standard Merkel-based practice, so results at Kuwait design conditions (T_wb = 28 C) extrapolate beyond Sharif's tests.
- Braun's model predicts supersaturated outlet air for inlet water above about 54 C, so it was only applied below 50 C.
- Fe3O4 validation error (RMSE 1.0 C, growing with L/G) comes from Sharif's fitted c-n correlation: Merkel numbers implied by his measured temperatures deviate from it by up to 56 % at high L/G.
- Stability rests on one study (Sahin et al., 2023). At 0.2 wt% and pH 6, |zeta| is within about 1 mV of the 30 mV criterion, inside the reading uncertainty, so 0.2 wt% needs pH control.
- The saturating scenario assumes tower transfer capacity rises like thermal conductivity, which was measured on well-dispersed samples; agglomeration at low pH would reduce the gain.
- COP gains depend on the cooling load relative to tower size (2 kW on Sharif's lab tower) and on fixed cycle assumptions.
- The pump penalty is an upper bound (pipe geometry not reported). Erosion, settling and magnetic deposition are not modelled.
- Evaporation concentrates the particles in the basin over time unless controlled.

## References

- Braun, J.E., Klein, S.A., Mitchell, J.W. (1989). Effectiveness models for cooling towers and cooling coils. ASHRAE Transactions 95(2).
- Nakhaee Sharif, M. et al. (2025). Case Studies in Thermal Engineering 74, 106904.
- Sahin, F. et al. (2023). Powder Technology 430, 118974.
- Bell, I.H., Wronski, J., Quoilin, S., Lemort, V. (2014). Pure and pseudo-pure fluid thermophysical property evaluation and the open-source thermophysical property library CoolProp. Industrial & Engineering Chemistry Research 53(6), 2498-2508.