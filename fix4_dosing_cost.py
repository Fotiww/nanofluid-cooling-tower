"""
Fix 4 (main comments #6 and #9): nanoparticle losses, dosing rate, CO2 and cost.

Evaporation carries no particles, so they concentrate in the basin. They leave with
blowdown and drift, and some deposit on the fill (rate unknown, swept as a multiple
of the blowdown + drift loss). Fe3O4 is magnetic, so part of the blowdown can be
recovered with a magnetic separator (swept).

  m_np = x_np (m_B + m_D) (1 + f_dep) (1 - f_rec)

Annual electricity saved comes from the coupled Kuwait design point (fix2), treated
as a constant-load estimate. All prices and the grid factor are assumptions; change
them here.
"""
import numpy as np
import fix2_system_cop as f2
from fix1_refit_cn import CN_MAIN

# assumptions
hours = 3000               # h/yr at design load
EF_grid = 0.70             # kg CO2/kWh, oil/gas-fired grid; check against IEA emission factors for Kuwait
price_np = (85, 200, 300)  # USD/kg Fe3O4 nanopowder, bulk supplier quotes (low, base, high)
price_elec = 0.10          # USD/kWh, generation cost (Kuwait tariff is heavily subsidised)
price_water = 2.0          # USD/m3 make-up water
cost_pH = 20.0             # USD/yr, pH control chemicals (assumed)
x_np = 0.0015              # 0.15 wt%
CoC_list = [3, 4, 6, 10]
drift_list = [1e-5, 2e-3]  # 0.001% with drift eliminators, 0.2% without
f_dep_list = [0, 1, 3]     # deposition as a multiple of blowdown + drift loss
f_rec_list = [0, 0.9, 0.99]

amb = f2.climates["Kuwait design"]
f2.m_w = 4 / 60
f2.Q_dot_L = 2.0


def point(CoC, drift):
    f2.CoC, f2.drift_frac = CoC, drift
    rw = f2.coupled(*CN_MAIN["water"], 0.0, amb["T_wb"], amb["T_db"])
    rn = f2.coupled(*CN_MAIN["Fe3O4 0.15%"], 0.15, amb["T_wb"], amb["T_db"])
    return rw, rn


if __name__ == "__main__":
    rw, rn = point(4, 1e-5)
    dW = rw["W_sys"] - rn["W_sys"]                     # kW
    kWh = dW * hours
    print(f"Kuwait design, 2 kW load, {hours} h/yr")
    print(f"  W_sys water {rw['W_sys'] * 1000:.0f} W, nanofluid {rn['W_sys'] * 1000:.0f} W, saved {dW * 1000:.0f} W")
    print(f"  electricity saved {kWh:.0f} kWh/yr, CO2 saved {kWh * EF_grid:.0f} kg/yr, "
          f"value {kWh * price_elec:.0f} USD/yr at {price_elec} USD/kWh")
    dm = (rn["m_makeup"] - rw["m_makeup"]) * 3600 * hours / 1000      # m3/yr
    print(f"  extra make-up water {dm:+.2f} m3/yr ({dm * price_water:+.1f} USD/yr)")
    inv = x_np * f2.m_w * 600                         # rough inventory, 10 min of circulation
    print(f"  initial charge (about 10 min of circulating water, assumed): {inv * 1000:.0f} g")

    print("\ndosing rate [g/h] = x_np (m_B + m_D)(1 + f_dep), no recovery")
    print("  CoC  drift     m_B[g/s]  f_dep=0   f_dep=1   f_dep=3")
    for CoC in CoC_list:
        for drift in drift_list:
            _, r = point(CoC, drift)
            loss = x_np * (r["m_B"] + r["m_D"]) * 3600 * 1000      # g/h
            print(f"  {CoC:3d}  {drift * 100:5.3f}%   {r['m_B'] * 1000:5.2f}     "
                  + "  ".join(f"{loss * (1 + fd):7.2f}" for fd in f_dep_list))

    print(f"\nannual balance at CoC 4, drift 0.001%, f_dep 0 (USD/yr)")
    print("  recovery   Fe3O4 [kg/yr]   Fe3O4 cost (low/base/high)    net (base) = savings - np - pH - water")
    base_loss = x_np * (rn["m_B"] + rn["m_D"]) * 3600 * hours          # kg/yr
    for f_rec in f_rec_list:
        kg = base_loss * (1 - f_rec)
        cost = [kg * p for p in price_np]
        net = kWh * price_elec - cost[1] - cost_pH - dm * price_water
        print(f"  {f_rec * 100:4.0f}%      {kg:6.2f}          {cost[0]:6.0f}/{cost[1]:6.0f}/{cost[2]:6.0f}            {net:+7.0f}")
    f_be = 1 - (kWh * price_elec - cost_pH - dm * price_water) / (base_loss * price_np[1])
    print(f"  break-even magnetic recovery of the blowdown particles: {100 * f_be:.1f}% (base price)")