# Benzene–Toluene Distillation: VLE and Stage-Constrained Reflux Study

## Abstract

The extended model evaluates ideal benzene–toluene distillation using temperature-dependent pure-component vapor pressures. The objective is to estimate the minimum reboiler duty within a specified equilibrium-stage limit and assess sensitivity to pressure, feed composition and feed thermal condition. An illustrative screening-cost proxy quantifies the trade-off between heat duty and theoretical stage count.

## 1. Design basis

| Variable | Reference case |
|---|---:|
| Pressure | 0.65 bar |
| Feed flow | 100 kmol/h |
| Feed benzene fraction | 0.45 |
| Distillate benzene target | 0.95 |
| Bottoms benzene target | 0.05 |
| Feed quality, q | 1.0 |
| Representative latent heat | 30 kJ/mol (assumed) |
| Maximum equilibrium contacts | 18 |

The baseline reflux ratio is twice the calculated minimum reflux ratio. The equilibrium reboiler counts as a contact; the total condenser does not.

## 2. Thermodynamic model

The ideal-mixture VLE calculation uses the Antoine saturation-pressure relation,

`log10(Psat) = A − B/(T + C)`,

with pressure in bar and temperature in kelvin. Bubble and dew points are found by bisection of the Raoult-law equations. Correlation ranges are checked before evaluation; no extrapolation is used.

### Pure-component property data

| Compound | A | B | C | Valid temperature (K) |
|---|---:|---:|---:|---:|
| Benzene | 4.72583 | 1660.652 | -1.461 | 333.4–373.5 |
| Toluene | 4.07827 | 1343.943 | -53.773 | 308.52–384.66 |

Sources: NIST Chemistry WebBook, SRD 69 — [benzene Antoine parameters](https://webbook.nist.gov/cgi/cbook.cgi?ID=C71432&Mask=4&Plot=on&Type=ANTOINE), Eon, Pommier et al. (1971); [toluene phase-change data](https://webbook.nist.gov/cgi/cbook.cgi?ID=C108883&Mask=1E), Willingham et al. (1945). These are pure-component correlations, not measured mixture VLE. The reference-case bubble/dew temperature interval is approximately 339.48–368.86 K.

## 3. Numerical formulation

- **Overall and component balances:** determine distillate and bottoms flow from feed and specified composition targets.
- **Feed condition:** the feed pinch satisfies `q*x + (1 - q)*y = zF`. Rectifying and stripping flows follow constant molar overflow.
- **Stage construction:** McCabe–Thiele stepping alternates between the equilibrium curve and operating lines. The final fractional contact is estimated by interpolation and rounded up for constraint evaluation.
- **Reflux constraint:** bracket and bisect the reflux ratio to find the lower feasible boundary for each stage cap.
- **Duty estimation:** use the stripping and rectifying vapor flows with a representative latent heat to estimate reboiler and condenser duty magnitudes.
- **Screening economics:** evaluate the assumed annual reboiler energy cost plus a per-contact annual cost proxy, using 8,000 operating hours/year, 0.04 USD/kWh and 6,000 USD/contact/year. These values are illustrative weights rather than equipment quotations or actual operating costs.

## 4. Reference-case results

| Quantity | Twice-minimum-reflux baseline | Stage-constrained case |
|---|---:|---:|
| Reflux ratio | 2.3331 | 1.2455 |
| Rounded equilibrium contacts | 10 | 18 |
| Estimated reboiler duty | 1,234.48 kW | 831.66 kW |
| Distillate flow | 44.44 kmol/h | 44.44 kmol/h |
| Distillate target | 95 mol% | 95 mol% |

The constrained case gives a **32.63% reduction in estimated reboiler duty** relative to the reference baseline. The energy reduction is obtained by accepting additional equilibrium stages. Operation at the mathematical stage boundary does not provide design margin.

![Equilibrium-stage construction and T–x–y curves](outputs/vle_and_stages.svg)

## 5. Sensitivity and screening-cost analysis

The scenario matrix covers three pressures (0.60, 0.65, 0.70 bar), three feed benzene fractions (0.35, 0.45, 0.55) and three feed qualities (0.60, 1.0, 1.2), yielding 27 combinations. The stage constraint is maintained at 18 contacts. Changes in q alter the rectifying and stripping vapor loads; the calculations exclude feed conditioning, so variation in column duties does not establish total process energy savings.

The stage-cap study examines 17 alternatives, from 9 to 25 theoretical contacts. Under the stated economic proxy, the minimum occurs at a cap of 16 contacts. This is a comparative screening result rather than a validated total annual cost calculation.

![Stage count, heat duty and screening-cost curves](outputs/stage_tradeoff.svg)

### Recorded outputs

| File | Description |
|---|---|
| [`summary.json`](outputs/summary.json) | Model inputs, reference and selected cases |
| [`vle_curve.csv`](outputs/vle_curve.csv) | 101 equilibrium points and relative volatilities |
| [`stage_cost_study.csv`](outputs/stage_cost_study.csv) | Results for all 17 stage caps |
| [`scenario_sensitivity.csv`](outputs/scenario_sensitivity.csv) | Results for all 27 scenarios |

## 6. Numerical verification

The eight extended tests cover bubble/dew inversion, property-range validation, overall/component material balances, feed-condition/internal-flow consistency, regression against the constant-alpha benchmark, feasible reflux boundary, stage/duty trade-offs and feed-quality effects on vapor loads.

Reproduce the study from the repository root:

```bash
python -m advanced.run
python -m unittest discover -s advanced/tests -v
```

## 7. Model limitations

The model assumes ideal liquid and vapor phases, constant pressure, constant molar overflow and a representative latent heat. It does not include activity coefficients, rigorous enthalpy balances, tray hydraulics or efficiency, pressure losses, actual feed-conditioning requirements, detailed capital costs or mechanical design. No industrial data, experimental validation or Aspen Plus simulation is represented.

**Development note:** AI-assisted computational implementation and documentation. All reported values are generated by the included reproducible numerical studies and the stated assumptions.
