# DistillWise — Advanced Binary Distillation Study

This extension compares ideal benzene/toluene vapor–liquid equilibrium (VLE) at specified pressure, determines minimum reflux under different feed thermal conditions, and studies the engineering trade-off between theoretical stages, estimated heat duty and an illustrative annual cost proxy.

The original constant-relative-volatility model at the repository root is retained as a benchmark. This is a computational study, not an industrial process design or Aspen Plus output. Benzene/toluene is used **for simulation only**.

## Run the advanced model

From the repository root:

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -m advanced.run
.\.venv\Scripts\python.exe -m unittest discover -s advanced/tests -v
```

Outputs are generated under `advanced/outputs/`. The eight advanced tests complement the four original tests (`python -m unittest discover -s tests -v`).

## Methodology

1. **Property data:** derive ideal VLE from individual vapor pressures using the Antoine relation, with pressure in bar and temperature in kelvin. Validate the pressure against the overlapping coefficient temperature ranges; do not extrapolate.
2. **Bubble/dew points:** solve Raoult's-law bubble and dew equations numerically using bisection. Check bubble/dew inversion and component balances.
3. **Feed condition:** use q*x + (1-q)*y = zF for the feed pinch/operating-line intersection. The internal stripping flows change with q. This expression also handles saturated-liquid feed (q=1).
4. **Equilibrium contacts:** step between the VLE curve and the appropriate rectifying or stripping operating line. Include the equilibrium reboiler, exclude the total condenser, and interpolate the final fractional contact as an approximation.
5. **Design search:** bracket and bisect reflux to find the lower feasible reflux boundary for a whole-stage cap. The monotonic stage/reflux behavior is checked for the studied system; this is not a rigorous global process optimizer.
6. **Duty approximation:** estimate reboiler and condenser magnitudes from the stripping/rectifying vapor flows and an assumed 30 kJ/mol latent heat. This is not a rigorous enthalpy model.
7. **Sensitivity:** independently vary pressure, feed composition and q on a 3 × 3 × 3 grid (27 cases) at a fixed stage cap. Comparing heat duties across q does not establish net process energy savings, since feed conditioning is excluded.
8. **Screening economics:** compare stage constraints 9–25. Use an illustrative annual proxy combining estimated reboiler energy (8,000 hours/year × 0.04 USD/kWh) and 6,000 USD per equilibrium contact/year. These are assumed weights, not quotations or validated plant costs.

### Data provenance

The pure-component saturation-pressure correlations are from the NIST Chemistry WebBook, SRD 69, cited with their original experimental references as listed by NIST:

- [Benzene, Antoine parameters](https://webbook.nist.gov/cgi/cbook.cgi?ID=C71432&Mask=4&Plot=on&Type=ANTOINE) — Eon, Pommier et al. (1971); A = 4.72583, B = 1660.652, C = -1.461, 333.4–373.5 K
- [Toluene, phase change data / Antoine parameters](https://webbook.nist.gov/cgi/cbook.cgi?ID=C108883&Mask=1E) — Willingham et al. (1945); A = 4.07827, B = 1343.943, C = -53.773, 308.52–384.66 K

The engineering model assumes ideal liquid and vapor phases (Raoult's law) and constant molar overflow. The correlations are **pure-component data**, not measured mixture VLE. The temperature interval for the example at 0.65 bar is approximately 339.48–368.86 K, within both stated coefficient ranges. No experimental mixture measurements or licensed simulator results were included.

## Reproduced result — design basis

Feed 100 kmol/h, 45 mol% benzene, saturated liquid (q=1); distillate/bottoms targets 95 and 5 mol% benzene; 0.65 bar, 18 equilibrium-contact cap. Baseline is twice minimum reflux.

| Quantity | Baseline | Stage-constrained case |
|---|---:|---:|
| Reflux ratio | 2.3331 | 1.2455 |
| Rounded theoretical contacts | 10 | 18 |
| Estimated reboiler duty | 1,234.48 kW | 831.66 kW |
| Distillate flow (kmol/h) | 44.44 | 44.44 |
| Distillate target | 95 mol% | 95 mol% |

The **32.63% lower estimated reboiler duty** is relative to this illustrative baseline. It requires 18 rather than 10 theoretical contacts. The lower feasible reflux lies near the stage boundary and does not include design margin, tray efficiency, or uncertainty allowances. The annual proxy has its minimum at 16 contacts among the specified candidates under the assumed cost weights; it is not a plant cost optimum.

![Variable VLE and stage stepping](outputs/vle_and_stages.svg)

![Stage duty and screening cost curves](outputs/stage_tradeoff.svg)

## Outputs

- `outputs/summary.json`: full assumptions, selected case, results and limitations
- `outputs/vle_curve.csv`: 101 VLE points and temperature-dependent relative volatility
- `outputs/stage_cost_study.csv`: 17 stage-cap alternatives and cost proxy
- `outputs/scenario_sensitivity.csv`: 27 pressure/feed composition/feed quality scenarios
- `outputs/vle_and_stages.svg` and `outputs/stage_tradeoff.svg`: reproducible figures
- `tests/test_advanced.py`: eight numerical checks

## Personal learning experiments

1. Change the stage cap to 14 and rerun; explain the higher energy requirement.
2. Compare q=0.6, 1 and 1.2. Derive both internal material balances; explain why reboiler and condenser vapor rates are different.
3. Explain why ideal Raoult-law VLE is a stronger model than a fixed alpha, and what non-ideality or pressure drop would require.
4. Add a design margin and uncertainty study for the design stage cap; record your own results in an experiment log.
5. Compare the model with a separately completed Aspen Plus or independently sourced mixture-VLE calculation. Use verified thermodynamic/enthalpy data and cite your references.

## Limitations and provenance

No activity-coefficient model, real vapor-phase corrections, tray hydraulics, heat losses, actual feed-conditioning or enthalpy balance, shell/pressure profile, control system, or mechanical design is included. No real chemical handling is needed. This educational extension was created with ChatGPT assistance, and preserves the original project and its attribution. Any CV description should reflect actual personal study and contributions; do not claim Aspen Plus or measured industrial savings without completing and documenting that work.
