# DistillWise — Binary Distillation and Energy Optimization

## Advanced study (v2)

The [advanced model](advanced/README.md) uses **temperature-dependent ideal benzene/toluene VLE with published NIST Antoine coefficients**, feed-quality balances, stage-constrained reflux search, and an illustrative annual screening-cost proxy. It includes 27 sensitivity scenarios, 17 stage-cap alternatives, 101 equilibrium points and eight new numerical tests.

For the specified 0.65 bar, saturated-liquid design basis, the model estimates 831.66 kW reboiler duty versus 1,234.48 kW at twice minimum reflux (32.63% lower, with 18 rather than 10 theoretical contacts). These are approximate simulation results, not Aspen Plus or experimental data. [Technical notes, assumptions and results](advanced/README.md).

![Advanced VLE and stage construction](advanced/outputs/vle_and_stages.svg)

The rest of this README describes the original constant-alpha benchmark, retained unchanged for comparison.


A reproducible, preliminary computational engineering study for Chemical Engineering students. The objective is to find the minimum estimated reboiler duty within a specified theoretical-stage cap, for an illustrative ideal binary separation.

This is a **Python McCabe–Thiele model**, not an Aspen Plus project file. The package includes an Aspen Plus replication guide so you can perform and document a separate rigorous simulation if you have access to a licensed copy.

## Run on Windows (PowerShell)

Extract the ZIP, open the extracted DistillWise folder in VS Code, and open a terminal. Use Python 3.10 or later.

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe run.py
.\.venv\Scripts\python.exe -m unittest discover -s tests -v
```

If Python is installed via the Windows launcher, use `py -3 -m venv .venv` for the first command. No virtual environment activation is needed. On Linux/macOS, use `.venv/bin/python` for subsequent commands.

Open **outputs/report.html** in any browser. The saved report and plots are already included, so you can inspect them without installing Python. Change `config.json` to run new scenarios.

## Design basis (illustrative, not plant data)

| Input | Value |
|---|---:|
| Feed flow | 100 kmol/h |
| Light component mole fraction, zF | 0.45 |
| Distillate target, xD | 0.95 |
| Bottoms target, xB | 0.05 |
| Feed quality, q | 1 (saturated liquid) |
| Relative volatility, alpha | 2.4 (constant, assumed) |
| Representative latent heat | 30 kJ/mol (assumed) |
| Max equilibrium contacts | 18 |
| Baseline reflux | 2 times minimum reflux |

No specific chemical mixture or pressure is claimed for this simplified model. The assumed alpha and latent heat are for a teaching scenario. For a real binary system, use actual VLE and enthalpy data.

## Calculations to understand

1. **Total and component balance:** F = D + B and F zF = D xD + B xB.
2. **Ideal relative-volatility equilibrium:** y = alpha x / [1 + (alpha - 1)x].
3. **Minimum reflux, saturated-liquid feed:** q-line is x = zF. The rectifying line at minimum reflux passes through (xD, xD) and the equilibrium point at x = zF.
4. **Rectifying operating line:** y = [R/(R+1)]x + xD/(R+1).
5. **Stripping operating line:** passes through the q-line intersection with the rectifying line and (xB, xB).
6. **Theoretical stages:** step horizontally to equilibrium, then vertically to the appropriate operating line, switching at the feed line. The final contact is interpolated approximately and rounded up for the constraint. Total condenser is excluded; the equilibrium reboiler is included.
7. **Duty approximation:** saturated-liquid feed/constant molar overflow gives internal vapor flow V = (R+1)D. Estimate duty using V times the representative latent heat and convert kJ/h to kW. Both condenser/reboiler duty magnitudes are approximated as equal.
8. **Fenske total-reflux lower bound:** ln[(xD/(1-xD)) × ((1-xB)/xB)] / ln(alpha).
9. **Grid search:** evaluate reflux ratios from 1.03 to 3.0 times Rmin. Select the lowest estimated duty meeting the stage cap; this is not a continuous optimizer or a total plant-cost optimum.

## Actual included model results

| Parameter | Baseline | Grid-selected case |
|---|---:|---:|
| Reflux ratio | 2.704 | 1.490 |
| Theoretical contacts, rounded up | 11 | 18 |
| Estimated reboiler duty | 1,371.92 kW | 922.37 kW |
| Distillate light-component fraction | 0.95 | 0.95 |
| Distillate flow | 44.44 kmol/h | 44.44 kmol/h |

The estimated duty decreases by **32.77%** against the arbitrary 2 Rmin baseline. This trade-off requires more equilibrium stages; it is NOT an experimentally measured saving, a cost-optimal plant design, or a validated Aspen result. The selected case is based on 110 sampled reflux ratios. 106 satisfy the stage cap. A four-test suite verifies mass balance, equilibrium inversion, reflux/stage trade-offs and invalid reflux handling.

## Files

- `src/column.py`: calculation functions and model
- `config.json`: editable design basis
- `run.py`: parameter sweep, reporting and plotting
- `outputs/results.json`: actual model outputs and limitations
- `outputs/reflux_sweep.csv`: all tested reflux ratios
- `outputs/mccabe_thiele.png`: diagram for the selected operating point
- `outputs/reflux_tradeoff.png`: stage/duty trade-off
- `outputs/report.html`: standalone visual report
- `tests/test_column.py`: automated tests
- `ASPEN_REPLICATION_GUIDE.md`: next step for a genuine process-simulation case

## Learn it and make it your own

1. Calculate D and B by hand; verify the component balance.
2. Draw an equilibrium curve and reproduce a few steps on paper.
3. Change the stage cap to 12 or 15 and rerun the project. Explain why the result changes.
4. Study a different feed composition or relative volatility using your own justification. Add an input scenario and a test.
5. Complete the Aspen replication separately if licensed access is available; use a real binary mixture, validated thermodynamic model, and measured simulator results for comparison.
6. Preserve your own changes and experiment notes. Mention only the work you completed and can explain.

## Interview questions

- Why is minimum reflux associated with a pinch and an infinite number of equilibrium contacts?
- Why does higher reflux reduce required theoretical stages but increase energy duty?
- What is q? Why does a saturated-liquid feed produce a vertical q-line?
- Explain the difference between McCabe–Thiele, Fenske and a rigorous equilibrium-stage simulator.
- Why is the reboiler duty formula approximate? What changes for non-ideal mixtures?
- What extra variables would be required to optimize total annual cost?

## Future placement extensions

Rigorous non-ideal VLE and enthalpy, pressure profiles, tray efficiency, feed quality, column hydraulics, heat integration, and total annual cost optimization. Any real equipment design should be reviewed by qualified engineers and use validated property and safety data.

## Provenance

This educational working scaffold was generated with ChatGPT assistance. All input values are explicitly assumed; no industrial dataset or commercial-simulator output is included. Do not claim independent authorship or completed Aspen Plus work without performing and understanding the corresponding work yourself.
