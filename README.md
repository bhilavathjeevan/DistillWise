# DistillWise — Binary Distillation and Energy Optimization

DistillWise is a Python-based computational study of binary distillation. It investigates the relationship between reflux ratio, equilibrium stage count and reboiler energy demand under specified product-composition constraints. The repository contains a constant-relative-volatility benchmark and an extended benzene–toluene model using temperature-dependent vapor pressures.

## Results at a glance

| Parameter | Constant-alpha benchmark | Benzene–toluene study |
|---|---:|---:|
| Feed flow | 100 kmol/h | 100 kmol/h |
| Feed light-component fraction | 0.45 | 0.45 |
| Distillate / bottoms target | 0.95 / 0.05 | 0.95 / 0.05 |
| Feed condition | Saturated liquid | Saturated liquid |
| Minimum reflux ratio | 1.3521 | 1.1665 |
| Baseline reflux ratio | 2.7042 | 2.3331 |
| Selected reflux ratio | 1.4904 | 1.2455 |
| Theoretical contacts, baseline → selected | 11 → 18 | 10 → 18 |
| Baseline estimated reboiler duty | 1,371.92 kW | 1,234.48 kW |
| Selected estimated reboiler duty | 922.37 kW | 831.66 kW |
| Estimated duty reduction | 32.77% | 32.63% |

Each reduction is relative to its corresponding twice-minimum-reflux baseline. Both models use an 18-contact constraint and an assumed representative latent heat of 30 kJ/mol. The lower duty requires additional equilibrium contacts; it does not represent measured plant savings.

## 1. Model formulation

The benchmark combines total and component material balances, constant-alpha vapor–liquid equilibrium, the McCabe–Thiele operating lines and stage construction. A reflux sweep over 110 candidate values identifies the lowest estimated duty satisfying the stage constraint.

The extended model replaces constant relative volatility with ideal Raoult-law VLE calculated from NIST Antoine vapor-pressure correlations for benzene and toluene. Bubble and dew temperatures are solved numerically; feed quality enters the rectifying and stripping flow balances. The study includes 101 VLE points, 27 pressure/composition/feed-quality scenarios and 17 stage constraints. A stage-count/energy screening-cost proxy is also evaluated.

![Benzene–toluene VLE and stage construction](advanced/outputs/vle_and_stages.svg)

![Energy and stage screening trade-off](advanced/outputs/stage_tradeoff.svg)

Full equations, property sources, input assumptions and sensitivity results are documented in [the extended study](advanced/README.md).

## 2. Repository structure

| Path | Contents |
|---|---|
| `src/column.py` | Constant-relative-volatility equilibrium-stage model |
| `config.json` | Benchmark design basis |
| `run.py` | Benchmark reflux sweep and report generation |
| [`outputs/`](outputs/) | Benchmark numerical results, plots and HTML report |
| `advanced/model.py` | Raoult-law VLE, feed-quality balances and reflux search |
| `advanced/config.json` | Extended study design basis and sensitivity grid |
| `advanced/run.py` | VLE, scenario and stage-cost analyses |
| [`advanced/outputs/`](advanced/outputs/) | Extended study results, tables and figures |
| `tests/`, `advanced/tests/` | Numerical verification tests |

## 3. Reproduction

Python 3.10 or later is required. From the repository root:

```bash
python -m pip install -r requirements.txt
python run.py
python -m advanced.run
python -m unittest discover -s tests -v
python -m unittest discover -s advanced/tests -v
```

The benchmark generates `outputs/results.json`, `reflux_sweep.csv`, plots and `report.html`. The extended study generates the tables and figures under `advanced/outputs/`. All twelve numerical tests cover component balances, equilibrium inversion, reflux behavior, internal-flow balances, property-range checks and feasible-stage bounds.

## 4. Scope and limitations

Both models are equilibrium-stage screening calculations with constant molar overflow. The benchmark uses an assumed constant relative volatility; the extended study uses published pure-component vapor pressures and assumes ideal mixture behavior. Heat duties use a representative latent heat rather than a rigorous enthalpy balance. Tray efficiency, hydraulics, pressure drop, feed-conditioning costs and detailed equipment economics are excluded. The results are computational, not laboratory measurements or Aspen Plus outputs.

**Development note:** AI-assisted implementation and documentation; property sources and model assumptions are documented with the numerical results.
