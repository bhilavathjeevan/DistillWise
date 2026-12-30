# Optional Aspen Plus replication (not yet performed)

This document is a study workflow, not an Aspen Plus run or a native .bkp file. Menu names and specifications may vary by Aspen version. You need a licensed installation or authorized academic access.

## 1. Define a separate real-mixture case

For a common non-ideal-versus-ideal comparison exercise, choose a well-characterized binary system such as benzene/toluene *for simulation only*. Do not handle laboratory chemicals for this project. Check the applicable vapor-liquid equilibrium and property data and select a validated property method; for a low-pressure near-ideal binary, evaluate whether an ideal liquid/vapor treatment is adequate. Real relative volatility and latent heat vary with temperature and composition.

Use this Python model as the conceptual benchmark, not as a claim that the real mixture has exactly alpha = 2.4 or latent heat = 30 kJ/mol.

## 2. Establish the design basis

- Feed total flow: 100 kmol/h
- Light component feed mole fraction: 0.45
- Light component distillate target: 0.95
- Light component bottoms target: 0.05
- Feed condition: saturated liquid at a specified operating pressure (calculate bubble-point temperature in the chosen property model)
- Total condenser and equilibrium reboiler; record pressure, pressure drop assumption and stage-number convention

The material-balance distillate flow is approximately 44.44 kmol/h when both targets are achieved exactly. Aspen's temperature, duty and stages may differ from the illustrative Python example.

## 3. Shortcut and rigorous simulation

1. Add and verify components and property method.
2. Build a feed stream and a shortcut distillation block (e.g., DSTWU if supported) to estimate minimum reflux, stage count and feed location. Specify light/heavy key recoveries consistently with mass balance.
3. Switch to a rigorous multistage column (e.g., RadFrac if supported), using a feed stage and stage count from the shortcut result. Confirm whether the total condenser counts in the simulator's stage numbering.
4. For a specified stage count, use distillate flow and reflux ratio as independent operating specifications. Adjust reflux or use a supported design-specification/vary function to meet the distillate purity target; check bottoms purity and component balances.
5. Check model convergence, temperature profile, stream composition, estimated condenser/reboiler duty and mass/energy balances. Record both purity targets and whether they are achieved.
6. Repeat across stage counts or reflux values within feasible conditions. Select the lowest reported duty meeting the same purity constraint and stage cap; document the baseline explicitly.
7. Save the model file, stream table, sensitivity output, assumptions and a brief discussion of the differences from the constant-alpha model.

## 4. What to include in the CV

Only after you complete the Aspen simulation, you may mention Aspen Plus, the exact number of trials and the actual duty reduction under the stated comparison. Until then, list the Python McCabe–Thiele model instead.
