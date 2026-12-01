# Rotary Flexible Link Simulation

MATLAB code and numerical results for *Vibration Suppression and Tracking Performance of a Rotary Flexible Link Manipulator under a Common Motion Deadline*.

## Requirements

Use MATLAB with Control System Toolbox. The original study used R2025b Update 3. The revision was reproduced with R2026b Update 1. The optional redesign command also requires Optimization Toolbox and Robust Control Toolbox.

## Reproduce the paper

Open this repository folder in MATLAB and run:

```matlab
deadline_simulation
plot_results
revision_simulation
```

The first two commands reproduce the original simulations and figures in `results/`. The third command reads those baseline results and writes the revision outputs to `revision_results/`. It uses fixed controller and shaper coefficients. Run the commands in this order. The generated output folders can be recreated at any time.

## Revision outputs

| Output | Contents |
|---|---|
| `table12.csv` to `table16.csv` | Numbers used in the revision tables |
| `duration_and_FIR_tradeoff.*`, `nominal_residual_windows.*` | Figures 8 and 9, in PDF and PNG |
| `fixed_realizations.json` | Nominal plant, PIDF gains, shaper coefficients and delays, and the state space matrices of both H-infinity controllers |
| `design_cases.csv`, `evaluation_cases.csv`, `stress_cases.csv` | The 27 design cases, 48 evaluation cases, and six additional scenarios |
| `case_metrics.csv`, `motion_metrics.csv` | Results by case and motion |
| `fir_design_audit.csv`, `paired_comparison.csv` | Scenario FIR objective, constraint margins, and paired results |
| `completion_sensitivity.csv`, `hinf_design_search.csv` | Completion sensitivity results and the recorded H-infinity weight search |
| `round2_numerical_results.mat` | Response histories, commands, fixed settings, and summary tables |

The `reference_outputs/` folder contains five files for inspection without MATLAB: `fixed_realizations.json`, `evaluation_cases.csv`, `case_metrics.csv`, `paired_comparison.csv`, and `fir_design_audit.csv`. Run the script to generate the complete tables, figures, and response histories listed above.

In the revision MAT file, `responses{case,configuration}` contains hub angle, flexure angle, and motor voltage in rad, rad, and V. Time and the original reference are in `M.t` and `M.reference`. Configuration order is in `names`. Cases 1 through 27 are the design cases, 28 through 75 are the separate evaluation cases, and 76 through 81 are the additional scenarios. Case 14 is the nominal design case.

To repeat the nominal FIR optimization and the H-infinity weight search, run `revision_simulation('redesign')` after the default baseline run. Its outputs are written to `revision_redesign_results/`.

## Archive

Use the version specific Zenodo DOI associated with the GitHub release when citing this code. The original baseline release is [v1.0.0 on Zenodo](https://doi.org/10.5281/zenodo.23354270).
