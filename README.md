# FishingBan

This repository contains the MATLAB code and input workbooks used for the manuscript **"Fishing ban rebuilds food-web structure but fails to restore ecosystem functioning in a large shallow lake"**. The workflow implements a food-web ODE model for a large shallow lake, generates and screens feasible parameter sets, simulates the fishing-ban trajectory, optimizes water-quality-oriented fishing strategies, and compares alternative management scenarios.

## Directory Structure

```text
FishingBan/
├── 01_initial_state_main3/
├── 02_fishing_ban_main1/
├── 03_water_quality_optimization/
└── 04_scenario_simulation_main_scenario/
```

| Directory | Purpose | Main scripts |
| --- | --- | --- |
| `01_initial_state_main3` | Builds the initial parameter pool, calibrates fishing mortality for each parameter set, and screens parameter sets that remain numerically feasible in long-term simulations. | `main3_parallel5.m`, `main3.m` |
| `02_fishing_ban_main1` | Runs the formal long-term fishing-ban simulation using the screened parameter pool from stage 1. | `main1_fishing365_then_ban.m` |
| `03_water_quality_optimization` | Optimizes fishing strategies for the best-fit or ensemble parameter sets using water transparency/light attenuation objectives. | `main_Optimize_BestFit_Model.m`, `run_ensemble_optimization_parallel5.m` |
| `04_scenario_simulation_main_scenario` | Runs S0-S5 management scenario comparisons and mechanism-decomposition analyses. | `main_scenario_analysis.m`, `run_ensemble_simulations_parallel5.m`, `figure_kd_timeseries_decomposition.m` |

## Requirements

- MATLAB
- Optimization Toolbox: required by `fmincon`
- Parallel Computing Toolbox: required by `parpool` and `parfor` in parallel scripts
- Input Excel files in the first three model directories:
  - `biomass_weight_fishing_mortality.xlsx`
  - `diet_composition_12.xlsx`

The biomass workbook is a merged input file: biomass and body-weight ranges come from the previous adjusted biomass workbook, while fishing mortality values come from the previous fishing-mortality workbook.

## Recommended Workflow

Run each stage from its own directory in MATLAB so local helper functions are resolved correctly.

### 1. Build the initial parameter pool

```matlab
cd('01_initial_state_main3')
run('main3_parallel5.m')
```

Main expected output:

- `Successful_Parameters_parallel5.mat`
- `AllBout_parallel5.mat`
- `tvectorout_parallel5.mat`
- `dataBS_parallel5.mat`
- `dataBIO_parallel5.mat`
- `dataTOP_parallel5.mat`
- `Observed_vs_Modelled_Biomass_Combined_EN_parallel5.png`

`main3_parallel5.m` currently uses `Nmax = 5` and 5 parallel workers. Increase `Nmax` before a full production run.

### 2. Run the formal fishing-ban simulation

```matlab
cd('../02_fishing_ban_main1')
run('main1_fishing365_then_ban.m')
```

This script reads `../01_initial_state_main3/Successful_Parameters_parallel5.mat` by default and runs a long-term simulation with historical fishing in the first 365 days, followed by a fishing ban.

Main expected output:

- `AllBout_parallel5.mat`
- `tvectorout_parallel5.mat`
- `dataTTL_parallel5.mat`
- `dataBS_parallel5.mat`
- `dataBIO_parallel5.mat`
- `dataTOP_parallel5.mat`
- `NoFishing_Metadata_parallel5.mat`

### 3. Optimize water-quality-oriented fishing strategy

For one best-fit parameter set:

```matlab
cd('../03_water_quality_optimization')
run('main_Optimize_BestFit_Model.m')
```

For ensemble optimization:

```matlab
run('run_ensemble_optimization_parallel5.m')
```

The optimization scripts first look for `Successful_Parameters_parallel5.mat` in the current directory. If it is not present, they fall back to `../01_initial_state_main3/Successful_Parameters_parallel5.mat`.

Main expected output:

- `BestFit_Optimization_Result_10yr_parallel5/BestFit_Optimization_Result_With_10yr_Simulation.mat`
- `BestFit_Optimization_Figures/*.png`
- `Ensemble_Optimization_Results/ensemble_optimal_strategies_parallel5_workers5.mat`

### 4. Run scenario comparison and mechanism analysis

```matlab
cd('../04_scenario_simulation_main_scenario')
run('main_scenario_analysis.m')
run('run_ensemble_simulations_parallel5.m')
figure_kd_timeseries_decomposition
```

Main expected output:

- `Scenario_Comparison_Figures_Final_Polished/*.png`
- `Scenario_Comparison_Figures_Final_Polished/All_Scenario_Results.mat`
- `Ensemble_Simulation_Results/ensemble_simulation_results_parallel5.mat`
- `Mechanism_Chain_Analysis/*.png`

## Scenario Definitions

The scenario scripts compare six management strategies:

- `S0`: No fishing
- `S1`: Historical fishing
- `S2`: Carnivorous fish-targeted fishing
- `S3`: Benthivorous fish-targeted fishing
- `S4`: Commercial fish-targeted fishing
- `S5`: Transparency-optimized fishing

## Notes

- Result `.mat` files are not currently present in this workspace. Run the stages in order to generate them.
- Many scripts are self-contained per directory and include local copies of model helper functions. Prefer running scripts from their own folders rather than from the project root.
- Parallel scripts open a MATLAB parallel pool with 5 workers by default.
