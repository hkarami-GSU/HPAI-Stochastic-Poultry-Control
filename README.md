# HPAI Modeling and Optimal Control in Poultry

## Repository structure

```
California/
  CA_1_WildBird_Estimation.m
  CA_2_Poultry_Estimation.m
  CA_3_Poultry_Control_All.m
  CA_4_Tables.m
  CA_w.xlsx                          # wild-bird case data
  poultry_summary_by_flocktype.xlsx  # monthly poultry cases by flock type
  Poultry by State (formated).xlsx   # farm-level records used for flock sizes

Ohio/
  OH_1_WildBird_Estimation.m
  OH_2_Poultry_Estimation.m
  OH_3_Poultry_Control_All.m
  OH_4_Tables.m
  OH_w.xlsx
  poultry_summary_by_flocktype.xlsx
  Poultry by State (formated).xlsx
```

## How to run

Set MATLAB's current folder to the state you want to run, then run the scripts **in this order**.
Each script uses files written by the one before it, so the order matters.

```
1.  Wild Bird Estimation   ->   2.  Poultry Estimation   ->   3.  Poultry Control   ->   4.  Tables
```

For California:

```matlab
cd California
CA_1_WildBird_Estimation
CA_2_Poultry_Estimation
CA_3_Poultry_Control_All
```

For Ohio, the same order with the `OH_` names:

```matlab
cd Ohio
OH_1_WildBird_Estimation
OH_2_Poultry_Estimation
OH_3_Poultry_Control_All
```

What each step hands to the next:

- Script 1 writes `wildbird_params_<STATE>.xlsx`, which scripts 2 and 3 both read.
- Script 2 writes `control_inputs.mat`, which script 3 reads. This file is large (a few hundred MB).
- Script 3 calls the tables script automatically when it finishes, so you only need to run script 4
  on its own if you want to rebuild the tables later.

Scripts 2 and 3 are the slow ones. Script 3 solves 20 sensitivity scenarios and opens a parallel
pool, so expect it to run for a while.

## Requirements

- MATLAB R2019b or newer (the figures use `tiledlayout`/`nexttile`, and the data is read with
  `readmatrix` and `readtable(...,'VariableNamingRule','preserve')`)
- Optimization Toolbox — `lsqnonlin`, `optimoptions`
- Statistics and Machine Learning Toolbox — `normrnd`, `prctile`, `quantile`
- Parallel Computing Toolbox — the fitting and control loops use `parfor` and `parpool`

## Outputs

Each script creates its own results folder inside the state folder:

| Folder | Contents |
| --- | --- |
| `Results_WildBird/` | wild-bird bootstrap figures and the saved estimation results |
| `Results_Poultry/` | poultry fit figures (incidence, cumulative, alpha, beta) and the saved estimation results |
| `Results_Control/` | one subfolder per scenario (`Lambda1_650000`, `Mu1_0.55`, ...) with the four control figures, `Scenario_Summary.csv` and the scenario `.mat` file; the sensitivity summary tables are written at the top level of this folder |

Figures are saved as vector PDFs.
