# Optimal Control of Stochastic HPAI Dynamics in Poultry

This repository contains the MATLAB code of our HPAI model in poultry, for California and Ohio. For each state, we first fit the wild-bird model. Then, we fit the poultry model and solve the optimal control problems.

## Repository structure

```
California/
  Step1_Wildbird_CA.m
  Step2_Poultry_CA.m
  Step3_Control_CA.m
  Step4_Tables_CA.m
  plotplot_poultry.m                 # redraws the poultry figures from the saved results
  CA_w.xlsx                          # wild-bird case data
  poultry_summary_by_flocktype.xlsx  # monthly poultry cases by flock type
  Poultry by State (formated).xlsx   # farm-level records used for flock sizes

Ohio/
  Step1_Wildbird_OH.m
  Step2_Poultry_OH.m
  Step3_Control_OH.m
  Step4_Tables_OH.m
  plotplot_poultry.m
  plotplot_wildbird.m                # redraws the wild-bird figures after step 2
  OH_w.xlsx
  poultry_summary_by_flocktype.xlsx
  Poultry by State (formated).xlsx
```

## How to run

First, set the current folder of MATLAB to the state that you want to run. Then, run the scripts **in this order**. Each script uses the files written by the script before it. So, the order is important.

```
1.  Step1_Wildbird   ->   2.  Step2_Poultry   ->   3.  Step3_Control   ->   4.  Step4_Tables
```

For California:

```matlab
cd California
Step1_Wildbird_CA
Step2_Poultry_CA
Step3_Control_CA
```

For Ohio, the order is the same and the names end with `_OH`:

```matlab
cd Ohio
Step1_Wildbird_OH
Step2_Poultry_OH
Step3_Control_OH
```

Each step gives the following to the next steps:

- Step 1 writes `wildbird_params_<STATE>.xlsx`. Steps 2 and 3 read this file.
- Step 2 writes `control_inputs.mat`. Step 3 reads this file. It is a large file (a few hundred MB).
- For Ohio, step 1 estimates 110 wild-bird parameter sets. Step 2 keeps the first 100 sets with an acceptable poultry fit. Then, it writes `wildbird_params_OH.xlsx` again with these 100 sets. So, if you want to run step 2 again, run step 1 first.
- Step 3 runs the tables script automatically at the end. So, you need to run `Step4_Tables` yourself only if you want to make the tables again later.

The script `plotplot_poultry` draws the poultry figures again from the saved results of step 2. For Ohio, `plotplot_wildbird` draws the wild-bird figures again for the 100 parameter sets that step 2 keeps. Run it after step 2.

## Requirements

- MATLAB R2020b or newer. We ran the code with R2024a and R2024b. The fits use `lsqnonlin` with the Levenberg-Marquardt algorithm and bounds. The figures use `tiledlayout` and `nexttile`. The data is read with `readmatrix` and `readtable(...,'VariableNamingRule','preserve')`.
- Optimization Toolbox: `lsqnonlin`, `optimoptions`
- Statistics and Machine Learning Toolbox: `normrnd`, `prctile`, `quantile`
- Parallel Computing Toolbox: `parfor` and `parpool`, which we use in the fitting and control loops

## Outputs

Steps 1 to 3 save their results in the following folders, inside the folder of the state:

| Folder | Contents |
| --- | --- |
| `Results_WildBird/` | wild-bird bootstrap figures and the saved estimation results |
| `Results_Poultry/` | poultry fit figures (incidence, cumulative, alpha, beta) and the saved estimation results |
| `Results_Control/` | one subfolder for each scenario (`Lambda1_700000`, `Mu1_0.55`, ...) with the four control figures, `Scenario_Summary.csv` and the `.mat` file of the scenario. The summary tables of the sensitivity analysis are at the top level of this folder |

All figures are saved as vector PDF files.

## Run time

`Step2_Poultry` and `Step3_Control` take a long time to run. Step 2 fits the poultry model to 100 noisy data sets (110 for Ohio), with up to 3000 iterations for each fit (5000 for Ohio). Step 3 solves 75 optimal control problems for each state. In these problems, each gradient step uses all 100 parameter sets.

Both steps run in parallel. We ran them on a cluster with about 100 cores, where each step takes about two hours or less. On a laptop, step 2 can take several days and step 3 can take several hours. So, we recommend running these two steps on a cluster.
