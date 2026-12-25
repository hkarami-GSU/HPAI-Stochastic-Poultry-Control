clc; clear; close all;
format long
warning('off', 'all')

project_dir = fileparts(mfilename('fullpath'));
results_dir = fullfile(project_dir,'Results_Poultry');
if ~exist(results_dir,'dir')
    mkdir(results_dir);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Configuration
noise_level_incidence = 0.15;   
noise_level_cumulative = 0.05; 
n = 2;
delta_l_min = 1/12;
delta_l_max = 1/6;
delta_b_min = 1/3;
delta_b_max = 1;
phi_range = [30/7, 30/2];   % phi ~ U(30/7, 30/2): 2-7 day delay before culling
NumCurves = 100;
MaxCurves = 110;
cumulative_downweight = 1;

weight_type = 'Auto';  % 'Auto' or 'Manual'

weight_incidence_l_manual = 5;
weight_incidence_b_manual = 5;
weight_cumulative_l_manual = 2;
weight_cumulative_b_manual = 2;

%[alpha_ll; alpha_nl; alpha_ln; alpha_nn]
alpha0 = [6; 0.5; 200; 1.5];   
haar_max_level_target = 5;


lb_beta = 0;
ub_beta = Inf;
% lb_alpha = [0;0;0;0]; 
lb_alpha = [0.001; 0.001; 0.001; 0.001];
ub_alpha = [Inf; Inf; Inf; Inf];

A1 = 254740400;
A2 = 377152800;
N_w = (A1+A2)/2;
Np = [140;11785];
options = optimoptions('lsqnonlin', ...
'Algorithm', 'levenberg-marquardt', ...
'Display', 'iter', ...
'MaxIterations', 5000, ...
'FunctionTolerance', 1e-6, ...
'StepTolerance', 1e-6);


% Our option
one_step_options = optimoptions(options, ...
'MaxIterations', 1, ...
'Display', 'iter');

I0_p = [0; 1];
sigma_p = 0.2.*ones(1,6); % Wiener poultry
wbird = readmatrix(fullfile(project_dir,'OH_w.xlsx'));

max_outer_iter = options.MaxIterations;
outer_function_tolerance = options.FunctionTolerance;
outer_step_tolerance = options.StepTolerance;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Load observation data
Data = readtable(fullfile(project_dir,'poultry_summary_by_flocktype.xlsx'));
tdata = table2array(Data(:, 1));
Data_broiler_incidence = table2array(Data(:, 2));
Data_layer_incidence = table2array(Data(:, 3));

tdata = (1:length(tdata))';
Data_layer_cumulative = cumsum(Data_layer_incidence);
Data_broiler_cumulative = cumsum(Data_broiler_incidence);

a = min(tdata);
b = max(tdata);

fprintf('Population sizes: N_\\ell = %d, N_n = %d\n', Np(1), Np(2));

wb_table = readtable(fullfile(project_dir,'wildbird_params_OH.xlsx'));
wb_sigma_all  = wb_table.sigma;
wb_gammawr_all = wb_table.gamma_wr;
wb_gammawd_all = wb_table.gamma_wd;
wb_rng_seeds   = wb_table.rng_seed;
wb_rho_all     = wb_table.rho;
wb_I0_all      = wb_table.I0;
n_wb_curves = height(wb_table);
fprintf('Loaded %d wild bird parameter sets from wildbird_params_OH.xlsx\n', n_wb_curves);
if n_wb_curves < MaxCurves
error('wildbird_params_OH.xlsx holds %d sets; %d are needed. Run Step1_Wildbird_OH.m first.', ...
n_wb_curves, MaxCurves);
end

sigma_wb = mean(wb_sigma_all);
gamma_wr = mean(wb_gammawr_all);
gamma_wd = mean(wb_gammawd_all);
t0_wb = 1.3;
eta_wb = 0.4;
mu_wb = 0.0008;
dt_wb = 0.001;

DataI_wb = wbird(:,2);
DataC_wb = cumsum(DataI_wb);
N0_wb = (A1+A2)/2 + (A2-A1)/2*sin((pi/6)*1 - t0_wb);
X0_wb_full = [N0_wb - wb_I0_all, wb_I0_all];   % one row per wild-bird curve

quality_threshold = 1.4;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Normalization
mean_layer_incidence = mean(abs(Data_layer_incidence(Data_layer_incidence > 0)));
mean_broiler_incidence = mean(abs(Data_broiler_incidence(Data_broiler_incidence > 0)));
mean_layer_cumulative = mean(abs(Data_layer_cumulative(Data_layer_cumulative > 0)));
mean_broiler_cumulative = mean(abs(Data_broiler_cumulative(Data_broiler_cumulative > 0)));

noise_layer_incidence = noise_level_incidence * mean_layer_incidence;
noise_broiler_incidence = noise_level_incidence * mean_broiler_incidence;
noise_layer_cumulative = noise_level_cumulative * mean_layer_cumulative;
noise_broiler_cumulative = noise_level_cumulative * mean_broiler_cumulative;

if strcmp(weight_type, 'Auto')

weight_incidence_l = 50 / mean_layer_incidence;
weight_cumulative_l = 30 / mean_layer_cumulative;
weight_incidence_b = 10 / mean_broiler_incidence;
weight_cumulative_b = 10 / mean_broiler_cumulative;

weight_cumulative_l = weight_cumulative_l * cumulative_downweight;
weight_cumulative_b = weight_cumulative_b * cumulative_downweight;

fprintf('Using AUTO weights:\n');
fprintf('  weight_incidence_l = %.6f\n', weight_incidence_l);
fprintf('  weight_incidence_b = %.6f\n', weight_incidence_b);
fprintf('  weight_cumulative_l = %.6f\n', weight_cumulative_l);
fprintf('  weight_cumulative_b = %.6f\n', weight_cumulative_b);

elseif strcmp(weight_type, 'Manual')
weight_incidence_l = weight_incidence_l_manual;
weight_cumulative_l = weight_cumulative_l_manual;
weight_incidence_b = weight_incidence_b_manual;
weight_cumulative_b = weight_cumulative_b_manual;

fprintf('Using MANUAL weights:\n');
fprintf('  weight_incidence_l = %.6f\n', weight_incidence_l);
fprintf('  weight_incidence_b = %.6f\n', weight_incidence_b);
fprintf('  weight_cumulative_l = %.6f\n', weight_cumulative_l);
fprintf('  weight_cumulative_b = %.6f\n', weight_cumulative_b);

else
error('Invalid weight_type. Use ''Auto'' or ''Manual''.');
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Initial conditions: [S_w; I_w; S_l; S_b; I_l; I_b; C_l; C_b]
S0_p = Np - I0_p;
X0 = [0; 0; S0_p; I0_p; zeros(n,1)];   % entries 1:2 (wild birds) are set per curve
wb_params = [sigma_wb; gamma_wr; gamma_wd; A1; A2; t0_wb; eta_wb; mu_wb; dt_wb];

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
ndata = length(tdata);

max_haar_level_allowed = max(0, floor(log2(max(ndata + 1, 2))));
haar_max_level = min(haar_max_level_target, max_haar_level_allowed);
haar_L = ndata;

m_beta_l = 2^(haar_max_level);
m_beta_b = 2^(haar_max_level);
m_beta_total = m_beta_l + m_beta_b;

n_edge = 4;  

beta_l_0 = zeros(m_beta_l, 1);
beta_b_0 = zeros(m_beta_b, 1);

beta_l_0(n_edge+1 : end-n_edge) = 1e7*mean(wb_rho_all);
beta_b_0(1:m_beta_b) = 1e6*mean(wb_rho_all);

fprintf('Haar basis for beta(t): using only level j = %d, coefficients per beta = %d (L = %d)\n', ...
    haar_max_level, m_beta_l, haar_L);

curves_layer_incidence = zeros(ndata, MaxCurves);
curves_broiler_incidence = zeros(ndata, MaxCurves);
curves_layer_cumulative = zeros(ndata, MaxCurves);
curves_broiler_cumulative = zeros(ndata, MaxCurves);

rng(0);

for i = 1:MaxCurves
noisy_layer_incidence = Data_layer_incidence + normrnd(0, noise_layer_incidence, ndata, 1);
noisy_layer_incidence(noisy_layer_incidence < 0) = 0;
noisy_layer_cumulative = Data_layer_cumulative + normrnd(0, noise_layer_cumulative, ndata, 1);
noisy_layer_cumulative(noisy_layer_cumulative < 0) = 0;
curves_layer_incidence(:, i) = noisy_layer_incidence;
curves_layer_cumulative(:, i) = noisy_layer_cumulative;

noisy_broiler_incidence = Data_broiler_incidence + normrnd(0, noise_broiler_incidence, ndata, 1);
noisy_broiler_incidence(noisy_broiler_incidence < 0) = 0;
noisy_broiler_cumulative = Data_broiler_cumulative + normrnd(0, noise_broiler_cumulative, ndata, 1);
noisy_broiler_cumulative(noisy_broiler_cumulative < 0) = 0;
curves_broiler_incidence(:, i) = noisy_broiler_incidence;
curves_broiler_cumulative(:, i) = noisy_broiler_cumulative;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Construct theta0, lb, and ub from configuration parameters
theta0 = [beta_l_0; beta_b_0; alpha0];

lb = [lb_beta*ones(m_beta_total, 1); lb_alpha];
ub = [ub_beta*ones(m_beta_total, 1); ub_alpha];



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% MAIN
Beta_params_temp = zeros(MaxCurves, m_beta_total);
Alpha_params_temp = zeros(MaxCurves, 4);
Delta_params_temp = zeros(MaxCurves, 2);
curves_results_layer_inc_temp = zeros(MaxCurves, ndata);
curves_results_broiler_inc_temp = zeros(MaxCurves, ndata);
curves_results_layer_cum_temp = zeros(MaxCurves, ndata);
curves_results_broiler_cum_temp = zeros(MaxCurves, ndata);
curves_wb_inc_temp = zeros(MaxCurves, ndata);
success_flags_p = false(MaxCurves, 1);
ExpData = zeros(2*n*length(tdata), MaxCurves);
Delta_values_l = zeros(MaxCurves, 1);
Delta_values_b = zeros(MaxCurves, 1);
rng_seeds = zeros(MaxCurves, 1);

parfor i = 1:MaxCurves
ExpData(:,i) = [curves_layer_incidence(:,i)*weight_incidence_l; curves_layer_cumulative(:,i)*weight_cumulative_l; ...
curves_broiler_incidence(:,i)*weight_incidence_b; curves_broiler_cumulative(:,i)*weight_cumulative_b];
end

rng(0);
for i = 1:MaxCurves
Delta_values_l(i) = delta_l_min + (delta_l_max - delta_l_min) * rand();
Delta_values_b(i) = delta_b_min + (delta_b_max - delta_b_min) * rand();
end
rng(6001);
Phi_values = phi_range(1) + (phi_range(2) - phi_range(1)) * rand(MaxCurves, 1);   % phi for each curve

wb_params_all = zeros(MaxCurves, 9);
for i = 1:MaxCurves
wb_params_all(i,:) = [wb_sigma_all(i); wb_gammawr_all(i); wb_gammawd_all(i); ...
A1; A2; t0_wb; eta_wb; mu_wb; dt_wb]';
rng_seeds(i) = wb_rng_seeds(i);
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
tfine_control = (tdata(1):dt_wb:tdata(end))';
Tf_control = length(tfine_control);

Z_w_temp = zeros(Tf_control-1, 2, MaxCurves);
Z_p_temp = zeros(Tf_control-1, 6, MaxCurves);
rho_mean_all = mean(wb_rho_all);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% MAIN
parfor i = 1:MaxCurves
try
delta_vec = [Delta_values_l(i); Delta_values_b(i)];
phi_i = Phi_values(i);
wb_params_i = wb_params_all(i,:)';
X0_i = X0;
X0_i(1:2) = X0_wb_full(i,:)';
rho_i = wb_rho_all(i);

rng(rng_seeds(i));
zw_i = randn(2*(Tf_control-1),1);
Z_w_i = reshape(zw_i,2,Tf_control-1)';   % column 1: dW_S, column 2: dW_I
ztemp_i = randn(6*(Tf_control-1),1);
Z_p_i = reshape(ztemp_i,6,Tf_control-1)';
Z_w_temp(:,:,i) = Z_w_i;
Z_p_temp(:,:,i) = Z_p_i;

ObsLayer = [curves_layer_incidence(:,i)*weight_incidence_l; ...
curves_layer_cumulative(:,i)*weight_cumulative_l];
ObsBroiler = [curves_broiler_incidence(:,i)*weight_incidence_b; ...
curves_broiler_cumulative(:,i)*weight_cumulative_b];


lb_layer = [lb_beta*ones(m_beta_l,1); lb_alpha(1); lb_alpha(3)];
ub_layer = [ub_beta*ones(m_beta_l,1); ub_alpha(1); ub_alpha(3)];
lb_nl    = [lb_beta*ones(m_beta_b,1); lb_alpha(2); lb_alpha(4)];
ub_nl    = [ub_beta*ones(m_beta_b,1); ub_alpha(2); ub_alpha(4)];

theta_full = theta0;
theta_full(1:m_beta_total) = theta0(1:m_beta_total)*(rho_i/rho_mean_all);   % beta initial guess scaled by each curve reporting rate (as in California)

prev_resnorm = Inf;
for outer = 1:max_outer_iter
theta_prev = theta_full;

beta_l_curr = theta_full(1:m_beta_l);
beta_b_curr = theta_full(m_beta_l+1:m_beta_total);
alpha_curr = theta_full(m_beta_total+1:m_beta_total+4);

% Forward solution using theta_k to get the state variables
[~, ~, ~, ~, ~, sim_i] = solve_coupled_EM(tdata, X0_i, n, beta_l_curr, beta_b_curr, ...
phi_i, delta_vec, Np, alpha_curr, N_w, wb_params_i, sigma_p, a, haar_L, rng_seeds(i));

% Update theta with one iteration using layer data
theta_layer_init = [theta_full(1:m_beta_l); ...
theta_full(m_beta_total+1); theta_full(m_beta_total+3)];
[theta_layer_opt, resnorm_layer, ~, exitflag_layer] = lsqnonlin(@(tl) Phi_poultry_layer_current_states(tl, sim_i, tdata, ...
m_beta_l, a, haar_L, ...
weight_incidence_l, weight_cumulative_l, N_w, Np(1), Np(2)) - ObsLayer, ...
theta_layer_init, lb_layer, ub_layer, one_step_options);

% Update theta with one iteration using non-layer data
theta_nl_init = [theta_full(m_beta_l+1:m_beta_total); ...
theta_full(m_beta_total+2); theta_full(m_beta_total+4)];
[theta_nl_opt, resnorm_nl, ~, exitflag_nl] = lsqnonlin(@(tn) Phi_poultry_nonlayer_current_states(tn, sim_i, tdata, ...
m_beta_b, a, haar_L, ...
weight_incidence_b, weight_cumulative_b, N_w, Np(1), Np(2)) - ObsBroiler, ...
theta_nl_init, lb_nl, ub_nl, one_step_options);

% Combining theta to get theta_{k+1}
theta_full(1:m_beta_l)              = theta_layer_opt(1:m_beta_l);
theta_full(m_beta_l+1:m_beta_total) = theta_nl_opt(1:m_beta_b);
theta_full(m_beta_total+1)          = theta_layer_opt(m_beta_l+1);
theta_full(m_beta_total+2)          = theta_nl_opt(m_beta_b+1);
theta_full(m_beta_total+3)          = theta_layer_opt(m_beta_l+2);
theta_full(m_beta_total+4)          = theta_nl_opt(m_beta_b+2);

% Convergence criteria
total_resnorm = resnorm_layer + resnorm_nl;
relative_step = norm(theta_full - theta_prev, Inf) / max(1, norm(theta_prev, Inf));
if isfinite(prev_resnorm)
relative_resnorm_change = abs(prev_resnorm - total_resnorm) / max(1, prev_resnorm);
else
relative_resnorm_change = Inf;
end

if relative_step <= outer_step_tolerance || ...
relative_resnorm_change <= outer_function_tolerance
break;
end

prev_resnorm = total_resnorm;
end

theta_opt = theta_full;

Beta_params_temp(i,:) = theta_opt(1:m_beta_total)';
Alpha_params_temp(i,:) = theta_opt(m_beta_total+1:m_beta_total+4)';
Delta_params_temp(i,:) = delta_vec';

[q_all, wb_inc_i] = I_poultry(theta_opt, tdata, X0_i, n, m_beta_l, m_beta_b, phi_i, delta_vec, Np, a, haar_L, N_w, wb_params_i, sigma_p, rng_seeds(i));
curves_results_layer_inc_temp(i,:) = q_all(1:ndata)';
curves_results_layer_cum_temp(i,:) = q_all(ndata+1:2*ndata)';
curves_results_broiler_inc_temp(i,:) = q_all(2*ndata+1:3*ndata)';
curves_results_broiler_cum_temp(i,:) = q_all(3*ndata+1:end)';
curves_wb_inc_temp(i,:) = rho_i*wb_inc_i';
success_flags_p(i) = true;
fprintf('Curve %d completed successfully.\n', i);
catch ME
fprintf('Curve %d failed: %s. Skipping...\n', i, ME.message);
success_flags_p(i) = false;
end
end

success_indices_p = find(success_flags_p);
fprintf('\n=== Optimization Summary ===\n');
fprintf('Successful fits: %d / %d\n', length(success_indices_p), MaxCurves);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Fixed quality filter
quality_model_endpoints = {curves_results_layer_inc_temp, ...
curves_results_broiler_inc_temp, ...
curves_results_layer_cum_temp, ...
curves_results_broiler_cum_temp};

quality_data_endpoints = {Data_layer_incidence, ...
Data_broiler_incidence, ...
Data_layer_cumulative, ...
Data_broiler_cumulative};

E_quality = zeros(MaxCurves,4);

for q_endpoint = 1:4
R_quality = quality_model_endpoints{q_endpoint};
D_quality = double(quality_data_endpoints{q_endpoint});
E_quality(:,q_endpoint) = ...
sqrt(mean((R_quality-D_quality(:)').^2,2)) / ...
max(sqrt(mean(D_quality(:).^2)),eps);
end

quality_score = max(E_quality,[],2);

acceptable_flags_p = success_flags_p & ...
isfinite(quality_score) & ...
quality_score <= quality_threshold;

acceptable_indices_p = find(acceptable_flags_p);

fprintf('Acceptable fits (quality_score <= %.3g): %d / %d successful\n', ...
quality_threshold,numel(acceptable_indices_p),numel(success_indices_p));

if numel(acceptable_indices_p) < NumCurves
error('Only %d acceptable fits (quality_score <= %.3g) from %d attempts; need %d.', ...
numel(acceptable_indices_p),quality_threshold,MaxCurves,NumCurves);
end

if length(success_indices_p) < NumCurves
error('Only %d successful fits from %d attempts; need %d.', ...
length(success_indices_p), MaxCurves, NumCurves);
end

if NumCurves == 0
error('No successful fits. Cannot proceed.');
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Retain the first NumCurves acceptable fits, in order
selected_indices_p = acceptable_indices_p(1:NumCurves);

Beta_params = Beta_params_temp(selected_indices_p, :);
Alpha_params = Alpha_params_temp(selected_indices_p, :);
Delta_params = Delta_params_temp(selected_indices_p, :);
Phi_params = Phi_values(selected_indices_p);
curves_results_layer_inc = curves_results_layer_inc_temp(selected_indices_p, :);
curves_results_layer_cum = curves_results_layer_cum_temp(selected_indices_p, :);
curves_results_broiler_inc = curves_results_broiler_inc_temp(selected_indices_p, :);
curves_results_broiler_cum = curves_results_broiler_cum_temp(selected_indices_p, :);
curves_wb_inc = curves_wb_inc_temp(selected_indices_p, :);
rng_seeds_success = rng_seeds(selected_indices_p);
curves_layer_incidence = curves_layer_incidence(:, selected_indices_p);
curves_layer_cumulative = curves_layer_cumulative(:, selected_indices_p);
curves_broiler_incidence = curves_broiler_incidence(:, selected_indices_p);
curves_broiler_cumulative = curves_broiler_cumulative(:, selected_indices_p);
writetable(wb_table(selected_indices_p,:), ...
fullfile(project_dir,'wildbird_params_OH.xlsx'),'WriteMode','overwritesheet');

fprintf('Saved %d retained wild-bird parameter sets.\n', NumCurves);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
beta_params_opt_flat = mean(Beta_params, 1)';
beta_l_params_opt = beta_params_opt_flat(1:m_beta_l);
beta_b_params_opt = beta_params_opt_flat(m_beta_l+1:m_beta_total);
beta_params_opt = {beta_l_params_opt, beta_b_params_opt};
alpha_params_opt = mean(Alpha_params, 1)';
delta_opt = mean(Delta_params, 1)';

theta_opt = [beta_l_params_opt; beta_b_params_opt; alpha_params_opt];

wb_params_mean = wb_params;

Z_w = Z_w_temp(:,:, selected_indices_p);
X0_wb_all = X0_wb_full(selected_indices_p,:);
rho_all = wb_rho_all(selected_indices_p);
Z_p = Z_p_temp(:,:, selected_indices_p);

fprintf('\nExact Stage-2 Wiener bank selected for %d realizations.\n',NumCurves);
fprintf('Wild-bird draws: %d x %d\n',size(Z_w,1),size(Z_w,3));
fprintf('Poultry draws:   %d x %d x %d\n',size(Z_p,1),size(Z_p,2),size(Z_p,3));

save(fullfile(project_dir,'control_inputs.mat'), ...
'Z_w','Z_p', ...
'Beta_params','Alpha_params','Delta_params', ...
'beta_l_params_opt','beta_b_params_opt', ...
'alpha_params_opt','delta_opt', ...
'wb_params_mean','sigma_p', ...
'X0','X0_wb_all','rho_all','tdata','tfine_control', ...
'a','b','haar_L','m_beta_l','m_beta_b', ...
'Np','N_w','Phi_params','phi_range','NumCurves','dt_wb', ...
'rng_seeds_success','selected_indices_p', ...
'Data_layer_incidence','Data_broiler_incidence', ...
'-v7.3');

fprintf('Control inputs saved using the EXACT paths used in Stage 2.\n');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figure 1: Poultry cumulative fit
figure1 = figure('Units','inches','Position',[1 1 10 5]);

start_date = datetime(2022, 8, 1);
tdata_plot = start_date + calmonths(tdata - 1);
t_start = tdata_plot(1);
t_end   = tdata_plot(end);
t_mid   = t_start + (t_end - t_start)/2;
font_date = 14;

font_main   = 18;
font_axis   = 15;
font_legend = 12;
line_mean   = 1.5;
line_thin   = 1.0;
marker_size = 4;
initial_guess_color = [0.55 0.27 0.07];

COL = struct();
COL.data  = [0 0 0];
COL.mean  = [0.69 0.00 0.13];
COL.alpha = 0.80;
COL.ens1  = [0.72 0.82 0.69];
COL.ens2  = [0.84 0.81 0.92];
COL.ens3  = [0.65 0.78 0.88];

% Replay wild bird on fine grid using per-curve parameters + seeds (same as dd.m)
tfine_wb_ref = (tdata(1):dt_wb:tdata(end))';
Tf_wb = length(tfine_wb_ref);
tfine_wb_plot = start_date + calmonths(0) + days((tfine_wb_ref - 1) * 30.4375);

all_wb_inc_fine = zeros(NumCurves, Tf_wb);
all_wb_cum_fine = zeros(NumCurves, Tf_wb);
all_wb_I_fine = zeros(NumCurves, Tf_wb);

parfor i = 1:NumCurves
% Use the exact path from the Stage-2 fitting realization.
Zw_i = Z_w(:,:,i);
x0w_i = X0_wb_all(i,:);
wb_p = wb_params_all(selected_indices_p(i),:)';
sigma_i = wb_p(1); gamma_wr_i = wb_p(2); gamma_wd_i = wb_p(3);
N_a = (A1+A2)/2;
tfine_i = (tdata(1):dt_wb:tdata(end))';
Tf_i = length(tfine_i);
Sfine = zeros(Tf_i,1); Ifine = zeros(Tf_i,1); incfine = zeros(Tf_i,1);
Sfine(1) = x0w_i(1); Ifine(1) = x0w_i(2);
for nn = 1:Tf_i-1
t = tfine_i(nn);
Nprime = (A2-A1)/2*(pi/6)*cos((pi/6)*t - t0_wb);
driftS = -sigma_i*Sfine(nn)*Ifine(nn)/N_a + gamma_wr_i*Ifine(nn) + Nprime;
driftI =  sigma_i*Sfine(nn)*Ifine(nn)/N_a - gamma_wr_i*Ifine(nn) - gamma_wd_i*Ifine(nn);
dW_S = sqrt(dt_wb)*Zw_i(nn,1);
dW_I = sqrt(dt_wb)*Zw_i(nn,2);
Sfine(nn+1) = Sfine(nn) + driftS*dt_wb + mu_wb*Sfine(nn)*dW_S;
Ifine(nn+1) = Ifine(nn) + driftI*dt_wb + eta_wb*Ifine(nn)*dW_I;
incfine(nn) = sigma_i*Sfine(nn)*Ifine(nn)/N_a;
end
incfine(end) = sigma_i*Sfine(end)*Ifine(end)/N_a;
incfine = rho_all(i)*incfine;   % reported scale
all_wb_I_fine(i,:) = Ifine(:)';
all_wb_inc_fine(i,:) = incfine(:)';
all_wb_cum_fine(i,:) = cumsum(incfine(:)' * dt_wb);
end

q = @(X,p) quantile(X, p, 1);

figure0 = figure('Units','inches','Position',[1 1 10 4]);

subplot(1,2,1)
inc_lo = q(all_wb_inc_fine, 0.025);
inc_hi = q(all_wb_inc_fine, 0.975);

hold on
line1_inc = plot(tfine_wb_plot, all_wb_inc_fine', 'Color', [COL.ens2 COL.alpha], ...
    'LineWidth', line_thin, 'LineStyle', '-');
line2_inc = plot(tfine_wb_plot, mean(all_wb_inc_fine, 1), '-', 'Color', COL.mean, ...
    'LineWidth', line_mean, 'MarkerSize', marker_size);
line3_inc = plot(tdata_plot, DataI_wb, 'o', 'MarkerEdgeColor', COL.data, 'MarkerFaceColor', 'none', ...
    'LineWidth', 1.2, 'MarkerSize', marker_size);
pi_inclo = plot(tfine_wb_plot, inc_lo, 'k--', 'Color', COL.data, 'LineWidth', 1.2);
pi_inchi = plot(tfine_wb_plot, inc_hi, 'k--', 'Color', COL.data, 'LineWidth', 1.2);

ylabel('Incidence (Wild Birds)', 'Interpreter', 'latex', 'FontSize', font_main);
xlim([t_start t_end]); xticks([t_start t_mid t_end]);
set(gca, 'XTickLabel', []);
text(t_start, min(ylim), datestr(t_start,'mmm yyyy'),'HorizontalAlignment','left', 'VerticalAlignment','top','FontSize',font_date,'Interpreter','latex');
text(t_mid,   min(ylim), datestr(t_mid,  'mmm yyyy'),'HorizontalAlignment','center','VerticalAlignment','top','FontSize',font_date,'Interpreter','latex');
text(t_end,   min(ylim), datestr(t_end,  'mmm yyyy'),'HorizontalAlignment','right','VerticalAlignment','top','FontSize',font_date,'Interpreter','latex');
legend([line1_inc(1) line3_inc line2_inc pi_inclo], {'Reconstructed Curves', 'Reported Data', 'Mean', '95\%CI'}, ...
    'Interpreter','latex','Location','northwest','Color','none','FontSize',font_legend);
set(gca, 'FontSize', font_axis, 'TickLabelInterpreter', 'latex', 'Box', 'on');

subplot(1,2,2)
C_lo = q(all_wb_cum_fine, 0.025);
C_hi = q(all_wb_cum_fine, 0.975);

hold on
line1 = plot(tfine_wb_plot, all_wb_cum_fine', 'Color', [COL.ens3 COL.alpha], ...
    'LineWidth', line_thin, 'LineStyle', '-');
line2 = plot(tfine_wb_plot, mean(all_wb_cum_fine, 1), '-', 'Color', COL.mean, ...
    'LineWidth', line_mean, 'MarkerSize', marker_size);
line3 = plot(tdata_plot, DataC_wb, 'o', 'MarkerEdgeColor', COL.data, 'MarkerFaceColor', 'none', ...
    'LineWidth', 1.2, 'MarkerSize', marker_size);
pi_Clo = plot(tfine_wb_plot, C_lo, 'k--', 'Color', COL.data, 'LineWidth', 1.2);
pi_Chi = plot(tfine_wb_plot, C_hi, 'k--', 'Color', COL.data, 'LineWidth', 1.2);

ylabel('Cumulative (Wild Birds)', 'Interpreter', 'latex', 'FontSize', font_main);
xlim([t_start t_end]); xticks([t_start t_mid t_end]);
set(gca, 'XTickLabel', []);
text(t_start, min(ylim), datestr(t_start,'mmm yyyy'),'HorizontalAlignment','left', 'VerticalAlignment','top','FontSize',font_date,'Interpreter','latex');
text(t_mid,   min(ylim), datestr(t_mid,  'mmm yyyy'),'HorizontalAlignment','center','VerticalAlignment','top','FontSize',font_date,'Interpreter','latex');
text(t_end,   min(ylim), datestr(t_end,  'mmm yyyy'),'HorizontalAlignment','right','VerticalAlignment','top','FontSize',font_date,'Interpreter','latex');
legend([line1(1) line3 line2 pi_Clo], {'Reconstructed Curves', 'Reported Data', 'Mean', '95\%CI'}, ...
    'Interpreter','latex','Location','northwest','Color','none','FontSize',font_legend);
set(gca, 'FontSize', font_axis, 'TickLabelInterpreter', 'latex', 'Box', 'on');

saveFigurePDF(figure0,fullfile(results_dir,'wildbird_panel_nocontrol.pdf'));
fprintf('Wild-bird diagnostic panel saved using exact Stage-2 paths.\n');

curves_n_cumulative = curves_broiler_cumulative;
curves_n_incidence = curves_broiler_incidence;
curves_results_n_cum = curves_results_broiler_cum;
curves_results_n_inc = curves_results_broiler_inc;
beta_n_params_opt = beta_b_params_opt;
beta_n_0 = beta_b_0;

start_date = datetime(2022, 8, 1);

if ~exist('tdata_plot', 'var') || isempty(tdata_plot)
    tdata_plot = start_date + calmonths(tdata - 1);
end

t_start = tdata_plot(1);
t_end = tdata_plot(end);
t_mid = t_start + (t_end - t_start)/2;

noisy_color = [1.00, 0.65, 0.00];
noisy_alpha = 0.75;
noisy_line_width = 0.75;
noisy_incidence_alpha = 1.00;
noisy_incidence_line_width = 0.95;
rec_color_l = [0.25, 0.55, 0.78];
rec_color_n = [0.28, 0.62, 0.43];
rec_alpha = 0.70;
rec_alpha_n = 0.40;
rec_line_width = 0.95;
mean_color = [1.00, 0.00, 0.00];
mean_line_width = 2.8;
hist_color = [0.30, 0.50, 0.41];
hist_edge_color = [0.16, 0.31, 0.25];
font_date = 16;
font_legend = 12;
initial_guess_color = [0.45, 0.25, 0.55];
poultry_panel_size = [1 1 8.8 5.4];

palette.noise = [0.93 0.64 0.05];      % golden amber
palette.layer = [0.12 0.47 0.71];      % strong publication-friendly blue
palette.nonlayer = [0.08 0.47 0.40];   % deep teal green
palette.mean = [1.00 0.00 0.00];       % keep the mean red

Pplot = struct();

ref_plot_start_date = datetime(2022,3,1);
Pplot.tdata_plot = ref_plot_start_date + calmonths(0:numel(tdata_plot)-1);
Pplot.tdata_plot = Pplot.tdata_plot(:);
Pplot.Data_layer_incidence      = Data_layer_incidence;
Pplot.Data_broiler_incidence    = Data_broiler_incidence;
Pplot.Data_layer_cumulative     = Data_layer_cumulative;
Pplot.Data_broiler_cumulative   = Data_broiler_cumulative;
Pplot.curves_layer_incidence    = curves_layer_incidence;
Pplot.curves_broiler_incidence  = curves_broiler_incidence;
Pplot.curves_layer_cumulative   = curves_layer_cumulative;
Pplot.curves_broiler_cumulative = curves_broiler_cumulative;
Pplot.curves_results_layer_inc   = curves_results_layer_inc;
Pplot.curves_results_broiler_inc = curves_results_broiler_inc;
Pplot.curves_results_layer_cum   = curves_results_layer_cum;
Pplot.curves_results_broiler_cum = curves_results_broiler_cum;
Pplot.Alpha_params       = Alpha_params;
Pplot.alpha0             = alpha0;
Pplot.Beta_params        = Beta_params;
Pplot.beta_l_params_opt  = beta_l_params_opt;
Pplot.beta_b_params_opt  = beta_b_params_opt;
Pplot.beta_l_0           = beta_l_0;
Pplot.beta_b_0           = beta_b_0;
Pplot.a                  = a;
Pplot.b                  = b;
Pplot.haar_L             = haar_L;
Pplot.m_beta_l           = m_beta_l;
Pplot.m_beta_b           = m_beta_b;

local_plot_fits(Pplot,results_dir,palette);
local_plot_alpha(Pplot,results_dir);

figure5 = figure('Units', 'inches', 'Position', [1 1 15 4]);

subplot(1, 3, 1);
h = histogram(Delta_params(:, 1), 'Normalization', 'probability');
h.FaceColor = hist_color;
h.EdgeColor = hist_edge_color;
h.FaceAlpha = 0.82;
h.LineWidth = 0.45;
ylims = [0, max(h.Values) * 1.1];
ylim(ylims);
hold on;
mean_val = mean(Delta_params(:, 1));
ci_95 = prctile(Delta_params(:, 1), [2.5, 97.5]);
plot([mean_val, mean_val], ylim, '-', 'Color', mean_color, 'LineWidth', 2);
plot([ci_95(1), ci_95(1)], ylim, 'k--', 'LineWidth', 1.5);
plot([ci_95(2), ci_95(2)], ylim, 'k--', 'LineWidth', 1.5);
title(sprintf('$\\delta_\\ell = %.3f \\;(%.3f, %.3f)$', mean_val, ci_95(1), ci_95(2)), ...
'Interpreter', 'latex', 'FontSize', 16);
xlabel('$\delta_\ell$', 'Interpreter', 'latex', 'FontSize', 16);
ylabel('Probability', 'Interpreter', 'latex', 'FontSize', 16);
set(gca, 'FontSize', 14, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'LineWidth', 1);
grid off;

subplot(1, 3, 2);
h = histogram(Delta_params(:, 2), 'Normalization', 'probability');
h.FaceColor = hist_color;
h.EdgeColor = hist_edge_color;
h.FaceAlpha = 0.82;
h.LineWidth = 0.45;
ylims = [0, max(h.Values) * 1.1];
ylim(ylims);
hold on;
mean_val = mean(Delta_params(:, 2));
ci_95 = prctile(Delta_params(:, 2), [2.5, 97.5]);
plot([mean_val, mean_val], ylim, '-', 'Color', mean_color, 'LineWidth', 2);
plot([ci_95(1), ci_95(1)], ylim, 'k--', 'LineWidth', 1.5);
plot([ci_95(2), ci_95(2)], ylim, 'k--', 'LineWidth', 1.5);
title(sprintf('$\\delta_n = %.3f \\;(%.3f, %.3f)$', mean_val, ci_95(1), ci_95(2)), ...
'Interpreter', 'latex', 'FontSize', 16);
xlabel('$\delta_n$', 'Interpreter', 'latex', 'FontSize', 16);
ylabel('Probability', 'Interpreter', 'latex', 'FontSize', 16);
set(gca, 'FontSize', 14, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'LineWidth', 1);
grid off;

subplot(1, 3, 3);
h = histogram(Phi_params, 'Normalization', 'probability');
h.FaceColor = hist_color;
h.EdgeColor = hist_edge_color;
h.FaceAlpha = 0.82;
h.LineWidth = 0.45;
ylims = [0, max(h.Values) * 1.1];
ylim(ylims);
hold on;
mean_val = mean(Phi_params);
ci_95 = prctile(Phi_params, [2.5, 97.5]);
plot([mean_val, mean_val], ylim, '-', 'Color', mean_color, 'LineWidth', 2);
plot([ci_95(1), ci_95(1)], ylim, 'k--', 'LineWidth', 1.5);
plot([ci_95(2), ci_95(2)], ylim, 'k--', 'LineWidth', 1.5);
title(sprintf('$\\phi = %.3f \\;(%.3f, %.3f)$', mean_val, ci_95(1), ci_95(2)), ...
'Interpreter', 'latex', 'FontSize', 16);
xlabel('$\phi$', 'Interpreter', 'latex', 'FontSize', 16);
ylabel('Probability', 'Interpreter', 'latex', 'FontSize', 16);
set(gca, 'FontSize', 14, 'TickLabelInterpreter', 'latex', 'Box', 'on', 'LineWidth', 1);
grid off;

set(figure5, 'PaperUnits', 'inches', 'PaperPosition', [0 0 15 4], 'PaperSize', [15 4]);
saveFigurePDF(figure5, fullfile(results_dir, 'bb_param_delta.pdf'));


local_plot_beta(Pplot,results_dir,palette);

fprintf('Saved final poultry-estimation figures to %s\n', results_dir);

wildbird_I_fine = all_wb_I_fine;
wildbird_inc_fine = all_wb_inc_fine;
wildbird_cum_fine = all_wb_cum_fine;
save(fullfile(results_dir,'Poultry_Inverse_OH_nocontrol_results.mat'), ...
'tdata', 'tdata_plot', 'start_date', 't_start', 't_end', 't_mid', 'a', 'b', ...
'DataI_wb', 'DataC_wb', 'tfine_wb_ref', ...
'Data_layer_incidence', 'Data_broiler_incidence', ...
'Data_layer_cumulative', 'Data_broiler_cumulative', ...
'all_wb_I_fine', 'all_wb_inc_fine', 'all_wb_cum_fine', ...
'wildbird_I_fine', 'wildbird_inc_fine', 'wildbird_cum_fine', ...
'curves_layer_incidence', 'curves_broiler_incidence', ...
'curves_layer_cumulative', 'curves_broiler_cumulative', ...
'curves_results_layer_inc', 'curves_results_broiler_inc', ...
'curves_results_layer_cum', 'curves_results_broiler_cum', ...
'Beta_params', 'Alpha_params', 'Delta_params', ...
'beta_params_opt', 'beta_l_params_opt', 'beta_b_params_opt', 'alpha_params_opt', 'delta_opt', ...
'beta_l_0', 'beta_b_0', 'alpha0', ...
'haar_max_level_target', 'haar_max_level', 'haar_L', 'rng_seeds_success', ...
'n', 'm_beta_l', 'm_beta_b', 'm_beta_total', 'delta_l_min', 'delta_l_max', 'delta_b_min', 'delta_b_max', ...
'Np', 'Phi_params', 'phi_range', 'NumCurves', 'sigma_p');

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Functions
function saveFigurePDF(figHandle, filePath)
set(figHandle, 'PaperPositionMode', 'auto');
print(figHandle, filePath, '-dpdf', '-painters');
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function q = Phi_poultry_layer_current_states(theta_layer, sim, tspan, m_beta_l, a, L, ...
weight_incidence_l, weight_cumulative_l, N_w, N_l, N_b)

beta_l_params = theta_layer(1:m_beta_l);
alpha_ll = theta_layer(m_beta_l+1);
alpha_ln = theta_layer(m_beta_l+2);

beta_l_t = zeros(size(sim.tfine));
for jj = 1:numel(sim.tfine)
beta_l_t(jj) = beta_func(sim.tfine(jj), beta_l_params, a, L);
end

inc_l = beta_l_t .* sim.S_l .* sim.I_w / N_w ...
+ alpha_ll .* sim.S_l .* sim.I_l / N_l ...
+ alpha_ln .* sim.S_l .* sim.I_b / N_b;

q_incidence = interp1(sim.tfine, inc_l, tspan, 'linear');
q_incidence = q_incidence(:);
q_cumulative = cumsum(q_incidence, 1);
q = [q_incidence*weight_incidence_l; q_cumulative*weight_cumulative_l];
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function q = Phi_poultry_nonlayer_current_states(theta_nl, sim, tspan, m_beta_b, a, L, ...
weight_incidence_b, weight_cumulative_b, N_w, N_l, N_b)

beta_b_params = theta_nl(1:m_beta_b);
alpha_nl = theta_nl(m_beta_b+1);
alpha_nn = theta_nl(m_beta_b+2);

beta_b_t = zeros(size(sim.tfine));
for jj = 1:numel(sim.tfine)
beta_b_t(jj) = beta_func(sim.tfine(jj), beta_b_params, a, L);
end

inc_b = beta_b_t .* sim.S_b .* sim.I_w / N_w ...
+ alpha_nl .* sim.S_b .* sim.I_l / N_l ...
+ alpha_nn .* sim.S_b .* sim.I_b / N_b;

q_incidence = interp1(sim.tfine, inc_b, tspan, 'linear');
q_incidence = q_incidence(:);
q_cumulative = cumsum(q_incidence, 1);
q = [q_incidence*weight_incidence_b; q_cumulative*weight_cumulative_b];
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [q, wb_inc_obs] = I_poultry(theta, tspan, X0, n, m_beta_l, m_beta_b, phi, delta, Np, a, L, N_w, wb_params, sigma_p, rng_seed)

beta_l_params = theta(1:m_beta_l);
beta_b_params = theta(m_beta_l+1:m_beta_l+m_beta_b);
alpha = theta(m_beta_l+m_beta_b+1:m_beta_l+m_beta_b+4);

[~, ~, ~, inc_obs, wb_inc_obs] = solve_coupled_EM(tspan, X0, n, beta_l_params, beta_b_params, ...
phi, delta, Np, alpha, N_w, wb_params, sigma_p, a, L, rng_seed);

q_incidence = inc_obs;
q_cumulative = cumsum(q_incidence, 1);
q = [q_incidence(:,1); q_cumulative(:,1); ...
q_incidence(:,2); q_cumulative(:,2)];
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [S_obs, I_obs, Iw_obs, inc_obs, wb_inc_obs, sim] = solve_coupled_EM(tspan, X0, ~, beta_l_params, beta_b_params, ...
phi, delta, Np, alpha, N_w, wb_params, sigma_p, a, L, rng_seed)

rng(rng_seed);
[tfine, S_w, I_w, inc_w, ~, ~] = simulate_wildbird_EM(tspan, X0(1:2), wb_params, rng_seed);


dt = wb_params(9);

alpha_mat = reshape(alpha, 2, 2);
alpha_ll = alpha_mat(1,1);
alpha_ln = alpha_mat(1,2);
alpha_nl = alpha_mat(2,1);
alpha_nn = alpha_mat(2,2);
phi_l = phi;
phi_b = phi;
delta_l = delta(1);
delta_b = delta(2);
N_l = Np(1);
N_b = Np(2);

sig_Sl = sigma_p(1);
sig_Il = sigma_p(2);
sig_Cl = sigma_p(3);
sig_Sb = sigma_p(4);
sig_Ib = sigma_p(5);
sig_Cb = sigma_p(6);

Tf = length(tfine);

S_l = zeros(Tf,1);  S_b = zeros(Tf,1);
I_l = zeros(Tf,1);  I_b = zeros(Tf,1);
C_l = zeros(Tf,1);  C_b = zeros(Tf,1);
inc_l = zeros(Tf,1); inc_b = zeros(Tf,1);

S_l(1) = X0(3);  S_b(1) = X0(4);
I_l(1) = X0(5);  I_b(1) = X0(6);
C_l(1) = X0(7);  C_b(1) = X0(8);

sqdt = sqrt(dt);

for nn = 1:Tf-1
t = tfine(nn);

beta_l_t = beta_func(t, beta_l_params, a, L);
beta_b_t = beta_func(t, beta_b_params, a, L);

l1 = (beta_l_t * S_l(nn) * I_w(nn)) / N_w;
l2 = alpha_ll * S_l(nn) * I_l(nn) / N_l + alpha_ln * S_l(nn) * I_b(nn) / N_b;

b1 = (beta_b_t * S_b(nn) * I_w(nn)) / N_w;
b2 = alpha_nl * S_b(nn) * I_l(nn) / N_l + alpha_nn * S_b(nn) * I_b(nn) / N_b;

dW_Sl = sqdt * randn;
dW_Il = sqdt * randn;
dW_Cl = sqdt * randn;
dW_Sb = sqdt * randn;
dW_Ib = sqdt * randn;
dW_Cb = sqdt * randn;

I_l(nn+1) = (I_l(nn) + (l1 + l2)*dt + sig_Il*I_l(nn)*dW_Il) / (1 + phi_l*dt);
I_b(nn+1) = (I_b(nn) + (b1 + b2)*dt + sig_Ib*I_b(nn)*dW_Ib) / (1 + phi_b*dt);
C_l(nn+1) = (C_l(nn) + phi_l*I_l(nn)*dt + sig_Cl*C_l(nn)*dW_Cl) / (1 + delta_l*dt);
C_b(nn+1) = (C_b(nn) + phi_b*I_b(nn)*dt + sig_Cb*C_b(nn)*dW_Cb) / (1 + delta_b*dt);
S_l(nn+1) = S_l(nn) + (-l1 - l2 + delta_l*C_l(nn))*dt + sig_Sl*S_l(nn)*dW_Sl;
S_b(nn+1) = S_b(nn) + (-b1 - b2 + delta_b*C_b(nn))*dt + sig_Sb*S_b(nn)*dW_Sb;
inc_l(nn) = l1 + l2;
inc_b(nn) = b1 + b2;
end

beta_l_t = beta_func(tfine(end), beta_l_params, a, L);
beta_b_t = beta_func(tfine(end), beta_b_params, a, L);
inc_l(end) = (beta_l_t * S_l(end) * I_w(end)) / N_w ...
  + alpha_ll * S_l(end) * I_l(end) / N_l + alpha_ln * S_l(end) * I_b(end) / N_b;
inc_b(end) = (beta_b_t * S_b(end) * I_w(end)) / N_w ...
  + alpha_nl * S_b(end) * I_l(end) / N_l + alpha_nn * S_b(end) * I_b(end) / N_b;

S_obs = [interp1(tfine, S_l, tspan, 'linear'), interp1(tfine, S_b, tspan, 'linear')];
I_obs = [interp1(tfine, I_l, tspan, 'linear'), interp1(tfine, I_b, tspan, 'linear')];
Iw_obs = interp1(tfine, I_w, tspan, 'linear');
inc_obs = [interp1(tfine, inc_l, tspan, 'linear'), interp1(tfine, inc_b, tspan, 'linear')];
wb_inc_obs = interp1(tfine, inc_w, tspan, 'linear');

if nargout > 5
sim.tfine = tfine;
sim.S_w = S_w;
sim.I_w = I_w;
sim.inc_w = inc_w;
sim.S_l = S_l;
sim.I_l = I_l;
sim.C_l = C_l;
sim.inc_l = inc_l;
sim.S_b = S_b;
sim.I_b = I_b;
sim.C_b = C_b;
sim.inc_b = inc_b;
end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [tfine, S_w, I_w, inc_w, Iw_obs, inc_obs] = simulate_wildbird_EM(tspan, X0_wb, wb_params, ~)


sigma_w    = wb_params(1);
gamma_wr_w = wb_params(2);
gamma_wd_w = wb_params(3);
A1         = wb_params(4);
A2         = wb_params(5);
t0_w       = wb_params(6);
eta_w      = wb_params(7);
mu_w       = wb_params(8);
dt         = wb_params(9);

N_a = (A1 + A2) / 2;

tstart = tspan(1);
tend   = tspan(end);
tfine = (tstart:dt:tend)';
Tf = length(tfine);

S_w = zeros(Tf,1);
I_w = zeros(Tf,1);
inc_w = zeros(Tf,1);

S_w(1) = X0_wb(1);
I_w(1) = X0_wb(2);

for nn = 1:Tf-1
t = tfine(nn);
Nprime = (A2-A1)/2 * (pi/6) * cos((pi/6)*t - t0_w);
driftSw = -sigma_w*S_w(nn)*I_w(nn)/N_a + gamma_wr_w*I_w(nn) + Nprime;
driftIw =  sigma_w*S_w(nn)*I_w(nn)/N_a - gamma_wr_w*I_w(nn) - gamma_wd_w*I_w(nn);
dW_S = sqrt(dt) * randn;
dW_I = sqrt(dt) * randn;

S_w(nn+1) = S_w(nn) + driftSw*dt + mu_w*S_w(nn)*dW_S;
I_w(nn+1) = I_w(nn) + driftIw*dt + eta_w*I_w(nn)*dW_I;
inc_w(nn) = sigma_w * S_w(nn) * I_w(nn) / N_a;
end

inc_w(end) = sigma_w * S_w(end) * I_w(end) / N_a;

Iw_obs = interp1(tfine, I_w, tspan, 'linear');
inc_obs = interp1(tfine, inc_w, tspan, 'linear');
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function yy = beta_func(t, theta, a, L)
m = length(theta);

max_level = round(log2(m));

tau = t-a;

scale = 2^max_level;
z = (scale * tau) / L;
k = floor(z);
if k >= scale
k = scale - 1;
end
if k < 0
yy = 0;
else
idx = k + 1;
yy = theta(idx) * scale;
end
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function local_plot_fits(P,results_dir,palette)

dates = P.tdata_plot;
t_start = dates(1);
t_end = dates(end);
t_mid = t_start+(t_end-t_start)/2;
fig = local_new_figure(12,6.5);
[incidence_ax,incidence_handles] = local_fit_panel(1,dates,P.curves_layer_incidence, ...
    P.curves_results_layer_inc,P.Data_layer_incidence,'Layer Farms', ...
    'Incidence Cases',palette.noise,palette.layer,palette.mean,t_start,t_mid,t_end);
[incidence_nonlayer_ax,incidence_nonlayer_handles] = local_fit_panel(2,dates,P.curves_broiler_incidence, ...
    P.curves_results_broiler_inc,P.Data_broiler_incidence,'Non-layer Farms', ...
    'Incidence Cases',palette.noise,palette.nonlayer,palette.mean,t_start,t_mid,t_end);
local_fit_legend(incidence_ax,incidence_handles);
local_fit_legend(incidence_nonlayer_ax,incidence_nonlayer_handles);
local_save(fig,fullfile(results_dir,'poultry_incidence_fit_nocontrol_OH.pdf'));

fig = local_new_figure(12,6.5);
[cumulative_ax,cumulative_handles] = local_fit_panel(1,dates,P.curves_layer_cumulative, ...
    P.curves_results_layer_cum,P.Data_layer_cumulative,'Layer Farms', ...
    'Cumulative Cases',palette.noise,palette.layer,palette.mean,t_start,t_mid,t_end);
[cumulative_nonlayer_ax,cumulative_nonlayer_handles] = local_fit_panel(2,dates,P.curves_broiler_cumulative, ...
    P.curves_results_broiler_cum,P.Data_broiler_cumulative,'Non-layer Farms', ...
    'Cumulative Cases',palette.noise,palette.nonlayer,palette.mean,t_start,t_mid,t_end);
local_fit_legend(cumulative_ax,cumulative_handles);
local_fit_legend(cumulative_nonlayer_ax,cumulative_nonlayer_handles);
local_save(fig,fullfile(results_dir,'poultry_cumulative_fit_nocontrol_OH.pdf'));
end

function [ax,legend_handles] = local_fit_panel(index,dates,noisy,reconstructed,data,title_text,ylabel_text, ...
    noisy_color,reconstructed_color,mean_color,t_start,t_mid,t_end)

subplot(1,2,index); hold on;
plot(dates,noisy,'Color',[noisy_color 0.38],'LineWidth',0.8);
plot(dates,reconstructed','Color',[reconstructed_color 0.34], ...
    'LineWidth',0.8);
mean_line_width = 2.2;
h_noisy_legend = plot(dates(1),NaN,'-','Color',noisy_color, ...
    'LineWidth',mean_line_width);
h_rec_legend = plot(dates(1),NaN,'-','Color',reconstructed_color, ...
    'LineWidth',mean_line_width);
h_mean = plot(dates,mean(reconstructed,1),'-','Color',mean_color, ...
    'LineWidth',mean_line_width);
lo = prctile(reconstructed,2.5,1);
hi = prctile(reconstructed,97.5,1);
h_pi = plot(dates,lo,'k--','LineWidth',1.4);
plot(dates,hi,'k--','LineWidth',1.4);
h_data = plot(dates,data,'ko','MarkerFaceColor','none','LineWidth',1.4,'MarkerSize',5);
local_ci_ylim(gca,[hi(:); data(:); mean(reconstructed,1)']);
if index==1
    ylabel(ylabel_text,'Interpreter','latex','FontSize',22);
end
title(title_text,'Interpreter','latex','FontSize',22);
ax = gca;
local_position_fit_subplot(ax,index);
local_date_axis(ax,t_start,t_mid,t_end,22,22);
legend_handles = [h_rec_legend h_data h_noisy_legend h_mean h_pi];
end

function local_fit_legend(ax,legend_handles)
lgd = legend(ax,legend_handles, ...
    {'Reconstructed Curves','Reported Data','Noisy Curves','Mean','95\% CI'}, ...
    'Interpreter','latex','Location','northwest','Orientation','vertical', ...
    'FontSize',20,'Color','none','Box','on','AutoUpdate','off');
local_boxed_legend(lgd,ax,'northwest');
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function local_plot_alpha(P,results_dir)

hist_color      = [0.55 0.57 0.60];
hist_edge = [0.28 0.30 0.33];
mean_color = [1 0 0];
initial_color = [0.45 0.25 0.55];
fig = local_new_figure(15.2,5.8);
layout = tiledlayout(fig,1,4,'TileSpacing','compact','Padding','compact');
labels = {'\alpha_{\ell,\ell}','\alpha_{n,\ell}', ...
    '\alpha_{\ell,n}','\alpha_{n,n}'};
plot_order = [1 3 2 4];

for tile_index = 1:4
j = plot_order(tile_index);
ax = nexttile(layout,tile_index);
hold(ax,'on');
values = P.Alpha_params(:,j);

h = histogram(ax,values,'Normalization','probability');
h.FaceColor = hist_color;
h.EdgeColor = hist_edge;
h.FaceAlpha = 0.82;
h.LineWidth = 0.50;

mean_value = mean(values,'omitnan');
ci = prctile(values,[2.5 97.5]);
y_max = max(h.Values)*1.10;
if ~(isfinite(y_max) && y_max>0); y_max = 1; end
ylim(ax,[0 y_max]);

plot(ax,[mean_value mean_value],[0 y_max],'-','Color',mean_color,'LineWidth',2.0);
plot(ax,[ci(1) ci(1)],[0 y_max],'k--','LineWidth',1.4);
plot(ax,[ci(2) ci(2)],[0 y_max],'k--','LineWidth',1.4);
plot(ax,[P.alpha0(j) P.alpha0(j)],[0 y_max],'-', ...
'Color',initial_color,'LineWidth',2.5);

title(ax,{sprintf('$%s = %s$',labels{j},local_fmt_pow10(mean_value)), ...
sprintf('$(%s, %s)$', ...
local_fmt_pow10(ci(1)),local_fmt_pow10(ci(2)))}, ...
'Interpreter','latex','FontSize',22);
set(ax,'FontSize',22,'TickLabelInterpreter','latex','Box','on', ...
'LineWidth',1.1,'Layer','top');
pbaspect(ax,[1 1 1]);
end

local_save(fig,fullfile(results_dir,'params_alpha_nocontrol_OH.pdf'));
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function local_plot_beta(P,results_dir,palette)

t_fine = linspace(P.a,P.b,100);
plot_dates = linspace(P.tdata_plot(1),P.tdata_plot(end),numel(t_fine));
num_curves = size(P.Beta_params,1);

beta_l_bundle = zeros(num_curves,numel(t_fine));
beta_n_bundle = zeros(num_curves,numel(t_fine));
for i = 1:num_curves
beta_l_bundle(i,:) = local_beta_func(t_fine, ...
P.Beta_params(i,1:P.m_beta_l)',P.a,P.haar_L);
beta_n_bundle(i,:) = local_beta_func(t_fine, ...
P.Beta_params(i,P.m_beta_l+1:P.m_beta_l+P.m_beta_b)',P.a,P.haar_L);
end

beta_l_mean = local_beta_func(t_fine,P.beta_l_params_opt,P.a,P.haar_L);
beta_n_mean = local_beta_func(t_fine,P.beta_b_params_opt,P.a,P.haar_L);
beta_l_initial = local_beta_func(t_fine,P.beta_l_0,P.a,P.haar_L);
beta_n_initial = local_beta_func(t_fine,P.beta_b_0,P.a,P.haar_L);

t_start = plot_dates(1);
t_end = plot_dates(end);
t_mid = t_start+(t_end-t_start)/2;
fig = local_new_figure(12,6.0);

local_beta_panel(1,plot_dates,beta_l_bundle,beta_l_mean,beta_l_initial, ...
'$\beta_\ell(t)$',palette.layer,[],t_start,t_mid,t_end);
local_beta_panel(2,plot_dates,beta_n_bundle,beta_n_mean,beta_n_initial, ...
'$\beta_n(t)$',palette.nonlayer,[0 4e7],t_start,t_mid,t_end);

local_save(fig,fullfile(results_dir,'beta_time_dependent_nocontrol_OH.pdf'));
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function local_beta_panel(index,dates,bundle,mean_curve,initial_curve,ylabel_text, ...
curve_color,y_limits,t_start,t_mid,t_end)

subplot(1,2,index); hold on;
plot(dates,bundle','Color',[curve_color 0.34],'LineWidth',0.8);
mean_line_width = 2.2;

h_rec_legend = plot(dates(1),NaN,'-','Color',curve_color, ...
'LineWidth',mean_line_width);
lo = quantile(bundle,0.025,1);
hi = quantile(bundle,0.975,1);
h_pi = plot(dates,lo,'k--','LineWidth',1.4);
plot(dates,hi,'k--','LineWidth',1.4);
h_initial = plot(dates,initial_curve,'-.','Color',[0.45 0.25 0.55],'LineWidth',2.0);
h_mean = plot(dates,mean_curve,'r-','LineWidth',mean_line_width);
ylabel(ylabel_text,'Interpreter','latex','FontSize',22);
ax = gca;
local_position_square_subplot(ax,index);
local_date_axis(ax,t_start,t_mid,t_end,22,22);

local_ci_ylim(ax,[hi(:); mean_curve(:); initial_curve(:)]);

lgd = legend([h_rec_legend h_mean h_pi h_initial], ...
{'Reconstructed Curves','Mean','95\% CI','Initial Guess'}, ...
'Interpreter','latex','Location','northwest','Orientation','vertical', ...
'FontSize',20,'Color','none','Box','on','AutoUpdate','off');
local_boxed_legend(lgd,ax,'northwest');
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function values = local_beta_func(t,theta,a,L)
m = numel(theta);
scale = 2^round(log2(m));
k = floor(scale*(t-a)/L);
k(k>=scale) = scale-1;
k(k<0) = 0;
values = reshape(theta(k+1),size(t))*scale;
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function text_value = local_fmt_pow10(value)
if value==0
text_value = '0';
return;
end
exponent = floor(log10(abs(value)));
mantissa = value/10^exponent;
if abs(mantissa-round(mantissa))<1e-10
text_value = sprintf('%d \\times 10^{%d}',round(mantissa),exponent);
else
text_value = sprintf('%.2f \\times 10^{%d}',mantissa,exponent);
end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function fig = local_new_figure(width,height)
fig = figure('Visible','off','Color','w','Units','inches', ...
'Position',[1 1 width height]);
set(fig,'DefaultTextInterpreter','latex', ...
'DefaultAxesTickLabelInterpreter','latex', ...
'DefaultLegendInterpreter','latex');
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function local_date_axis(ax,t_start,t_mid,t_end,axes_font_size,x_tick_font_size)
set(ax,'FontSize',axes_font_size,'TickLabelInterpreter','latex','Box','on', ...
'LineWidth',1.1,'Layer','top');
xlim(ax,[t_start t_end]);
xticks(ax,[t_start t_mid t_end]);
xticklabels(ax,[]);
grid(ax,'off');

text(ax,0,-0.030,datestr(t_start,'mmm yyyy'),'Units','normalized', ...
'HorizontalAlignment','left','VerticalAlignment','top', ...
'Interpreter','latex','FontSize',x_tick_font_size,'Clipping','off');
text(ax,0.5,-0.030,datestr(t_mid,'mmm yyyy'),'Units','normalized', ...
'HorizontalAlignment','center','VerticalAlignment','top', ...
'Interpreter','latex','FontSize',x_tick_font_size,'Clipping','off');
text(ax,1,-0.030,datestr(t_end,'mmm yyyy'),'Units','normalized', ...
'HorizontalAlignment','right','VerticalAlignment','top', ...
'Interpreter','latex','FontSize',x_tick_font_size,'Clipping','off');
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function local_position_square_subplot(ax,index)
set(ax,'Units','inches');
positions = [0.90 1.05 4.35 4.35; 6.75 1.05 4.35 4.35];
set(ax,'Position',positions(index,:));
pbaspect(ax,[1 1 1]);
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function local_position_fit_subplot(ax,index)
set(ax,'Units','inches');
positions = [1.15 1.05 4.35 4.35; 6.50 1.05 4.35 4.35];
set(ax,'Position',positions(index,:));
pbaspect(ax,[1 1 1]);
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function local_boxed_legend(lgd,ax,location)
drawnow;
old_legend_units = get(lgd,'Units');
old_axes_units = get(ax,'Units');
set(lgd,'Units','inches');
set(ax,'Units','inches');
legend_pos = get(lgd,'Position');
axes_pos = get(ax,'Position');
margin = 0.10;
legend_pos(3) = min(max(legend_pos(3)+0.30,2.85),axes_pos(3)-2*margin);
legend_pos(4) = min(max(legend_pos(4)+0.02,1.10),axes_pos(4)-2*margin);

switch lower(location)
case 'northwest'
legend_pos(1) = axes_pos(1)+margin;
legend_pos(2) = axes_pos(2)+axes_pos(4)-legend_pos(4)-margin;
case 'northeast'
legend_pos(1) = axes_pos(1)+axes_pos(3)-legend_pos(3)-margin;
legend_pos(2) = axes_pos(2)+axes_pos(4)-legend_pos(4)-margin;
case 'southwest'
legend_pos(1) = axes_pos(1)+margin;
legend_pos(2) = axes_pos(2)+margin;
case 'southeast'
legend_pos(1) = axes_pos(1)+axes_pos(3)-legend_pos(3)-margin;
legend_pos(2) = axes_pos(2)+margin;
otherwise
error('Unsupported legend location: %s',location);
end

set(lgd,'Position',legend_pos);
drawnow;
set(ax,'Units',old_axes_units);
set(lgd,'Units',old_legend_units);
end

function local_save(fig,file_name)
drawnow;
old_units = get(fig,'Units');
set(fig,'Units','inches');
fig_pos = get(fig,'Position');
set(fig,'Units',old_units);
set(fig,'PaperUnits','inches');
set(fig,'PaperSize',fig_pos(3:4));
set(fig,'PaperPositionMode','manual');
set(fig,'PaperPosition',[0 0 fig_pos(3:4)]);
set(fig,'Renderer','painters');
print(fig,file_name,'-dpdf','-painters');
close(fig);
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function local_ci_ylim(ax,values)
% Upper y-limit from the 95% CI (with the data and mean): the largest of them reaches
% 97.5% of the axis height.
top = max(values(isfinite(values)));
if isempty(top) || top <= 0, return; end
top = top/0.975;
ylim(ax,[0 top]);
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
