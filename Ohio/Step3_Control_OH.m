clc; clear; close all;
format long
warning('off','all')
tic;

project_dir = fileparts(mfilename('fullpath'));
results_dir = fullfile(project_dir,'Results_Control');
if ~exist(results_dir,'dir')
mkdir(results_dir);
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Sensitivity settings
lambda1_base = 7e5;
lambda2_base = 1e5;
omega_base = 1;
mu1_base = 0.75;
chi_base = 0.95;

lambda1_values = [2e5 7e5 1.2e6 1.7e6 2.2e6];
lambda2_values = [1e5 6e5 1.1e6 1.6e6 2.1e6];
omega_values = [0 1 2 3 4];
mu1_values = [0.55 0.65 0.75 0.85 0.95];
chi_values = [0.55 0.65 0.75 0.85 0.95];
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Configuration
p = 1/15;

m_u = 8;
m_v = 6;

theta0 = zeros(m_u+m_v,1);
theta0(1) = 0.1;
theta0(m_u+1) = 0.1;

cost_ids = [1 3 4]; % Excluding u^2
num_cost_functions = numel(cost_ids);

num_GD = 120;
tol = 1e-8;

alpha_initial = 1e-4;
line_growth = 1.5;
max_bracket_iterations = 60;
line_options = optimset('Display','off','TolX',1e-8,'MaxFunEvals',50);

sig_Vl = 0.2;
sig_Jl = 0.2;

vj_seed_offset = 104729;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Loading Poultry Estimation
S = load(fullfile(project_dir,'control_inputs.mat'));

a = S.a;
b = S.b;
dt = S.dt_wb;
phi_all = S.Phi_params(:);
N_w = S.N_w;
Np = S.Np;
sigma_p = S.sigma_p;
X0 = S.X0;
X0_wb_all = S.X0_wb_all;
Z_p = S.Z_p;
Z_w = S.Z_w;
NumCurves = S.NumCurves;
Alpha_params = S.Alpha_params;
Beta_params = S.Beta_params;
Delta_params = S.Delta_params;
m_beta_l = S.m_beta_l;
m_beta_b = S.m_beta_b;
haar_L = S.haar_L;
tfine_control = S.tfine_control;
wb_params_mean = S.wb_params_mean;
rng_seeds_success = S.rng_seeds_success;
Data_layer_incidence = S.Data_layer_incidence;
Data_broiler_incidence = S.Data_broiler_incidence;
clear S;

N_l = Np(1);
N_n = Np(2);

sig_Sl = sigma_p(1);
sig_Il = sigma_p(2);
sig_Cl = sigma_p(3);
sig_Sn = sigma_p(4);
sig_In = sigma_p(5);
sig_Cn = sigma_p(6);

alpha_ll_all = Alpha_params(:,1);
alpha_nl_all = Alpha_params(:,2);
alpha_ln_all = Alpha_params(:,3);
alpha_nn_all = Alpha_params(:,4);

delta_l_all = Delta_params(:,1);
delta_n_all = Delta_params(:,2);

wb_table = readtable(fullfile(project_dir,'wildbird_params_OH.xlsx'));
wb_sigma_all = wb_table.sigma;
wb_gammawr_all = wb_table.gamma_wr;
wb_gammawd_all = wb_table.gamma_wd;

tfine = tfine_control(:); % 41001 = 41*100 + 1
Tf = length(tfine);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
t0_date = datetime(2022,3,1);  
tdata_month = (a:1:b)';
tdata_dates = t0_date + calmonths(0:length(tdata_month)-1);

month_day_offsets = days(tdata_dates-t0_date);
tfine_day_offsets = interp1(tdata_month,month_day_offsets,tfine,'linear');
tfine_dates = t0_date + days(tfine_day_offsets);

t_start = tfine_dates(1);
t_end = tfine_dates(end);
t_mid = t_start + (t_end-t_start)/2;

[Data_bird_incidence,BirdPop] = load_bird_case_data(tdata_dates,project_dir);

reported_layer = sum(Data_bird_incidence(:,1));
reported_nonlayer = sum(Data_bird_incidence(:,2));
reported_total = reported_layer + reported_nonlayer;

fprintf('Reported birds: layers = %.0f, non-layers = %.0f, total = %.0f\n',...
    reported_layer,reported_nonlayer,reported_total);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Scenario list: 5 parameters x 5 values
param_names = {'Lambda1','Lambda2','Omega','Mu1','Chi'};
param_values = {lambda1_values,lambda2_values,omega_values,mu1_values,chi_values};

num_scenarios = 0;
for k = 1:numel(param_names)
num_scenarios = num_scenarios + numel(param_values{k});
end

scenario_name = cell(num_scenarios,1);
scenario_param = cell(num_scenarios,1);
scenario_value = zeros(num_scenarios,1);
scenario_lambda1 = zeros(num_scenarios,1);
scenario_lambda2 = zeros(num_scenarios,1);
scenario_omega = zeros(num_scenarios,1);
scenario_mu = zeros(num_scenarios,1);
scenario_chi = zeros(num_scenarios,1);

s = 0;
for k = 1:numel(param_names)
for j = 1:numel(param_values{k})
s = s+1;
value = param_values{k}(j);

scenario_param{s} = param_names{k};
scenario_value(s) = value;
scenario_name{s} = sprintf('%s_%g',param_names{k},value);

scenario_lambda1(s) = lambda1_base;
scenario_lambda2(s) = lambda2_base;
scenario_omega(s) = omega_base;
scenario_mu(s) = mu1_base;
scenario_chi(s) = chi_base;

switch param_names{k}
case 'Lambda1'
scenario_lambda1(s) = value;
case 'Lambda2'
scenario_lambda2(s) = value;
case 'Omega'
scenario_omega(s) = value;
case 'Mu1'
scenario_mu(s) = value;
case 'Chi'
scenario_chi(s) = value;
end
end
end

fprintf('Baseline: lambda_1 = %g, lambda_2 = %g, omega = %g, mu_1 = %g, chi = %g\n',...
    lambda1_base,lambda2_base,omega_base,mu1_base,chi_base);
fprintf('%d scenarios x %d control costs = %d optimization jobs.\n',...
    num_scenarios,num_cost_functions,num_scenarios*num_cost_functions);

local_cluster = parcluster('local');
num_workers = local_cluster.NumWorkers;

pool = gcp('nocreate');
if isempty(pool)
pool = parpool(local_cluster,num_workers);
elseif pool.NumWorkers ~= num_workers
delete(pool);
pool = parpool(local_cluster,num_workers);
end
fprintf('Parallel pool ready with %d workers (%d physical cores).\n',...
pool.NumWorkers,feature('numcores'));

beta_l_tau = zeros(Tf,NumCurves);
beta_n_tau = zeros(Tf,NumCurves);

parfor r = 1:NumCurves
beta_l_r = Beta_params(r,1:m_beta_l)';
beta_n_r = Beta_params(r,m_beta_l+1:m_beta_l+m_beta_b)';
for k = 1:Tf
beta_l_tau(k,r) = beta_func(tfine(k),beta_l_r,a,haar_L);
beta_n_tau(k,r) = beta_func(tfine(k),beta_n_r,a,haar_L);
end
end

m_max = max(m_u,m_v);
Phi_tau = zeros(Tf,m_max);
for j = 1:m_max
Phi_tau(:,j) = leg(j-1,tfine,a,b);
end


Iw_curves = zeros(Tf,NumCurves);
parfor r = 1:NumCurves
wb_params_r = [wb_sigma_all(r);wb_gammawr_all(r);wb_gammawd_all(r);wb_params_mean(4:9)];
Iw_curves(:,r) = wildbird(tfine,X0_wb_all(r,:)',wb_params_r,Z_w(:,:,r));
end

vj_seeds = zeros(NumCurves,1);
Z_vj = zeros(Tf-1,2,NumCurves);

parfor r = 1:NumCurves
seed_r = mod(double(rng_seeds_success(r))+vj_seed_offset,2^32-1);
if seed_r < 1
seed_r = seed_r+1;
end
vj_seeds(r) = seed_r;
stream_r = RandStream('mt19937ar','Seed',seed_r);
Z_vj(:,:,r) = randn(stream_r,Tf-1,2);
end

fprintf('Fixed V/J Wiener bank created: %d x 2 x %d.\n',Tf-1,NumCurves);
fprintf('sigma_V = %.3f, sigma_J = %.3f\n',sig_Vl,sig_Jl);

save(fullfile(results_dir,'VJ_fixed_noise.mat'), ...
'Z_vj','vj_seeds','vj_seed_offset','sig_Vl','sig_Jl','-v7.3');

theta_zero = zeros(m_u+m_v,1);

[MeanState_no_control,MeanInc_no_control] = ...
mean_sol(theta_zero,tfine,Phi_tau,beta_l_tau,beta_n_tau,...
Iw_curves,Z_p,Z_vj,X0,alpha_ll_all,alpha_ln_all,alpha_nl_all,alpha_nn_all,...
delta_l_all,delta_n_all,N_l,N_n,N_w,phi_all,...
sig_Sl,sig_Il,sig_Cl,sig_Sn,sig_In,sig_Cn,sig_Vl,sig_Jl,...
p,chi_base,mu1_base,dt,m_u,m_v);

num_jobs = num_scenarios*num_cost_functions;
job_scenario = repelem((1:num_scenarios)',num_cost_functions,1);
job_cost = repmat((1:num_cost_functions)',num_scenarios,1);
job_results = cell(num_jobs,1);

fprintf('\nLaunching %d optimization jobs on %d workers (%s)...\n',...
num_jobs,pool.NumWorkers,datestr(now));

parfor job_index = 1:num_jobs

s_job = job_scenario(job_index);
cost_id_job = cost_ids(job_cost(job_index));

job_results{job_index} = optimize_control_job(...
scenario_name{s_job},cost_id_job,theta0,num_GD,tol,alpha_initial,line_growth,...
max_bracket_iterations,line_options,...
tfine,Phi_tau,beta_l_tau,beta_n_tau,Iw_curves,Z_p,Z_vj,X0,BirdPop,...
alpha_ll_all,alpha_ln_all,alpha_nl_all,alpha_nn_all,...
delta_l_all,delta_n_all,N_l,N_n,N_w,phi_all,...
sig_Sl,sig_Il,sig_Cl,sig_Sn,sig_In,sig_Cn,sig_Vl,sig_Jl,...
p,scenario_chi(s_job),scenario_mu(s_job),dt,m_u,m_v,...
scenario_lambda1(s_job),scenario_lambda2(s_job),scenario_omega(s_job));
end

fprintf('\nAll optimization jobs completed (%s).\n',datestr(now));


colors = [0.20 0.60 0.90;0.15 0.75 0.35;0.55 0.35 0.85];
legend_labels = {'Cost 1','Cost 3','Cost 4'};
no_control_color = [0.10 0.10 0.10];
control_line_widths = linspace(4.5,1.8,num_cost_functions);
main_fontsize = 22;
date_fontsize = 22;
reported_data_size = 6;

plot_inputs = struct('tfine',tfine,'tfine_dates',tfine_dates,...
'tdata_month',tdata_month,'tdata_dates',tdata_dates,...
'Data_layer_incidence',Data_layer_incidence,...
'Data_broiler_incidence',Data_broiler_incidence,...
'Data_bird_incidence',Data_bird_incidence,...
'BirdPop',BirdPop);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Save and plot every scenario
for s = 1:num_scenarios

lambda_u = scenario_lambda1(s);
lambda_v = scenario_lambda2(s);
omega = scenario_omega(s);
mu = scenario_mu(s);
chi = scenario_chi(s);

output_folder = fullfile(results_dir,scenario_name{s});
if ~exist(output_folder,'dir')
mkdir(output_folder);
end

theta_all = cell(num_cost_functions,1);
u_all = cell(num_cost_functions,1);
v_all = cell(num_cost_functions,1);
J_history_all = cell(num_cost_functions,1);
gradient_history_all = cell(num_cost_functions,1);
alpha_history_all = cell(num_cost_functions,1);
final_J_all = zeros(num_cost_functions,1);
final_gradient_all = zeros(num_cost_functions,1);

MeanState = cell(num_cost_functions+1,1);
MeanInc = cell(num_cost_functions+1,1);
MeanState{1} = MeanState_no_control;
MeanInc{1} = MeanInc_no_control;

for j = 1:num_cost_functions
result = job_results{(s-1)*num_cost_functions+j};

theta_all{j} = result.theta;
u_all{j} = result.u;
v_all{j} = result.v;
J_history_all{j} = result.J_history;
gradient_history_all{j} = result.gradient_history;
alpha_history_all{j} = result.alpha_history;
final_J_all(j) = result.final_J;
final_gradient_all(j) = result.final_gradient_norm;

MeanState{j+1} = result.MeanState;
MeanInc{j+1} = result.MeanInc;
end

theta_matrix = [theta_all{1},theta_all{2},theta_all{3}];

CumulativeFarm = cell(num_cost_functions+1,1);
BirdInc = cell(num_cost_functions+1,1);
CumulativeBird = cell(num_cost_functions+1,1);

for j = 1:num_cost_functions+1
CumulativeFarm{j} = [cumtrapz(tfine,MeanInc{j}(:,1)),cumtrapz(tfine,MeanInc{j}(:,2))];
BirdInc{j} = [MeanInc{j}(:,1)*BirdPop(1),MeanInc{j}(:,2)*BirdPop(2)];
CumulativeBird{j} = [cumtrapz(tfine,BirdInc{j}(:,1)),cumtrapz(tfine,BirdInc{j}(:,2))];
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Numerical summary of the scenario
Scenario = repmat(string(scenario_name{s}),num_cost_functions,1);
Parameter_Name = repmat(string(scenario_param{s}),num_cost_functions,1);
Parameter_Value = repmat(scenario_value(s),num_cost_functions,1);
Cost = cost_ids(:);
Lambda_U = repmat(lambda_u,num_cost_functions,1);
Lambda_V = repmat(lambda_v,num_cost_functions,1);
Omega = repmat(omega,num_cost_functions,1);
Mu = repmat(mu,num_cost_functions,1);
Chi = repmat(chi,num_cost_functions,1);

Reported_Bird_Layer = repmat(reported_layer,num_cost_functions,1);
Reported_Bird_NonLayer = repmat(reported_nonlayer,num_cost_functions,1);
Reported_Bird_Total = repmat(reported_total,num_cost_functions,1);
NoControl_Bird_Total = repmat(sum(CumulativeBird{1}(end,:)),num_cost_functions,1);

Controlled_Bird_Layer = zeros(num_cost_functions,1);
Controlled_Bird_NonLayer = zeros(num_cost_functions,1);
Controlled_Bird_Total = zeros(num_cost_functions,1);
Layer_Drop_Percent = zeros(num_cost_functions,1);
NonLayer_Drop_Percent = zeros(num_cost_functions,1);
Total_Drop_Percent = zeros(num_cost_functions,1);
Farm_Drop_Percent = zeros(num_cost_functions,1);

Final_J = final_J_all;
Final_Gradient = final_gradient_all;
Final_Alpha = zeros(num_cost_functions,1);
Min_u = zeros(num_cost_functions,1);
Max_u = zeros(num_cost_functions,1);
Min_v = zeros(num_cost_functions,1);
Max_v = zeros(num_cost_functions,1);
Physically_Valid = false(num_cost_functions,1);

farm_no_control = sum(CumulativeFarm{1}(end,:));

for j = 1:num_cost_functions
Min_u(j) = min(u_all{j});
Max_u(j) = max(u_all{j});
Min_v(j) = min(v_all{j});
Max_v(j) = max(v_all{j});
Final_Alpha(j) = alpha_history_all{j}(end);

bird_layer = CumulativeBird{j+1}(end,1);
bird_nonlayer = CumulativeBird{j+1}(end,2);
farm_control = sum(CumulativeFarm{j+1}(end,:));

Controlled_Bird_Layer(j) = bird_layer;
Controlled_Bird_NonLayer(j) = bird_nonlayer;
Controlled_Bird_Total(j) = bird_layer+bird_nonlayer;

Layer_Drop_Percent(j) = 100*(reported_layer-bird_layer)/reported_layer;
NonLayer_Drop_Percent(j) = 100*(reported_nonlayer-bird_nonlayer)/reported_nonlayer;
Total_Drop_Percent(j) = 100*(reported_total-bird_layer-bird_nonlayer)/reported_total;
Farm_Drop_Percent(j) = 100*(farm_no_control-farm_control)/farm_no_control;

Physically_Valid(j) = Min_u(j) >= 0 && Max_u(j) < 1 && ...
Min_v(j) >= 0 && Max_v(j) < 1;
end

Summary = table(Scenario,Parameter_Name,Parameter_Value,Cost,...
Lambda_U,Lambda_V,Omega,Mu,Chi,...
Layer_Drop_Percent,NonLayer_Drop_Percent,Total_Drop_Percent,...
Reported_Bird_Layer,Reported_Bird_NonLayer,Reported_Bird_Total,...
NoControl_Bird_Total,Controlled_Bird_Layer,Controlled_Bird_NonLayer,...
Controlled_Bird_Total,Final_J,Final_Gradient,Final_Alpha,...
Min_u,Max_u,Min_v,Max_v,Farm_Drop_Percent,Physically_Valid);

writetable(Summary,fullfile(output_folder,'Scenario_Summary.csv'));

for j = 1:num_cost_functions
if ~Physically_Valid(j)
fprintf('WARNING: scenario %s, cost %d produced control values outside 0 <= u,v < 1.\n',...
scenario_name{s},cost_ids(j));
end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Solutions used by the figures
no_control = struct('MeanState',MeanState{1},'MeanInc',MeanInc{1},...
'CumulativeFarm',CumulativeFarm{1},'BirdInc',BirdInc{1},...
'CumulativeBird',CumulativeBird{1},'u',zeros(size(tfine)),...
'v',zeros(size(tfine)));

scenario_solutions = cell(1,num_cost_functions);
for j = 1:num_cost_functions
forward = struct('MeanState',MeanState{j+1},'MeanInc',MeanInc{j+1},...
'CumulativeFarm',CumulativeFarm{j+1},'BirdInc',BirdInc{j+1},...
'CumulativeBird',CumulativeBird{j+1},'u',u_all{j},'v',v_all{j});
scenario_solutions{j} = struct('forward',forward,...
'lambda_u',lambda_u,'lambda_v',lambda_v,'omega',omega,...
'JHistory',J_history_all{j},'GradientHistory',gradient_history_all{j},...
'AlphaHistory',alpha_history_all{j},'GradientNorm',final_gradient_all(j));
end

save(fullfile(output_folder,'OH_control_data.mat'),...
'plot_inputs','scenario_solutions','no_control',...
'tfine','tfine_dates','tdata_month','tdata_dates','t_start','t_mid','t_end',...
'theta_all','theta_matrix','u_all','v_all',...
'J_history_all','gradient_history_all','alpha_history_all',...
'final_J_all','final_gradient_all','Summary',...
'MeanState','MeanInc','CumulativeFarm','BirdInc','CumulativeBird',...
'Data_layer_incidence','Data_broiler_incidence',...
'Data_bird_incidence','BirdPop',...
'colors','legend_labels','no_control_color','control_line_widths',...
'main_fontsize','date_fontsize','reported_data_size',...
'p','lambda_u','lambda_v','omega','mu','chi',...
'lambda1_base','lambda2_base','omega_base','mu1_base','chi_base',...
'lambda1_values','lambda2_values','omega_values','mu1_values','chi_values',...
'm_u','m_v','cost_ids','num_cost_functions',...
'alpha_initial','line_growth','max_bracket_iterations',...
'a','b','dt','N_l','N_n','N_w','phi_all','sig_Vl','sig_Jl',...
'vj_seeds','vj_seed_offset','-v7.3');

generate_control_plots(output_folder,scenario_solutions,no_control,plot_inputs);

fprintf('Scenario %s completed. Output saved in %s\n',...
scenario_name{s},output_folder);
end

Step4_Tables_OH();

fprintf('\nAll optimizations, forward solutions, figures and tables completed.\n');
fprintf('Total runtime: %.2f seconds\n',toc);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Functions
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function result = optimize_control_job(...
scenario_label,cost_id,theta0,num_GD,tol,alpha_initial,line_growth,...
max_bracket_iterations,line_options,...
tfine,Phi_tau,beta_l_tau,beta_n_tau,Iw_curves,Z_p,Z_vj,X0,BirdPop,...
alpha_ll_all,alpha_ln_all,alpha_nl_all,alpha_nn_all,...
delta_l_all,delta_n_all,N_l,N_n,N_w,phi_all,...
sig_Sl,sig_Il,sig_Cl,sig_Sn,sig_In,sig_Cn,sig_Vl,sig_Jl,...
p,chi,mu,dt,m_u,m_v,lambda_u,lambda_v,omega)

theta = theta0;
J_history = zeros(num_GD,1);
gradient_history = zeros(num_GD,1);
alpha_history = zeros(num_GD,1);
alpha_seed = alpha_initial;
NumCurves = size(Iw_curves,2);

fprintf('\n[%s | Cost %d] optimization started.\n',scenario_label,cost_id);

for lp = 1:num_GD

J_mean = 0;
gradient = zeros(m_u+m_v,1);

for r = 1:NumCurves
[J_iter,gradient_iter] = Grad(theta,tfine,Phi_tau,...
beta_l_tau(:,r),beta_n_tau(:,r),...
Iw_curves(:,r),Z_p(:,:,r),Z_vj(:,:,r),X0,BirdPop,...
alpha_ll_all(r),alpha_ln_all(r),alpha_nl_all(r),alpha_nn_all(r),...
delta_l_all(r),delta_n_all(r),N_l,N_n,N_w,phi_all(r),...
sig_Sl,sig_Il,sig_Cl,sig_Sn,sig_In,sig_Cn,sig_Vl,sig_Jl,...
p,chi,mu,dt,m_u,m_v,lambda_u,lambda_v,omega,cost_id);

J_mean = J_mean + J_iter;
gradient = gradient + gradient_iter;
end

J_mean = J_mean/NumCurves;
gradient = gradient/NumCurves;
direction = -gradient;

fun = @(aa) MeanJ(theta + aa*direction,tfine,Phi_tau,beta_l_tau,beta_n_tau,...
Iw_curves,Z_p,Z_vj,X0,BirdPop,alpha_ll_all,alpha_ln_all,alpha_nl_all,alpha_nn_all,...
delta_l_all,delta_n_all,N_l,N_n,N_w,phi_all,...
sig_Sl,sig_Il,sig_Cl,sig_Sn,sig_In,sig_Cn,sig_Vl,sig_Jl,...
p,chi,mu,dt,m_u,m_v,lambda_u,lambda_v,omega,cost_id);

alpha_GD = unbounded_line_search(fun,J_mean,alpha_seed,line_growth,...
max_bracket_iterations,line_options);
alpha_seed = alpha_GD;

theta_new = theta + alpha_GD*direction;
relative_change = norm(theta_new-theta,inf)/max(1,norm(theta,inf));

J_history(lp) = J_mean;
gradient_history(lp) = norm(gradient);
alpha_history(lp) = alpha_GD;

fprintf(['[%s | Cost %d] Iteration %3d, J = %12.6f, ' ...
'||grad J|| = %12.6f, change = %10.3e, alpha = %10.3e\n'],...
scenario_label,cost_id,lp,J_mean,norm(gradient),relative_change,alpha_GD);

theta = theta_new;

if relative_change < tol
break
end
end

num_iter = lp;
J_history = J_history(1:num_iter);
gradient_history = gradient_history(1:num_iter);
alpha_history = alpha_history(1:num_iter);

u_vals = u(tfine,theta(1:m_u),m_u,tfine(1),tfine(end));
v_vals = u(tfine,theta(m_u+1:m_u+m_v),m_v,tfine(1),tfine(end));

final_J = 0;
final_gradient = zeros(m_u+m_v,1);

for r = 1:NumCurves
[J_iter,gradient_iter] = Grad(theta,tfine,Phi_tau,...
beta_l_tau(:,r),beta_n_tau(:,r),...
Iw_curves(:,r),Z_p(:,:,r),Z_vj(:,:,r),X0,BirdPop,...
alpha_ll_all(r),alpha_ln_all(r),alpha_nl_all(r),alpha_nn_all(r),...
delta_l_all(r),delta_n_all(r),N_l,N_n,N_w,phi_all(r),...
sig_Sl,sig_Il,sig_Cl,sig_Sn,sig_In,sig_Cn,sig_Vl,sig_Jl,...
p,chi,mu,dt,m_u,m_v,lambda_u,lambda_v,omega,cost_id);

final_J = final_J + J_iter;
final_gradient = final_gradient + gradient_iter;
end

final_J = final_J/NumCurves;
final_gradient = final_gradient/NumCurves;

[MeanState,MeanInc] = mean_sol(theta,tfine,Phi_tau,beta_l_tau,beta_n_tau,...
Iw_curves,Z_p,Z_vj,X0,alpha_ll_all,alpha_ln_all,alpha_nl_all,alpha_nn_all,...
delta_l_all,delta_n_all,N_l,N_n,N_w,phi_all,...
sig_Sl,sig_Il,sig_Cl,sig_Sn,sig_In,sig_Cn,sig_Vl,sig_Jl,...
p,chi,mu,dt,m_u,m_v);

result = struct();
result.theta = theta;
result.u = u_vals;
result.v = v_vals;
result.J_history = J_history;
result.gradient_history = gradient_history;
result.alpha_history = alpha_history;
result.final_J = final_J;
result.final_gradient_norm = norm(final_gradient);
result.MeanState = MeanState;
result.MeanInc = MeanInc;

fprintf('[%s | Cost %d] completed. Final J = %.6f, ||grad J|| = %.6f\n',...
scenario_label,cost_id,final_J,norm(final_gradient));

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function alpha = unbounded_line_search(fun,f0,alpha_initial,growth,...
max_bracket_iterations,options)

alpha_trial = alpha_initial;
f_trial = fun(alpha_trial);

shrink_iteration = 0;
while f_trial >= f0 && shrink_iteration < max_bracket_iterations
alpha_trial = alpha_trial/growth;
f_trial = fun(alpha_trial);
shrink_iteration = shrink_iteration+1;
end

if f_trial >= f0
alpha = 0;
return
end

alpha_upper = alpha_trial*growth;
f_upper = fun(alpha_upper);
alpha_lower = 0;
bracket_iteration = 0;

while f_upper < f_trial
alpha_lower = alpha_trial;
alpha_trial = alpha_upper;
f_trial = f_upper;
alpha_upper = alpha_upper*growth;
f_upper = fun(alpha_upper);
bracket_iteration = bracket_iteration+1;
if bracket_iteration >= max_bracket_iterations
error('Unable to bracket a finite line-search minimum.')
end
end

alpha = fminbnd(fun,alpha_lower,alpha_upper,options);
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function J_mean = MeanJ(...
theta,tfine,Phi_tau,beta_l_tau,beta_n_tau,...
Iw_curves,Z_p,Z_vj,X0,BirdPop,alpha_ll_all,alpha_ln_all,alpha_nl_all,alpha_nn_all,...
delta_l_all,delta_n_all,N_l,N_n,N_w,phi_all,...
sig_Sl,sig_Il,sig_Cl,sig_Sn,sig_In,sig_Cn,sig_Vl,sig_Jl,...
p,chi,mu,dt,m_u,m_v,lambda_u,lambda_v,omega,num_control_fun)

NumCurves = size(Iw_curves,2);

J_mean = 0;

for r = 1:NumCurves

J_iter = PathJ(theta,tfine,Phi_tau,beta_l_tau(:,r),beta_n_tau(:,r),...
Iw_curves(:,r),Z_p(:,:,r),Z_vj(:,:,r),X0,BirdPop,...
alpha_ll_all(r),alpha_ln_all(r),alpha_nl_all(r),alpha_nn_all(r),...
delta_l_all(r),delta_n_all(r),N_l,N_n,N_w,phi_all(r),...
sig_Sl,sig_Il,sig_Cl,sig_Sn,sig_In,sig_Cn,sig_Vl,sig_Jl,...
p,chi,mu,dt,m_u,m_v,lambda_u,lambda_v,omega,num_control_fun);

if ~isfinite(J_iter)
J_mean = Inf;
return
end

J_mean = J_mean + J_iter;

end

J_mean = J_mean/NumCurves;

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PATH OBJECTIVE FOR LINE SEARCH
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function J_iter = PathJ(...
theta,tfine,Phi_tau,beta_l_tau,beta_n_tau,...
I_w,Zp,Zvj,X0,BirdPop,alpha_ll,alpha_ln,alpha_nl,alpha_nn,...
delta_l,delta_n,N_l,N_n,N_w,phi,...
sig_Sl,sig_Il,sig_Cl,sig_Sn,sig_In,sig_Cn,sig_Vl,sig_Jl,...
p,chi,mu,dt,m_u,m_v,lambda_u,lambda_v,omega,num_control_fun)

u_vals = Phi_tau(:,1:m_u)*theta(1:m_u);
v_vals = Phi_tau(:,1:m_v)*theta(m_u+1:m_u+m_v);

if any(u_vals < 0) || any(v_vals < 0)
J_iter = Inf;
return
end

Tf = length(tfine);

Sl = X0(3);
Vl = 0;
Il = X0(5);
Jl = 0;
Cl = X0(7);

Sn = X0(4);
In = X0(6);
Cn = X0(8);

J_iter = 0;
sqdt = sqrt(dt);

for k = 1:Tf-1

u_t = u_vals(k);
v_t = v_vals(k);

A = beta_l_tau(k)*(1-u_t)*I_w(k)/N_w ...
+ alpha_ll*(Il+(1-mu)*Jl)/N_l ...
+ alpha_ln*In/N_n;

B = beta_n_tau(k)*(1-u_t)*I_w(k)/N_w ...
+ alpha_nl*(Il+(1-mu)*Jl)/N_l ...
+ alpha_nn*In/N_n;

dW_Sl = sqdt*Zp(k,1);
dW_Il = sqdt*Zp(k,2);
dW_Cl = sqdt*Zp(k,3);
dW_Sn = sqdt*Zp(k,4);
dW_In = sqdt*Zp(k,5);
dW_Cn = sqdt*Zp(k,6);
dW_Vl = sqdt*Zvj(k,1);
dW_Jl = sqdt*Zvj(k,2);

Sl_new = Sl + (-Sl*(A+p*v_t)+delta_l*Cl)*dt + sig_Sl*Sl*dW_Sl;
Vl_new = Vl + (p*v_t*Sl-(1-chi)*Vl*A)*dt + sig_Vl*Vl*dW_Vl;
Il_new = (Il + Sl*A*dt + sig_Il*Il*dW_Il)/(1+phi*dt);
Jl_new = (Jl + (1-chi)*Vl*A*dt + sig_Jl*Jl*dW_Jl)/(1+phi*dt);
Cl_new = (Cl + phi*(Il+Jl)*dt + sig_Cl*Cl*dW_Cl)/(1+delta_l*dt);

Sn_new = Sn + (-Sn*B+delta_n*Cn)*dt + sig_Sn*Sn*dW_Sn;
In_new = (In + Sn*B*dt + sig_In*In*dW_In)/(1+phi*dt);
Cn_new = (Cn + phi*In*dt + sig_Cn*Cn*dW_Cn)/(1+delta_n*dt);

C = Sl + (1-chi)*Vl;
D = BirdPop(1)*(C*A) + BirdPop(2)*(Sn*B);   % birds, not farms
E = phi*(BirdPop(1)*(Il+Jl) + BirdPop(2)*In);   % culled birds

J_iter = J_iter + (D + omega*E ...
+ lambda_u*control_cost(u_t,num_control_fun) ...
+ lambda_v*control_cost(v_t,num_control_fun))*dt;

Sl = Sl_new;
Vl = Vl_new;
Il = Il_new;
Jl = Jl_new;
Cl = Cl_new;

Sn = Sn_new;
In = In_new;
Cn = Cn_new;

if ~isreal(J_iter) || ~isfinite(J_iter)
J_iter = Inf;
return
end

end

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [J_iter,gradient_iter] = Grad(...
theta,tfine,Phi_tau,beta_l_tau,beta_n_tau,...
I_w,Zp,Zvj,X0,BirdPop,alpha_ll,alpha_ln,alpha_nl,alpha_nn,...
delta_l,delta_n,N_l,N_n,N_w,phi,...
sig_Sl,sig_Il,sig_Cl,sig_Sn,sig_In,sig_Cn,sig_Vl,sig_Jl,...
p,chi,mu,dt,m_u,m_v,lambda_u,lambda_v,omega,num_control_fun)

Tf = length(tfine);
ntheta = m_u+m_v;

Sl = X0(3);
Vl = 0;
Il = X0(5);
Jl = 0;
Cl = X0(7);
Sn = X0(4);
In = X0(6);
Cn = X0(8);

Sltheta = zeros(ntheta,1);
Vltheta = zeros(ntheta,1);
Iltheta = zeros(ntheta,1);
Jltheta = zeros(ntheta,1);
Cltheta = zeros(ntheta,1);

Sntheta = zeros(ntheta,1);
Intheta = zeros(ntheta,1);
Cntheta = zeros(ntheta,1);

J_iter = 0;
gradient_iter = zeros(ntheta,1);

sqdt = sqrt(dt);

for k = 1:Tf-1

basis_u = Phi_tau(k,1:m_u)';
basis_v = Phi_tau(k,1:m_v)';

phi_u = [basis_u;zeros(m_v,1)];
phi_v = [zeros(m_u,1);basis_v];

u_t = basis_u'*theta(1:m_u);
v_t = basis_v'*theta(m_u+1:m_u+m_v);

beta_l = beta_l_tau(k);
beta_n = beta_n_tau(k);
Iw = I_w(k);

A = beta_l*(1-u_t)*Iw/N_w ...
+ alpha_ll*(Il+(1-mu)*Jl)/N_l ...
+ alpha_ln*In/N_n;

B = beta_n*(1-u_t)*Iw/N_w ...
+ alpha_nl*(Il+(1-mu)*Jl)/N_l ...
+ alpha_nn*In/N_n;

AA = -beta_l*Iw/N_w*phi_u ...
+ alpha_ll/N_l*(Iltheta+(1-mu)*Jltheta) ...
+ alpha_ln/N_n*Intheta;

BB = -beta_n*Iw/N_w*phi_u ...
+ alpha_nl/N_l*(Iltheta+(1-mu)*Jltheta) ...
+ alpha_nn/N_n*Intheta;

dW_Sl = sqdt*Zp(k,1);
dW_Il = sqdt*Zp(k,2);
dW_Cl = sqdt*Zp(k,3);
dW_Sn = sqdt*Zp(k,4);
dW_In = sqdt*Zp(k,5);
dW_Cn = sqdt*Zp(k,6);
dW_Vl = sqdt*Zvj(k,1);
dW_Jl = sqdt*Zvj(k,2);

Sl_new = Sl + (-Sl*(A+p*v_t)+delta_l*Cl)*dt + sig_Sl*Sl*dW_Sl;
Vl_new = Vl + (p*v_t*Sl-(1-chi)*Vl*A)*dt + sig_Vl*Vl*dW_Vl;
Il_new = (Il + Sl*A*dt + sig_Il*Il*dW_Il)/(1+phi*dt);
Jl_new = (Jl + (1-chi)*Vl*A*dt + sig_Jl*Jl*dW_Jl)/(1+phi*dt);
Cl_new = (Cl + phi*(Il+Jl)*dt + sig_Cl*Cl*dW_Cl)/(1+delta_l*dt);
Sn_new = Sn + (-Sn*B+delta_n*Cn)*dt + sig_Sn*Sn*dW_Sn;
In_new = (In + Sn*B*dt + sig_In*In*dW_In)/(1+phi*dt);
Cn_new = (Cn + phi*In*dt + sig_Cn*Cn*dW_Cn)/(1+delta_n*dt);

Sltheta_new = Sltheta + (-Sltheta*(A+p*v_t)-Sl*(AA+p*phi_v)+delta_l*Cltheta)*dt ...
    +sig_Sl*Sltheta*dW_Sl;
Vltheta_new = Vltheta + (p*Sl*phi_v+p*v_t*Sltheta-(1-chi)*Vltheta*A-(1-chi)*Vl*AA)*dt ...
    + sig_Vl*Vltheta*dW_Vl;
Iltheta_new = (Iltheta + (Sltheta*A+Sl*AA)*dt + sig_Il*Iltheta*dW_Il)/(1+phi*dt);
Jltheta_new = (Jltheta + (1-chi)*(Vltheta*A+Vl*AA)*dt + sig_Jl*Jltheta*dW_Jl)/(1+phi*dt);
Cltheta_new = (Cltheta + phi*(Iltheta+Jltheta)*dt + sig_Cl*Cltheta*dW_Cl)/(1+delta_l*dt);
Sntheta_new = Sntheta + (-Sntheta*B-Sn*BB+delta_n*Cntheta)*dt + sig_Sn*Sntheta*dW_Sn;
Intheta_new = (Intheta + (Sntheta*B+Sn*BB)*dt + sig_In*Intheta*dW_In)/(1+phi*dt);
Cntheta_new = (Cntheta + phi*Intheta*dt + sig_Cn*Cntheta*dW_Cn)/(1+delta_n*dt);

C = Sl + (1-chi)*Vl;
D = BirdPop(1)*(C*A) + BirdPop(2)*(Sn*B);   % birds, not farms
E = phi*(BirdPop(1)*(Il+Jl) + BirdPop(2)*In);   % culled birds

J_iter = J_iter + (D + omega*E + lambda_u*control_cost(u_t,num_control_fun) ...
+ lambda_v*control_cost(v_t,num_control_fun))*dt;

CC = Sltheta + (1-chi)*Vltheta;

DD = BirdPop(1)*(CC*A + C*AA) + BirdPop(2)*(Sntheta*B + Sn*BB);   % d(D)/dtheta
EE = phi*(BirdPop(1)*(Iltheta+Jltheta) + BirdPop(2)*Intheta);   % d(E)/dtheta

gradient_iter = gradient_iter + (DD + omega*EE + lambda_u*g(u_t,num_control_fun)*phi_u ...
+ lambda_v*g(v_t,num_control_fun)*phi_v)*dt;

Sl = Sl_new;
Vl = Vl_new;
Il = Il_new;
Jl = Jl_new;
Cl = Cl_new;
Sn = Sn_new;
In = In_new;
Cn = Cn_new;

Sltheta = Sltheta_new;
Vltheta = Vltheta_new;
Iltheta = Iltheta_new;
Jltheta = Jltheta_new;
Cltheta = Cltheta_new;
Sntheta = Sntheta_new;
Intheta = Intheta_new;
Cntheta = Cntheta_new;

end

end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function I_w = wildbird(tfine,X0_wb,wb_params,Zw)

sigma_w = wb_params(1);
gamma_wr = wb_params(2);
gamma_wd = wb_params(3);
A1 = wb_params(4);
A2 = wb_params(5);
t0_w = wb_params(6);
eta_w = wb_params(7);
mu_w = wb_params(8);
dt = wb_params(9);

N_a = (A1+A2)/2;

Tf = length(tfine);

S_w = zeros(Tf,1);
I_w = zeros(Tf,1);

S_w(1) = X0_wb(1);
I_w(1) = X0_wb(2);

sqdt = sqrt(dt);

for k = 1:Tf-1
t = tfine(k);
A = (A2-A1)/2*(pi/6)*cos((pi/6)*t-t0_w);
B = -sigma_w*S_w(k)*I_w(k)/N_a + gamma_wr*I_w(k) + A;
C = sigma_w*S_w(k)*I_w(k)/N_a - gamma_wr*I_w(k) - gamma_wd*I_w(k);
dW_S = sqdt*Zw(k,1);
dW_I = sqdt*Zw(k,2);
S_w(k+1) = S_w(k) + B*dt + mu_w*S_w(k)*dW_S;
I_w(k+1) = I_w(k) + C*dt + eta_w*I_w(k)*dW_I;
end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [MeanState,MeanInc] = mean_sol(...
theta,tfine,Phi_tau,beta_l_tau,beta_n_tau,...
Iw_curves,Z_p,Z_vj,X0,alpha_ll_all,alpha_ln_all,alpha_nl_all,alpha_nn_all,...
delta_l_all,delta_n_all,N_l,N_n,N_w,phi_all,...
sig_Sl,sig_Il,sig_Cl,sig_Sn,sig_In,sig_Cn,sig_Vl,sig_Jl,...
p,chi,mu,dt,m_u,m_v)

NumCurves = size(Iw_curves,2);

MeanState = zeros(length(tfine),8);
MeanInc = zeros(length(tfine),2);

for r = 1:NumCurves

[Sl,Vl,Il,Jl,Cl,Sn,In,Cn,inc_l,inc_n] = ...
forward_sol(...
theta,Phi_tau,beta_l_tau(:,r),beta_n_tau(:,r),...
Iw_curves(:,r),Z_p(:,:,r),Z_vj(:,:,r),X0,...
alpha_ll_all(r),alpha_ln_all(r),alpha_nl_all(r),alpha_nn_all(r),...
delta_l_all(r),delta_n_all(r),N_l,N_n,N_w,phi_all(r),...
sig_Sl,sig_Il,sig_Cl,sig_Sn,sig_In,sig_Cn,sig_Vl,sig_Jl,...
p,chi,mu,dt,m_u,m_v);

State = [Sl,Vl,Il,Jl,Cl,Sn,In,Cn];
Inc = [inc_l,inc_n];

MeanState = MeanState + State;

MeanInc = MeanInc + Inc;

end

MeanState = MeanState/NumCurves;
MeanInc = MeanInc/NumCurves;

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% CONTROLLED POULTRY FORWARD SYSTEM
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [Sl,Vl,Il,Jl,Cl,Sn,In,Cn,inc_l,inc_n] = ...
forward_sol(...
theta,Phi_tau,beta_l_tau,beta_n_tau,I_w,Zp,Zvj,X0,...
alpha_ll,alpha_ln,alpha_nl,alpha_nn,...
delta_l,delta_n,N_l,N_n,N_w,phi,...
sig_Sl,sig_Il,sig_Cl,sig_Sn,sig_In,sig_Cn,sig_Vl,sig_Jl,...
p,chi,mu,dt,m_u,m_v)

Tf = length(I_w);

Sl = zeros(Tf,1);
Vl = zeros(Tf,1);
Il = zeros(Tf,1);
Jl = zeros(Tf,1);
Cl = zeros(Tf,1);

Sn = zeros(Tf,1);
In = zeros(Tf,1);
Cn = zeros(Tf,1);

inc_l = zeros(Tf,1);
inc_n = zeros(Tf,1);

Sl(1) = X0(3);
Vl(1) = 0;
Il(1) = X0(5);
Jl(1) = 0;
Cl(1) = X0(7);

Sn(1) = X0(4);
In(1) = X0(6);
Cn(1) = X0(8);

sqdt = sqrt(dt);

for k = 1:Tf-1

basis_u = Phi_tau(k,1:m_u)';
basis_v = Phi_tau(k,1:m_v)';

u_t = basis_u'*theta(1:m_u);
v_t = basis_v'*theta(m_u+1:m_u+m_v);

A = beta_l_tau(k)*(1-u_t)*I_w(k)/N_w ...
+ alpha_ll*(Il(k)+(1-mu)*Jl(k))/N_l ...
+ alpha_ln*In(k)/N_n;

B = beta_n_tau(k)*(1-u_t)*I_w(k)/N_w ...
+ alpha_nl*(Il(k)+(1-mu)*Jl(k))/N_l ...
+ alpha_nn*In(k)/N_n;

dW_Sl = sqdt*Zp(k,1);
dW_Il = sqdt*Zp(k,2);
dW_Cl = sqdt*Zp(k,3);
dW_Sn = sqdt*Zp(k,4);
dW_In = sqdt*Zp(k,5);
dW_Cn = sqdt*Zp(k,6);
dW_Vl = sqdt*Zvj(k,1);
dW_Jl = sqdt*Zvj(k,2);

Sl(k+1) = Sl(k) + ...
(-Sl(k)*(A+p*v_t)+delta_l*Cl(k))*dt ...
+ sig_Sl*Sl(k)*dW_Sl;

Vl(k+1) = Vl(k) + ...
(p*v_t*Sl(k)-(1-chi)*Vl(k)*A)*dt ...
+ sig_Vl*Vl(k)*dW_Vl;

Il(k+1) = (Il(k)+Sl(k)*A*dt ...
+ sig_Il*Il(k)*dW_Il)/(1+phi*dt);

Jl(k+1) = (Jl(k)+(1-chi)*Vl(k)*A*dt ...
+ sig_Jl*Jl(k)*dW_Jl)/(1+phi*dt);

Cl(k+1) = (Cl(k)+phi*(Il(k)+Jl(k))*dt ...
+ sig_Cl*Cl(k)*dW_Cl)/(1+delta_l*dt);

Sn(k+1) = Sn(k) + ...
(-Sn(k)*B+delta_n*Cn(k))*dt ...
+ sig_Sn*Sn(k)*dW_Sn;

In(k+1) = (In(k)+Sn(k)*B*dt ...
+ sig_In*In(k)*dW_In)/(1+phi*dt);

Cn(k+1) = (Cn(k)+phi*In(k)*dt ...
+ sig_Cn*Cn(k)*dW_Cn)/(1+delta_n*dt);

inc_l(k) = (Sl(k)+(1-chi)*Vl(k))*A;
inc_n(k) = Sn(k)*B;

end

basis_u = Phi_tau(end,1:m_u)';

u_t = basis_u'*theta(1:m_u);

A = beta_l_tau(end)*(1-u_t)*I_w(end)/N_w ...
+ alpha_ll*(Il(end)+(1-mu)*Jl(end))/N_l ...
+ alpha_ln*In(end)/N_n;

B = beta_n_tau(end)*(1-u_t)*I_w(end)/N_w ...
+ alpha_nl*(Il(end)+(1-mu)*Jl(end))/N_l ...
+ alpha_nn*In(end)/N_n;

inc_l(end) = (Sl(end)+(1-chi)*Vl(end))*A;
inc_n(end) = Sn(end)*B;

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% CONTROL FUNCTIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function yy = u(t,theta,m,a,b)

yy = zeros(size(t));

for j = 1:m
yy = yy + theta(j).*leg(j-1,t,a,b);
end

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function P = leg(j,t,a,b)

x = (2.*t-a-b)./(b-a);

if j == 0

P = ones(size(t));

elseif j == 1

P = x;

else

P1 = ones(size(t));
P2 = x;

for k = 2:j

P3 = ((2*(k-1)+1).*x.*P2-(k-1).*P1)./k;

P1 = P2;
P2 = P3;

end

P = P3;

end

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function Control = g(u_val,num_control_fun)

switch num_control_fun

case 1
Control = u_val./(1-u_val);

case 3
Control = 2*u_val./(1-u_val.^2);

case 4
Control = -log(1-u_val) + u_val./(1-u_val);

otherwise
error('Invalid control cost number.')

end

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function C = control_cost(u_val,num_control_fun)

switch num_control_fun

case 1
C = -u_val-log(1-u_val);

case 3
C = -log(1-u_val.^2);

case 4
C = -u_val.*log(1-u_val);

otherwise
error('Invalid control cost number.')

end

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function yy = beta_func(t,theta,a,L)

m = length(theta);

max_level = round(log2(m));

tau = t-a;

scale = 2^max_level;

z = (scale*tau)/L;

k = floor(z);

if k >= scale
k = scale-1;
end

if k < 0

yy = 0;

else

idx = k+1;

yy = theta(idx)*scale;

end

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [Data_bird_incidence,BirdPop] = load_bird_case_data(tau_dates,project_dir)

data_file = resolve_input_file(project_dir,'Poultry by State (formated).xlsx');
T = readtable(data_file,'VariableNamingRule','preserve');

state = string(T.('State'));
for i = 2:numel(state)
if ismissing(state(i)) || strlength(strtrim(state(i))) == 0
state(i) = state(i-1);
end
end

confirmed = T.('Confirmed');
if ~isdatetime(confirmed)
if isnumeric(confirmed)
confirmed = datetime(confirmed,'ConvertFrom','excel');
else
confirmed = datetime(string(confirmed),'InputFormat','yyyy-MM-dd');
end
end
confirmed_month = dateshift(confirmed,'start','month');

production = lower(string(T.('Production')));
flock_size = to_double(T{:, 'Flock Size'});
is_oh = strcmpi(strtrim(state),'Ohio');
is_layer = contains(production,'egg') & flock_size > 20000;
valid = is_oh & ~isnat(confirmed_month) & ~isnan(flock_size);

BirdPop = [ ...
mean(flock_size(valid & is_layer),'omitnan'), ...
mean(flock_size(valid & ~is_layer),'omitnan')];

n_months = numel(tau_dates);
Data_bird_incidence = zeros(n_months,2);

for month_idx = 1:n_months
in_month = valid & confirmed_month == dateshift(tau_dates(month_idx),'start','month');
rows1 = in_month & is_layer;
rows2 = in_month & ~is_layer;
Data_bird_incidence(month_idx,1) = sum(flock_size(rows1),'omitnan');
Data_bird_incidence(month_idx,2) = sum(flock_size(rows2),'omitnan');
end

end
function values = to_double(values)

if isnumeric(values)
values = double(values);
else
values = str2double(erase(string(values),','));
end

values = values(:);

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function file_path = resolve_input_file(project_dir,file_name)

root_candidate = fullfile(project_dir,file_name);
legacy_candidate = fullfile(project_dir,'OH',file_name);

if isfile(root_candidate)
file_path = root_candidate;
elseif isfile(legacy_candidate)
file_path = legacy_candidate;
else
error('Missing input file: %s',file_name);
end

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function generate_control_plots(output_folder,solutions,no_control,data)

data_red = [0.85 0.00 0.00];
colors = [0.20 0.60 0.90; 0.15 0.75 0.35; 0.55 0.35 0.85];
no_control_color = [0.10 0.10 0.10];


dates = data.tfine_dates;
obs_dates = data.tdata_dates;
t_start = dates(1);
t_end = dates(end);
t_mid = t_start + (t_end-t_start)/2;
labels = {'Control 1','Control 2','Control 3'};

target_dir = output_folder;
if ~exist(target_dir,'dir'); mkdir(target_dir); end

font_size = 22;
fig = local_new_figure(12,6.5,font_size);
fields = {'u','v'};
titles = {'$u(t)$','$v(t)$'};
for k=1:2
subplot(1,2,k); hold on
for s=1:3
plot(dates,solutions{s}.forward.(fields{k}),'LineWidth',2.8,...
'Color',colors(s,:),'DisplayName',labels{s});
end
title(titles{k},'Interpreter','latex','FontSize',font_size)
ax = gca;
local_position_square_subplot(ax,1,2,k);
local_date_axis(ax,t_start,t_mid,t_end,font_size,-0.015)
if k==2
lgd=legend('show','Location','northeast','Interpreter','latex', ...
'Orientation','vertical','FontSize',font_size,'Color','none','Box','on', ...
'AutoUpdate','off');
local_boxed_legend(lgd,ax,'northeast');
end
end
local_save(fig,fullfile(target_dir,'OH_Control_Functions.pdf'));

fig = local_new_figure(12,6.5,font_size);
for k=1:2
subplot(1,2,k); hold on
observed = cumsum(local_group(data,k,'farm'));
plot(obs_dates(1:numel(observed)),observed,'o','Color',data_red,...
'MarkerFaceColor','none','MarkerSize',6,'LineWidth',1.7,...
'DisplayName','Reported Data');
plot(dates,no_control.CumulativeFarm(:,k),'--','Color',no_control_color,...
'LineWidth',2.2,'DisplayName','Model Fit');
for s=1:3
plot(dates,solutions{s}.forward.CumulativeFarm(:,k),'LineWidth',2.4,...
'Color',colors(s,:),'DisplayName',labels{s});
end
if k==1; ylabel('Cumulative Farm Count','Interpreter','latex','FontSize',font_size); end
title(local_title(k),'Interpreter','latex','FontSize',font_size)
ax = gca;
local_position_square_subplot(ax,1,2,k);
local_date_axis(ax,t_start,t_mid,t_end,font_size)
if k==1
lgd=legend('show','Location','northwest','Interpreter','latex', ...
'Orientation','vertical','FontSize',font_size,'Color','none','Box','on', ...
'AutoUpdate','off');
local_boxed_legend(lgd,ax,'northwest');
end
end
local_save(fig,fullfile(target_dir,'OH_Cumulative_Farm_Count.pdf'));

fig = local_new_figure(12,6.5,font_size);
for k=1:2
subplot(1,2,k); hold on
observed = cumsum(data.Data_bird_incidence(:,k));
plot(obs_dates(1:numel(observed)),observed,'d','Color',data_red,...
'MarkerFaceColor','none','MarkerSize',6,'LineWidth',1.7,...
'DisplayName','Reported Data');
for s=1:3
plot(dates,solutions{s}.forward.CumulativeBird(:,k),'LineWidth',2.4,...
'Color',colors(s,:),'DisplayName',labels{s});
end
if k==1; ylabel('Cumulative Domestic Bird Count','Interpreter','latex','FontSize',font_size); end
title(local_title(k),'Interpreter','latex','FontSize',font_size)
ax = gca;
local_position_square_subplot(ax,1,2,k);
local_date_axis(ax,t_start,t_mid,t_end,font_size)
if k==1
lgd=legend('show','Location','northwest','Interpreter','latex', ...
'Orientation','vertical','FontSize',font_size,'Color','none','Box','on', ...
'AutoUpdate','off');
local_boxed_legend(lgd,ax,'northwest');
end
end
local_save(fig,fullfile(target_dir,'OH_Cumulative_Domestic_Bird_Count.pdf'));

fig = local_new_figure(12,12,font_size);
matrix_marker_sizes = [8 6 4];
matrix_offsets = linspace(-6,6,4);
for row=1:2
for k=1:2
subplot(2,2,(row-1)*2+k); hold on
if row==1
observed = cumsum(local_group(data,k,'farm'));
plot(obs_dates(1:numel(observed)),observed,'o','Color',data_red,...
'MarkerFaceColor','none','MarkerSize',5.5,'LineWidth',1.5,...
'DisplayName','Reported Data');
plot(dates,no_control.CumulativeFarm(:,k),'--','Color',no_control_color,...
'LineWidth',2,'DisplayName','No Control');
for s=1:3
sample_dates = obs_dates(1:numel(observed));
values = local_monthly_sample(dates, ...
solutions{s}.forward.CumulativeFarm(:,k),sample_dates);
plot(sample_dates+days(matrix_offsets(s)),round(values),'o', ...
'LineStyle','none','Color',colors(s,:), ...
'MarkerSize',matrix_marker_sizes(s), ...
'MarkerFaceColor',colors(s,:),'MarkerEdgeColor',colors(s,:), ...
'LineWidth',1.5,'DisplayName',labels{s});
end
if k==1; ylabel('Cumulative Farm Count','Interpreter','latex','FontSize',font_size); end
else
observed = cumsum(data.Data_bird_incidence(:,k));
plot(obs_dates(1:numel(observed)),observed,'d','Color',data_red,...
'MarkerFaceColor','none','MarkerSize',5.5,'LineWidth',1.5,...
'DisplayName','Reported Data');
for s=1:3
sample_dates = obs_dates(1:numel(observed));
values = local_monthly_sample(dates, ...
solutions{s}.forward.CumulativeBird(:,k),sample_dates);
plot(sample_dates+days(matrix_offsets(s)),round(values),'d', ...
'LineStyle','none','Color',colors(s,:), ...
'MarkerSize',matrix_marker_sizes(s), ...
'MarkerFaceColor',colors(s,:),'MarkerEdgeColor',colors(s,:), ...
'LineWidth',1.5,'DisplayName',labels{s});
end
if k==1; ylabel('Cumulative Domestic Bird Count','Interpreter','latex','FontSize',font_size); end
end
if row==1; title(local_title(k),'Interpreter','latex','FontSize',font_size); end
ax = gca;
local_position_square_subplot(ax,2,2,(row-1)*2+k);
local_date_axis(ax,t_start,t_mid,t_end,font_size,-0.015)
if k==1
lgd=legend('show','Location','northwest','Interpreter','latex', ...
'Orientation','vertical','FontSize',font_size,'Color','none','Box','on', ...
'AutoUpdate','off');
local_boxed_legend(lgd,ax,'northwest');
end
end
end
local_save(fig,fullfile(target_dir,'OH_Cumulative_Control_Matrix.pdf'));
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function values = local_monthly_sample(model_dates,model_values,observation_dates)

x_model = days(model_dates-model_dates(1));
x_observed = days(observation_dates-model_dates(1));
values = interp1(x_model,model_values,x_observed,'linear','extrap');
end

function values = local_group(data,k,kind)
if strcmp(kind,'farm')
if k==1
values = data.Data_layer_incidence(:);
else
values = data.Data_broiler_incidence(:);
end
else
values = data.Data_bird_incidence(:,k);
end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function s = local_title(k)
if k==1; s='Layer'; else; s='Non-layer'; end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function fig = local_new_figure(width,height,font_size)
fig = figure('Visible','off','Color','w','Units','inches', ...
'Position',[1 1 width height], ...
'DefaultAxesFontSize',font_size,'DefaultTextFontSize',font_size, ...
'DefaultAxesLabelFontSizeMultiplier',1,'DefaultAxesTitleFontSizeMultiplier',1, ...
'DefaultTextInterpreter','latex','DefaultAxesTickLabelInterpreter','latex', ...
'DefaultLegendInterpreter','latex');

setappdata(fig,'ExportSizeInches',[width height]);
end

function local_date_axis(ax,t_start,t_mid,t_end,fs,date_y)

if nargin<6; date_y = -0.030; end
set(ax,'FontSize',fs,'TickLabelInterpreter','latex','Box','on', ...
'LineWidth',1.1,'Layer','top')
xlim(ax,[t_start t_end])
xticks(ax,[t_start t_mid t_end])
xticklabels(ax,[])
try
xtickangle(ax,0)
catch
end
grid(ax,'off')

date_fs = fs;
text(ax,0,date_y,datestr(t_start,'mmm yyyy'), ...
'Units','normalized','HorizontalAlignment','left', ...
'VerticalAlignment','top','Interpreter','latex', ...
'FontSize',date_fs,'Clipping','off');
text(ax,0.5,date_y,datestr(t_mid,'mmm yyyy'), ...
'Units','normalized','HorizontalAlignment','center', ...
'VerticalAlignment','top','Interpreter','latex', ...
'FontSize',date_fs,'Clipping','off');
text(ax,1,date_y,datestr(t_end,'mmm yyyy'), ...
'Units','normalized','HorizontalAlignment','right', ...
'VerticalAlignment','top','Interpreter','latex', ...
'FontSize',date_fs,'Clipping','off');
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function local_position_square_subplot(ax,n_rows,n_cols,idx)

set(ax,'Units','inches')

if n_rows==1 && n_cols==2
positions = [ ...
1.15, 1.05, 4.35, 4.35; ...
6.50, 1.05, 4.35, 4.35];
set(ax,'Position',positions(idx,:));

elseif n_rows==2 && n_cols==2
col = mod(idx-1,2)+1;
row = floor((idx-1)/2)+1;
x_positions = [1.15, 6.50];
y_positions = [6.60, 1.05];
set(ax,'Position',[x_positions(col),y_positions(row),4.35,4.35]);
end

local_square_axes(ax);
pbaspect(ax,[1 1 1]);

pos = get(ax,'Position');
canvas_size = getappdata(ancestor(ax,'figure'),'ExportSizeInches');
set(ax,'Units','normalized','Position',pos./canvas_size([1 2 1 2]));
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function local_square_axes(ax)
try
set(ax,'PositionConstraint','innerposition');
catch
try
set(ax,'ActivePositionProperty','position');
catch
end
end
end

function local_boxed_legend(lgd,ax,location)
drawnow
old_legend_units = get(lgd,'Units');
old_axes_units = get(ax,'Units');
set(lgd,'Units','inches');
set(ax,'Units','inches');
legend_pos = get(lgd,'Position');
axes_pos = get(ax,'Position');

margin = 0.10;

legend_pos(3) = min(max(legend_pos(3)+0.30,2.05),axes_pos(3)-2*margin);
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
set(ax,'Units',old_axes_units);
set(lgd,'Units',old_legend_units);
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function local_save(fig,file_name)
drawnow
canvas_size = getappdata(fig,'ExportSizeInches');
fig_width = canvas_size(1);
fig_height = canvas_size(2);

set(fig,'PaperUnits','inches');
set(fig,'PaperSize',[fig_width fig_height]);
set(fig,'PaperPositionMode','manual');
set(fig,'PaperPosition',[0 0 fig_width fig_height]);
set(fig,'Renderer','painters');
print(fig,file_name,'-dpdf','-painters')
close(fig)
end
