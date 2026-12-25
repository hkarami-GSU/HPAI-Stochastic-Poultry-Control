clc; clear; close all;
format long
warning('off','all')

project_dir = fileparts(mfilename('fullpath'));
results_dir = fullfile(project_dir,'Results_WildBird');
if ~exist(results_dir,'dir')
mkdir(results_dir);
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
state = 'CA';
weight = [200; 25];   % [incidence weight; cumulative weight]
t0 = -pi/4;
A1 = 117959600;
A2 = 215292600;
tdata = (1:42)';
a = min(tdata);
N0 = (A1+A2)/2 + (A2-A1)/2*sin((pi/6)*a-t0);
eta = 0.2;
mu = 0.003;
dt = 0.001;
options = optimoptions('lsqnonlin', ...
'Algorithm', 'levenberg-marquardt', ...
'Display', 'off', ...
'MaxIterations', 200, ...
'FunctionTolerance', 1e-6, ...
'StepTolerance', 1e-6);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Configuration
noise_level_incidence = 0.15;
noise_level_cumulative = 0.05;
NumCurves = 100;

wbird = readmatrix(fullfile(project_dir,'CA_w.xlsx'));
DataI = wbird(:,2);
DataC = cumsum(DataI);
ndata = length(tdata);

rho_range = [0.0001 0.005];   % reporting probability rho ~ U(rho_range)
I0_div = 6;                  % I_w(0) = DataI(1)/(I0_div*rho)

theta0 = [1.5; 3; 1.3];
lb = [1e-6; 1e-6; 1e-3];
ub = [Inf;  Inf;  Inf];
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Normalization for noise
mean_incidence = mean(abs(DataI(DataI > 0)));
mean_cumulative = mean(abs(DataC(DataC > 0)));

if isnan(mean_incidence) || mean_incidence == 0
mean_incidence = 1;
end
if isnan(mean_cumulative) || mean_cumulative == 0
mean_cumulative = 1;
end

noise_incidence = noise_level_incidence * mean_incidence;
noise_cumulative = noise_level_cumulative * mean_cumulative;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Generate noisy bootstrap datasets
curves_incidence = zeros(ndata, NumCurves);
curves_cumulative = zeros(ndata, NumCurves);

rng(0);
for i = 1:NumCurves
noisy_inc = DataI + normrnd(0, noise_incidence, ndata, 1);
noisy_inc(noisy_inc < 0) = 0;
noisy_cum = DataC + normrnd(0, noise_cumulative, ndata, 1);
noisy_cum(noisy_cum < 0) = 0;
curves_incidence(:, i) = noisy_inc;
curves_cumulative(:, i) = noisy_cum;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Sample the reporting probability for each synthetic dataset
rng(5001);
rho_all = rho_range(1) + (rho_range(2)-rho_range(1))*rand(NumCurves,1);
I0_all = DataI(1)/I0_div./rho_all;
X0_all = [N0 - I0_all, I0_all];

ExpData = zeros(2*ndata, NumCurves);
rng_seeds = zeros(NumCurves, 1);

rng(0);
for i = 1:NumCurves
ExpData(:,i) = [curves_incidence(:,i)*weight(1); curves_cumulative(:,i)*weight(2)];
rng_seeds(i) = i;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% MAIN
theta_all_temp = zeros(NumCurves, 3);
curves_results_inc_temp = zeros(NumCurves, ndata);
curves_results_cum_temp = zeros(NumCurves, ndata);
success_flags = false(NumCurves, 1);

parfor i = 1:NumCurves
try
ObsData = ExpData(:,i);
X0_i = X0_all(i,:)';
rho_i = rho_all(i);
th = lsqnonlin(@(theta) residual_single(theta,A1,A2,t0,tdata,X0_i,weight,dt,ObsData,rng_seeds(i),eta,mu,rho_i), ...
theta0,lb,ub,options);
theta_all_temp(i,:) = th';

rng(rng_seeds(i));
[~, inc_obs, ~] = Phi_wbird(th, A1, A2, t0, tdata, X0_i, weight, dt, eta, mu, rho_i);
curves_results_inc_temp(i,:) = inc_obs(:)';
curves_results_cum_temp(i,:) = cumsum(inc_obs(:))';

success_flags(i) = true;
fprintf('Curve %d/%d: sigma=%.4f, gamma_wr=%.4f, gamma_wd=%.4f\n', ...
i, NumCurves, th(1), th(2), th(3));
catch ME
fprintf('Curve %d failed: %s. Skipping...\n', i, ME.message);
success_flags(i) = false;
end
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Filter successful curves
theta_all = theta_all_temp(success_flags, :);
curves_results_inc = curves_results_inc_temp(success_flags, :);
curves_results_cum = curves_results_cum_temp(success_flags, :);
curves_incidence = curves_incidence(:, success_flags);
curves_cumulative = curves_cumulative(:, success_flags);
NumCurves = sum(success_flags);

rng_seeds_success = rng_seeds(success_flags);
rho_all = rho_all(success_flags);
I0_all = I0_all(success_flags);
X0_all = X0_all(success_flags,:);

fprintf('\n--- Bootstrap Parameter Summary (%d/%d successful) ---\n', NumCurves, NumCurves);
fprintf('sigma:    mean=%.4f, std=%.4f\n', mean(theta_all(:,1)), std(theta_all(:,1)));
fprintf('gamma_wr: mean=%.4f, std=%.4f\n', mean(theta_all(:,2)), std(theta_all(:,2)));
fprintf('gamma_wd: mean=%.4f, std=%.4f\n', mean(theta_all(:,3)), std(theta_all(:,3)));

T_export = table(theta_all(:,1), theta_all(:,2), theta_all(:,3), rho_all, I0_all, rng_seeds_success, ...
'VariableNames', {'sigma', 'gamma_wr', 'gamma_wd', 'rho', 'I0', 'rng_seed'});
writetable(T_export, fullfile(project_dir,sprintf('wildbird_params_%s.xlsx', state)));
fprintf('Saved wildbird_params_%s.xlsx (%d rows)\n', state, NumCurves);


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figure 1: Histograms of estimated parameters
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
font_main   = 18;
font_axis   = 15;
font_legend = 12;
font_date   = 14;
line_mean   = 1.5;
line_thin   = 1.0;
marker_size = 4;
initial_guess_color = [0.45 0.25 0.55];

COL = struct();
COL.data  = [0 0 0];
COL.mean  = [1.00 0.00 0.00];
COL.alpha = 0.30;
COL.ens1  = [0.72 0.82 0.69];
COL.ens2  = [0.30 0.75 0.30];
COL.ens3  = [0.60 0.40 0.80];
noisy_cum_color = [0.00 1.00 1.00];
noisy_inc_color = noisy_cum_color;
hist_color = [0.30 0.50 0.41];
hist_edge_color = [0.16 0.31 0.25];
hist_title_font = font_main + 6;
hist_tick_font = font_axis + 6;

param_names = {'\sigma', '\gamma_{r}', '\gamma_{d}'};

Wplot = struct();
Wplot.theta_all   = theta_all;
Wplot.theta0      = theta0;
Wplot.param_names = param_names;
local_plot_parameter_histograms(Wplot,results_dir,state);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figure 2: Time series panel (incidence + cumulative)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
tfine_ref = (tdata(1):dt:tdata(end))';
Tf = length(tfine_ref);

all_inc_fine = zeros(NumCurves, Tf);
all_cum_fine = zeros(NumCurves, Tf);
Iw_bundle = zeros(ndata, NumCurves);

parfor b = 1:NumCurves
rng(rng_seeds_success(b));
theta_b = theta_all(b,:)';
[~, ~, incfine, Ifine] = ...
Phi_wbird(theta_b, A1, A2, t0, tdata, X0_all(b,:)', weight, dt, eta, mu, rho_all(b));
all_inc_fine(b,:) = incfine(:)';
all_cum_fine(b,:) = cumsum(incfine(:)' * dt);
Iw_bundle(:,b) = interp1(tfine_ref, Ifine, tdata, 'linear');
end

Iw_variable_names = [{'Time'}, arrayfun(@(b) sprintf('I_w_%d', b), 1:NumCurves, 'UniformOutput', false)];
writetable(array2table([tdata - tdata(1), Iw_bundle], 'VariableNames', Iw_variable_names), ...
fullfile(project_dir,sprintf('I_w_%s.xlsx', state)));

q = @(X,p) quantile(X, p, 1);

start_date = datetime(2022, 8, 1);
tdata_plot = start_date + calmonths(tdata - 1);
tfine_plot = start_date + calmonths(0) + days((tfine_ref - 1) * 30.4375);

t_start = tdata_plot(1);
t_end   = tdata_plot(end);
t_mid   = t_start + (t_end - t_start)/2;

panel_size = [8.8, 5.4];

Wplot.DataI             = DataI;
Wplot.DataC             = DataC;
Wplot.curves_incidence  = curves_incidence;
Wplot.curves_cumulative = curves_cumulative;
Wplot.all_inc_fine      = all_inc_fine;
Wplot.all_cum_fine      = all_cum_fine;
Wplot.tdata_plot        = tdata_plot;
Wplot.tfine_plot        = tfine_plot;
Wplot.t_start           = t_start;
Wplot.t_mid             = t_mid;
Wplot.t_end             = t_end;
local_plot_time_series(Wplot,results_dir,state);

wildbird_results_file = fullfile(results_dir,sprintf('wildbird_bootstrap_results_%s.mat', state));
save(wildbird_results_file, ...
'state', 'weight', 't0', 'A1', 'A2', 'tdata', 'a', 'N0', 'eta', 'mu', 'dt', ...
'DataI', 'DataC', 'ndata', 'X0_all', 'rho_all', 'I0_all', 'rho_range', 'I0_div', 'theta0', ...
'curves_incidence', 'curves_cumulative', ...
'theta_all', 'curves_results_inc', 'curves_results_cum', ...
'rng_seeds_success', 'NumCurves', ...
'font_main', 'font_axis', 'font_legend', 'font_date', ...
'line_mean', 'line_thin', 'marker_size', 'initial_guess_color', 'noisy_inc_color', 'noisy_cum_color', ...
'COL', 'param_names', ...
'tfine_ref', 'all_inc_fine', 'all_cum_fine', ...
'start_date', 'tdata_plot', 'tfine_plot', 't_start', 't_end', 't_mid', ...
'panel_size');
fprintf('Saved %s\n', wildbird_results_file);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function r = residual_single(theta, A1, A2, t0, tdata, X0, weight, dt, Data, rngSeed, eta, mu, rho)
rng(rngSeed);
[q, ~, ~] = Phi_wbird(theta, A1, A2, t0, tdata, X0, weight, dt, eta, mu, rho);
r = q - Data;
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [q, incidence_obs, incfine, Ifine] = ...
Phi_wbird(theta, A1, A2, t0, tdata, X0, weight, dt, eta, mu, rho)

sigma    = theta(1);
gamma_wr = theta(2);
gamma_wd = theta(3);

N_a = (A1 + A2)/2;

tstart = tdata(1);
tend   = tdata(end);

tfine = (tstart:dt:tend)';
T    = length(tfine);

Sfine = zeros(T,1);
Ifine = zeros(T,1);
incfine = zeros(T,1);

Sfine(1) = X0(1);
Ifine(1) = X0(2);

for n = 1:T-1
t = tfine(n);

Nprime = (A2-A1)/2 *(pi/6) * cos((pi/6)*t - t0);

driftS = -sigma*Sfine(n)*Ifine(n)/N_a+ gamma_wr*Ifine(n) +Nprime;
driftI =  sigma*Sfine(n)*Ifine(n)/N_a -gamma_wr*Ifine(n) -gamma_wd*Ifine(n);

dW_S = sqrt(dt)* randn;
dW_I = sqrt(dt)* randn;

Sfine(n+1) = Sfine(n) +driftS*dt+ mu*Sfine(n)*dW_S;
Ifine(n+1) = Ifine(n)+ driftI*dt+ eta*Ifine(n)*dW_I;

incfine(n) = sigma*Sfine(n)*Ifine(n)/N_a;
end

incfine(end) = sigma*Sfine(end)*Ifine(end)/N_a;

% Scaled observation operator: reported = rho * model incidence
incfine = rho*incfine;

incidence_obs = interp1(tfine, incfine, tdata, 'linear');

q1 = cumsum(incidence_obs);
q = [incidence_obs*weight(1); q1*weight(2)];
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function local_plot_parameter_histograms(W,results_dir,state)

hist_color      = [0.55 0.57 0.60];
hist_edge = [0.28 0.30 0.33];
mean_color = [1.00 0.00 0.00];
initial_color = [0.45 0.25 0.55];

fig = local_new_figure(15,4.6);
layout = tiledlayout(fig,1,3,'TileSpacing','compact','Padding','compact');

for j = 1:3
ax = nexttile(layout,j);
hold(ax,'on');

values = W.theta_all(:,j);
h = histogram(ax,values,'Normalization','probability');
h.FaceColor = hist_color;
h.EdgeColor = hist_edge;
h.FaceAlpha = 0.82;
h.LineWidth = 0.55;

mean_value = mean(values,'omitnan');
ci = prctile(values,[2.5 97.5]);
y_max = max(h.Values)*1.10;
if ~(isfinite(y_max) && y_max>0); y_max = 1; end
ylim(ax,[0 y_max]);

plot(ax,[mean_value mean_value],[0 y_max],'-','Color',mean_color,'LineWidth',2.2);
plot(ax,[ci(1) ci(1)],[0 y_max],'k--','LineWidth',1.5);
plot(ax,[ci(2) ci(2)],[0 y_max],'k--','LineWidth',1.5);
plot(ax,[W.theta0(j) W.theta0(j)],[0 y_max],'-', ...
'Color',initial_color,'LineWidth',2.6);

title(ax,sprintf('$%s = %.3f\\; (%.3f, %.3f)$', ...
W.param_names{j},mean_value,ci(1),ci(2)), ...
'Interpreter','latex','FontSize',22);
set(ax,'FontSize',22,'TickLabelInterpreter','latex','Box','on', ...
'LineWidth',1.1,'Layer','top');
pbaspect(ax,[1 1 1]);
end

local_save(fig,fullfile(results_dir,sprintf('wildbird_bootstrap_hist_%s.pdf',state)));
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function local_plot_time_series(W,results_dir,state)

data_color = [0 0 0];
mean_color = [1 0 0];
noisy_color = [0.93 0.64 0.05];
incidence_color = [0.30 0.75 0.30];
cumulative_color = [0.60 0.40 0.80];
mean_line_width = 2.2;
sample_idx = unique(round(linspace(1,numel(W.tfine_plot),600)));
fine_dates = W.tfine_plot(sample_idx);

fig = local_new_figure(12,6.5);
subplot(1,2,1); hold on;
plot(W.tdata_plot,W.curves_incidence,'Color',[noisy_color 0.30], ...
'LineWidth',0.8);
plot(fine_dates,W.all_inc_fine(:,sample_idx)', ...
'Color',[incidence_color 0.28],'LineWidth',0.8);
h_noisy_legend = plot(W.tdata_plot(1),NaN,'-','Color',noisy_color, ...
'LineWidth',mean_line_width);
h_rec_legend = plot(fine_dates(1),NaN,'-','Color',incidence_color, ...
'LineWidth',mean_line_width);
inc_lo = quantile(W.all_inc_fine(:,sample_idx),0.025,1);
inc_hi = quantile(W.all_inc_fine(:,sample_idx),0.975,1);
h_mean = plot(fine_dates,mean(W.all_inc_fine(:,sample_idx),1),'-', ...
'Color',mean_color,'LineWidth',mean_line_width);
h_pi = plot(fine_dates,inc_lo,'k--','LineWidth',1.4);
plot(fine_dates,inc_hi,'k--','LineWidth',1.4);
h_data = plot(W.tdata_plot,W.DataI,'o','Color',data_color,'MarkerFaceColor','none', ...
'LineWidth',1.4,'MarkerSize',5);
ylabel('Incidence Cases (Wild Birds)','Interpreter','latex','FontSize',22);
ax = gca;
local_position_fit_subplot(ax,1);
local_date_axis(ax,W.t_start,W.t_mid,W.t_end,22,22);
ylim(ax,[0 200]);
lgd = legend([h_rec_legend h_data h_noisy_legend h_mean h_pi], ...
{'Reconstructed Curves','Reported Data','Noisy Curves','Mean','95\% CI'}, ...
'Interpreter','latex','Location','northeast','Orientation','vertical', ...
'FontSize',20,'Color','none','Box','on','AutoUpdate','off');
local_boxed_legend(lgd,ax,'incidence_after_first_peak');
subplot(1,2,2); hold on;
plot(W.tdata_plot,W.curves_cumulative,'Color',[noisy_color 0.30], ...
'LineWidth',0.8);
plot(fine_dates,W.all_cum_fine(:,sample_idx)', ...
'Color',[cumulative_color 0.28],'LineWidth',0.8);
h_noisy_legend = plot(W.tdata_plot(1),NaN,'-','Color',noisy_color, ...
'LineWidth',mean_line_width);
h_rec_legend = plot(fine_dates(1),NaN,'-','Color',cumulative_color, ...
'LineWidth',mean_line_width);
cum_lo = quantile(W.all_cum_fine(:,sample_idx),0.025,1);
cum_hi = quantile(W.all_cum_fine(:,sample_idx),0.975,1);
h_mean = plot(fine_dates,mean(W.all_cum_fine(:,sample_idx),1),'-', ...
'Color',mean_color,'LineWidth',mean_line_width);
h_pi = plot(fine_dates,cum_lo,'k--','LineWidth',1.4);
plot(fine_dates,cum_hi,'k--','LineWidth',1.4);
h_data = plot(W.tdata_plot,W.DataC,'o','Color',data_color,'MarkerFaceColor','none', ...
'LineWidth',1.4,'MarkerSize',5);
ylabel('Cumulative Cases (Wild Birds)','Interpreter','latex','FontSize',22);
ax = gca;
local_position_fit_subplot(ax,2);
local_date_axis(ax,W.t_start,W.t_mid,W.t_end,22,22);
lgd = legend([h_rec_legend h_data h_noisy_legend h_mean h_pi], ...
{'Reconstructed Curves','Reported Data','Noisy Curves','Mean','95\% CI'}, ...
'Interpreter','latex','Location','northwest','Orientation','vertical', ...
'FontSize',20,'Color','none','Box','on','AutoUpdate','off');
local_boxed_legend(lgd,ax,'northwest');

local_save(fig,fullfile(results_dir,sprintf('wildbird_bootstrap_panel_%s.pdf',state)));
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function fig = local_new_figure(width,height)
fig = figure('Visible','off','Color','w','Units','inches', ...
'Position',[1 1 width height]);
set(fig,'DefaultTextInterpreter','latex', ...
'DefaultAxesTickLabelInterpreter','latex', ...
'DefaultLegendInterpreter','latex');
end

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

function local_position_fit_subplot(ax,index)
set(ax,'Units','inches');
positions = [1.15 1.05 4.35 4.35; 6.80 1.05 4.35 4.35];
set(ax,'Position',positions(index,:));
pbaspect(ax,[1 1 1]);
end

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
case 'incidence_after_first_peak'


legend_pos(1) = axes_pos(1)+0.42;
legend_pos(2) = axes_pos(2)+0.70*axes_pos(4);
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

