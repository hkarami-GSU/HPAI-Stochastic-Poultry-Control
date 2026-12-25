clc; clear; close all;
format long
warning('off','all')

project_dir = fileparts(mfilename('fullpath'));
results_dir = fullfile(project_dir,'Results_WildBird');
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Wild-bird figures for the realizations retained by Step2_Poultry_OH.m
state = 'OH';

W = load(fullfile(results_dir,sprintf('wildbird_bootstrap_results_%s.mat',state)));

% wildbird_params_OH.xlsx holds the retained parameter sets after Step2_Poultry_OH
wb_table = readtable(fullfile(project_dir,sprintf('wildbird_params_%s.xlsx',state)));
keep = ismember(W.rng_seeds_success(:),wb_table.rng_seed(:));
fprintf('Wild-bird realizations used: %d of %d\n',sum(keep),numel(keep));

Wplot = struct();
Wplot.theta_all   = W.theta_all(keep,:);
Wplot.theta0      = W.theta0;
Wplot.param_names = W.param_names;

estimate_names = {'sigma','gamma_r','gamma_d'};
for j = 1:3
ci = prctile(Wplot.theta_all(:,j),[2.5 97.5]);
fprintf('%-8s mean = %.3f, 95%% CI = (%.3f, %.3f)\n', ...
estimate_names{j},mean(Wplot.theta_all(:,j)),ci(1),ci(2));
end
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figure 1: Histograms of estimated parameters
local_plot_parameter_histograms(Wplot,results_dir,state);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Figure 2: Time series panel (incidence + cumulative)
Wplot.DataI             = W.DataI;
Wplot.DataC             = W.DataC;
Wplot.curves_incidence  = W.curves_incidence(:,keep);
Wplot.curves_cumulative = W.curves_cumulative(:,keep);
Wplot.all_inc_fine      = W.all_inc_fine(keep,:);
Wplot.all_cum_fine      = W.all_cum_fine(keep,:);
Wplot.tdata_plot        = W.tdata_plot;
Wplot.tfine_plot        = W.tfine_plot;
Wplot.t_start           = W.t_start;
Wplot.t_mid             = W.t_mid;
Wplot.t_end             = W.t_end;
local_plot_time_series(Wplot,results_dir,state);

fprintf('Saved wild-bird figures to %s\n',results_dir);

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
ylim(ax,[0 100]);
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
