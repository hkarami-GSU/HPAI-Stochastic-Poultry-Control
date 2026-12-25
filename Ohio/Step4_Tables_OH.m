function Step4_Tables_OH()
project_dir = fileparts(mfilename('fullpath'));
results_control = fullfile(project_dir,'Results_Control');
out_dir = fullfile(project_dir,'Results_Control');
if ~exist(out_dir,'dir'); mkdir(out_dir); end
files = dir(fullfile(results_control,'*','OH_control_data.mat'));
All = table();
for k = 1:numel(files)
S = load(fullfile(files(k).folder,files(k).name),'Summary');
if ~isfield(S,'Summary'), continue, end
T = S.Summary;
if ~ismember('Parameter_Name',T.Properties.VariableNames)
continue
end
if isempty(All), All = T; else, All = [All; T]; end
end
if isempty(All)
error('No saved scenario summaries found in MAT files in %s.',results_control);
end
rep_l = All.Reported_Bird_Layer(1);
rep_n = All.Reported_Bird_NonLayer(1);
rep_t = All.Reported_Bird_Total(1);
params  = {'Lambda1','Lambda2','Omega','Mu1','Chi'};
for ip = 1:numel(params)
rows = All(All.Parameter_Name == params{ip},:);
if isempty(rows)
fprintf('No scenarios found for %s -- table skipped.\n',params{ip});
continue
end
values = unique(rows.Parameter_Value);
n = numel(values);
Value = values(:);
LayerCases = zeros(n,1); NonLayerCases = zeros(n,1); TotalCases = zeros(n,1);
NumControls = zeros(n,1);
for i = 1:n
g = rows(rows.Parameter_Value == values(i),:);
NumControls(i) = height(g);
LayerCases(i) = mean(g.Controlled_Bird_Layer);
NonLayerCases(i) = mean(g.Controlled_Bird_NonLayer);
TotalCases(i) = LayerCases(i) + NonLayerCases(i);
end
LayerDropPct = 100*(1 - LayerCases/rep_l);
NonLayerDropPct = 100*(1 - NonLayerCases/rep_n);
TotalDropPct = 100*(1 - TotalCases/rep_t);
Tab = table(Value,LayerCases,LayerDropPct,NonLayerCases,NonLayerDropPct,...
TotalCases,TotalDropPct,NumControls);
Tab.Properties.VariableNames{1} = params{ip};
writetable(Tab,fullfile(out_dir,sprintf('Table_%s.csv',params{ip})));
disp(Tab);
if any([LayerDropPct;NonLayerDropPct;TotalDropPct] < 0)
fprintf('WARNING: negative drop in the %s table.\n',params{ip});
end
end
fprintf('Five CSV tables written to:\n%s\n',out_dir);
end
