% Checks that the final models pass Human-GEM's 57 essential tasks. The models are rebuilt
% from ftINIT's retained reactions with every boundary reaction restored, so the exchange
% reactions are removed before the check: checkTasks sets each task's own inputs.
%
% Run with: matlab -batch "run('gem_reconstruction/human2/matlab/essential_task_check.m')"

% Point the next line at your own RAVEN installation, and set GUROBI_HOME (or run gurobi_setup).
addpath(genpath('RAVEN'));
gurobiHome = getenv('GUROBI_HOME');
if ~isempty(gurobiHome)
    addpath(fullfile(gurobiHome, 'matlab'));
end
addpath('gem_reconstruction/human2/matlab');

root = 'data/human2';
% HUMAN2_TASK_FILE swaps in another task list; pair it with HUMAN2_TASK_OUT.
tasks = getenv('HUMAN2_TASK_FILE');
if isempty(tasks)
    tasks = fullfile(root, 'reference/Human-GEM/data/metabolicTasks/metabolicTasks_Essential.txt');
end
% HUMAN2_TASK_OUT redirects the output. HUMAN2_COHORT checks another cohort's reaction
% lists (results/<cohort>/reactions_*), with conditions from HUMAN2_TASK_CONDS.
cohort = getenv('HUMAN2_COHORT');
if isempty(cohort)
    ftinitDir = fullfile(root, 'results', 'pediatric_GSE117993', 'ftinit');
else
    ftinitDir = fullfile(root, 'results', cohort);
end
conds = strsplit(getenv('HUMAN2_TASK_CONDS'), ',');
if isempty(conds{1}), conds = {'Control', 'CD'}; end
outFile = getenv('HUMAN2_TASK_OUT');
if isempty(outFile)
    outFile = fullfile(ftinitDir, 'essential_task_check.csv');
end
% HUMAN2_SHARD / HUMAN2_NSHARDS split the samples across workers; each writes
% <out>_shard<i>.csv.
shard = str2double(getenv('HUMAN2_SHARD'));
nshards = str2double(getenv('HUMAN2_NSHARDS'));
if isnan(shard) || isnan(nshards)
    shard = 0;
    nshards = 1;
else
    outFile = strrep(outFile, '.csv', sprintf('_shard%d.csv', shard));
end

loaded = load(fullfile(root, 'reference/Human-GEM/model/Human-GEM.mat'));
names = fieldnames(loaded);
ihuman = loaded.(names{1});
for f = fieldnames(ihuman).'
    if isnumeric(ihuman.(f{1})) && isinteger(ihuman.(f{1}))
        ihuman.(f{1}) = double(ihuman.(f{1}));
    end
end
if ~isfield(ihuman, 'id'), ihuman.id = 'humanGEM'; end

taskStruct = task_balance_netting(parseTaskList(tasks));
fprintf('%d tasks from %s\n', numel(taskStruct), tasks);

rows = {};
for cond = conds
    listing = dir(fullfile(ftinitDir, ['reactions_' cond{1}], '*.txt'));
    listing = listing(mod(0:numel(listing)-1, nshards) == shard);
    for k = 1:numel(listing)
        sample = erase(listing(k).name, '.txt');
        kept = readcell(fullfile(listing(k).folder, listing(k).name));
        keep = ismember(ihuman.rxns, string(kept));

        model = removeReactions(ihuman, ihuman.rxns(~keep), true, true, true);
        % Tasks define their own inputs and outputs. Left open, the exchanges let any
        % metabolite in and uptake-dependent tasks pass trivially; ftINIT removes them too.
        model = removeReactions(model, getExchangeRxns(model), false, true);
        report = checkTasks(model, [], false, false, false, taskStruct);
        passed = sum(report.ok);
        total = numel(report.ok);
        failedNames = strjoin(string(report.description(~report.ok)).', ' | ');
        failedIds = strjoin(string(report.id(~report.ok)).', ';');
        rows(end+1, :) = {sample, cond{1}, numel(model.rxns), passed, total, failedNames, ...
                          failedIds}; %#ok<SAGROW>
        fprintf('%s\t%s\t%d rxns\t%d/%d essential tasks\n', ...
                sample, cond{1}, numel(model.rxns), passed, total);
    end
end

table_out = cell2table(rows, 'VariableNames', {'sample', 'condition', 'reactions', ...
                                               'tasks_passed', 'tasks_total', 'failed_tasks', ...
                                               'failed_ids'});
writetable(table_out, outFile);
fprintf('saved %s\n', outFile);
