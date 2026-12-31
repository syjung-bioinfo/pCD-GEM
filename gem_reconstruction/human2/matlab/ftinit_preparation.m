% Step 1 of the Human-GEM guide's extraction route: build the ftINIT prepData.
% The exchange reactions are left unbounded here; the medium is imposed later, at the
% flux fit. The result is saved once and reused for every sample.
%
% Run with: matlab -batch "run('gem_reconstruction/human2/matlab/ftinit_preparation.m')"

% Point the next line at your own RAVEN installation, and set GUROBI_HOME (or run gurobi_setup).
addpath(genpath('RAVEN'));
gurobiHome = getenv('GUROBI_HOME');
if ~isempty(gurobiHome)
    addpath(fullfile(gurobiHome, 'matlab'));
end
addpath(genpath('data/human2/reference/Human-GEM/code'));

root = 'data/human2';
gem = fullfile(root, 'reference/Human-GEM/model/Human-GEM.mat');
tasks = fullfile(root, 'reference/Human-GEM/data/metabolicTasks/metabolicTasks_Essential.txt');
rxns = fullfile(root, 'reference/Human-GEM/model/reactions.tsv');
outFile = fullfile(root, 'results/shared/prepData.mat');

if ~exist(fileparts(outFile), 'dir')
    mkdir(fileparts(outFile));
end

loaded = load(gem);
names = fieldnames(loaded);
ihuman = loaded.(names{1});
fprintf('loaded %s: %d reactions, %d metabolites, %d genes\n', names{1}, ...
        numel(ihuman.rxns), numel(ihuman.mets), numel(ihuman.genes));

% Human-GEM v2 stores rev (and possibly other flags) as int64. RAVEN's mergeLinear
% combines that with a sparse logical from S, and R2026a refuses sparse integer
% arithmetic, so every integer field is widened to double before ftINIT sees it.
for f = fieldnames(ihuman).'
    value = ihuman.(f{1});
    if isnumeric(value) && isinteger(value)
        ihuman.(f{1}) = double(value);
        fprintf('cast %s from integer to double\n', f{1});
    end
end

[~, exchangeIdx] = getExchangeRxns(ihuman);
fprintf('exchange reactions: %d, of which open to uptake: %d\n', ...
        numel(exchangeIdx), sum(ihuman.lb(exchangeIdx) < 0));

t = tic;
prepData = prepHumanModelForftINIT(ihuman, false, tasks, rxns);
fprintf('prepHumanModelForftINIT finished in %.0f s\n', toc(t));

save(outFile, 'prepData', '-v7.3');
fprintf('saved %s\n', outFile);
