% Step 2 of the Human-GEM guide's extraction route: ftINIT per sample. Only the list of
% retained reactions is written out; the rest of the pipeline rebuilds the model under
% cobra. Each gene is scored against its own cohort mean, ftINIT's default threshold.
%
% HUMAN2_SAMPLES  comma-separated sample ids; empty means the whole HUMAN2_COND condition
% HUMAN2_COHORT   another cohort folder under results/
%
% Run with: matlab -batch "run('gem_reconstruction/human2/matlab/ftinit_reconstruction.m')"

% Point the next line at your own RAVEN installation, and set GUROBI_HOME (or run gurobi_setup).
addpath(genpath('RAVEN'));
gurobiHome = getenv('GUROBI_HOME');
if ~isempty(gurobiHome)
    addpath(fullfile(gurobiHome, 'matlab'));
end
addpath(genpath('data/human2/reference/Human-GEM/code'));
addpath('gem_reconstruction/human2/matlab');

root = 'data/human2';
arm = getenv('HUMAN2_ARM');
if isempty(arm), arm = 'ftinit_lad'; end
condition = getenv('HUMAN2_COND');
if isempty(condition), condition = 'Control'; end
steps = getenv('HUMAN2_INITSTEPS');
if isempty(steps), steps = '1+0'; end

cohort = getenv('HUMAN2_COHORT');
if isempty(cohort)
    omicsRoot = fullfile(root, 'results', 'pediatric_GSE117993', arm);
    outDir = fullfile(root, 'results', 'pediatric_GSE117993', 'ftinit', ['reactions_' condition]);
else
    omicsRoot = fullfile(root, 'results', cohort);
    outDir = fullfile(omicsRoot, ['reactions_' condition]);
end
if ~exist(outDir, 'dir'), mkdir(outDir); end

load(fullfile(root, 'results/shared/prepData.mat'), 'prepData');

% ftINIT scores a sample against the average of the cohort it is given, so both conditions
% go in and the requested samples are then extracted one at a time.
data = struct('tissues', {{}}, 'genes', {[]}, 'levels', []);
for dirName = {'condition1', 'condition2'}
    omicsDir = fullfile(omicsRoot, dirName{1}, 'splited_omics_data');
    listing = dir(fullfile(omicsDir, '*.csv'));
    for k = 1:numel(listing)
        name = erase(listing(k).name, '.csv');
        tbl = readtable(fullfile(omicsDir, listing(k).name), 'ReadVariableNames', true);
        if isempty(data.genes)
            data.genes = string(tbl{:, 1});
        elseif ~isequal(data.genes, string(tbl{:, 1}))
            error('gene order differs in %s', listing(k).name);
        end
        data.tissues{end+1} = name;
        data.levels(:, end+1) = tbl{:, 2};
    end
end
fprintf('cohort for scoring: %d samples, %d genes\n', numel(data.tissues), numel(data.genes));
refillDir = fullfile(fileparts(outDir), ['task_refill_' condition]);

conditionDir = 'condition1';
if strcmp(condition, 'CD'), conditionDir = 'condition2'; end
listing = dir(fullfile(omicsRoot, conditionDir, 'splited_omics_data', '*.csv'));
samples = erase({listing.name}, '.csv');
wanted = getenv('HUMAN2_SAMPLES');
if ~isempty(wanted)
    samples = intersect(samples, strsplit(wanted, ','));
end

% Workers take every nth sample; the skip-if-written check below means a restart
% resumes rather than repeats.
shard = str2double(getenv('HUMAN2_SHARD'));
nshards = str2double(getenv('HUMAN2_NSHARDS'));
if ~isnan(shard) && ~isnan(nshards) && nshards > 1
    samples = samples(mod(0:numel(samples)-1, nshards) == shard);
    fprintf('shard %d of %d\n', shard, nshards);
end
fprintf('%s: %d samples to extract, ftINIT steps %s\n', condition, numel(samples), steps);

for i = 1:numel(samples)
    sample = samples{i};
    outFile = fullfile(outDir, [sample '.txt']);
    if exist(outFile, 'file'), continue; end

    t = tic;
    try
        model = ftINIT(prepData, sample, [], [], data, {}, ...
                       getHumanGEMINITSteps(steps), false, true, []);
        [rxns, added] = failed_task_gap_filling(model, prepData);
    catch err
        fprintf('%s\tftINIT failed: %s\n', sample, err.message);
        continue
    end
    if ~isempty(added)
        if ~exist(refillDir, 'dir'), mkdir(refillDir); end
        writecell(added, fullfile(refillDir, [sample '.txt']), 'FileType', 'text');
        fprintf('%s\ttask refill added %s\n', sample, strjoin(added, ','));
    end
    writecell(rxns, outFile, 'FileType', 'text');
    fprintf('%s\t%d reactions kept\t%.0f s\n', sample, numel(rxns), toc(t));
end
