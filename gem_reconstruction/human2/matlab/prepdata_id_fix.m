% Human-GEM v2's .mat carries modelName/description but no id, and RAVEN's ftINIT
% reads model.id. The field is added to the saved prepData rather than rerunning
% prepHumanModelForftINIT, which takes twenty minutes.

path = 'data/human2/results/shared/prepData.mat';
load(path, 'prepData');

for f = {'refModel', 'minModel', 'refModelWithBM'}
    if isfield(prepData, f{1}) && ~isfield(prepData.(f{1}), 'id')
        prepData.(f{1}).id = 'humanGEM';
        fprintf('added id to prepData.%s\n', f{1});
    end
end

save(path, 'prepData', '-v7.3');
fprintf('saved %s\n', path);
