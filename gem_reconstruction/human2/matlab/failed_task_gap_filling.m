function [rxns, added] = failed_task_gap_filling(model, prepData)
% Re-check ftINIT's model against prepData's tasks and gap-fill only the ones it fails.
%
% ftINIT's final task gap-fill can return non-integral indicator values from its MILP, in
% which case the reaction is not added and the task stays unmet. The check removes the
% exchange reactions as ftINIT does, so only the task's own inputs can enter.
%
% Returns the model's reaction ids with the added ones, and the added ones alone.
noExc = removeReactions(model, getExchangeRxns(model), false, true);
report = checkTasks(noExc, [], false, false, false, prepData.taskStruct);
added = {};
if all(report.ok)
    rxns = model.rxns;
    return
end
refNoExc = removeReactions(prepData.refModelWithBM, getExchangeRxns(prepData.refModel), false, true);
[filled, addedMat] = ftINITFillGapsForAllTasks(closeModel(noExc), refNoExc, [], true, [], ...
                                              prepData.taskStruct(~report.ok), [], false);
recheck = checkTasks(filled, [], false, false, false, prepData.taskStruct);
if ~all(recheck.ok)
    error('tasks still failing after refill: %s', strjoin(recheck.id(~recheck.ok), ', '));
end
added = refNoExc.rxns(any(addedMat, 2));
rxns = union(model.rxns, added, 'stable');
end
