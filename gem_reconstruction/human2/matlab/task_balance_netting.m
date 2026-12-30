function taskStruct = task_balance_netting(taskStruct)
% Net out metabolites listed as both input and output of a task.
%
% Human-GEM's metabolicTasks_CellfieConsensus.txt writes each task as a full balance
% (e.g. H+[c] in 1 and out 1), which RAVEN's checkTasks rejects when both lower bounds are
% nonzero. The net stoichiometry (out - in) keeps the task's meaning: a positive net stays
% an output, a negative one an input, and a zero net is dropped. A metabolite listed twice
% on the same side (e.g. task 148) is merged first by summing its bounds.
for t = 1:numel(taskStruct)
    task = taskStruct(t);
    [task.inputs, task.LBin, task.UBin] = merge_repeats(task.inputs, task.LBin, task.UBin);
    [task.outputs, task.LBout, task.UBout] = merge_repeats(task.outputs, task.LBout, task.UBout);
    [shared, iIn, iOut] = intersect(task.inputs, task.outputs, 'stable');
    if isempty(shared)
        taskStruct(t) = task;
        continue
    end
    netLB = task.LBout(iOut) - task.UBin(iIn);
    netUB = task.UBout(iOut) - task.LBin(iIn);
    keepIn = true(numel(task.inputs), 1);
    keepOut = true(numel(task.outputs), 1);
    for k = 1:numel(shared)
        if netLB(k) >= 0 && netUB(k) > 0
            task.LBout(iOut(k)) = netLB(k);
            task.UBout(iOut(k)) = netUB(k);
            keepIn(iIn(k)) = false;
        elseif netUB(k) <= 0 && netLB(k) < 0
            task.LBin(iIn(k)) = -netUB(k);
            task.UBin(iIn(k)) = -netLB(k);
            keepOut(iOut(k)) = false;
        elseif netLB(k) == 0 && netUB(k) == 0
            keepIn(iIn(k)) = false;
            keepOut(iOut(k)) = false;
        else
            % Net can go either way: allow both directions, neither forced.
            task.LBin(iIn(k)) = 0;
            task.UBin(iIn(k)) = -netLB(k);
            task.LBout(iOut(k)) = 0;
            task.UBout(iOut(k)) = netUB(k);
        end
    end
    task.inputs = task.inputs(keepIn);
    task.LBin = task.LBin(keepIn);
    task.UBin = task.UBin(keepIn);
    task.outputs = task.outputs(keepOut);
    task.LBout = task.LBout(keepOut);
    task.UBout = task.UBout(keepOut);
    taskStruct(t) = task;
end
end


function [mets, lb, ub] = merge_repeats(mets, lb, ub)
[mets, ~, idx] = unique(mets, 'stable');
lb = accumarray(idx, lb);
ub = accumarray(idx, ub);
end
