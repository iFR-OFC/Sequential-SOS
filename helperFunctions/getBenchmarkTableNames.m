function [tableVariableNames, sizeTableVariableNames] = getBenchmarkTableNames(enable_second_sequential, hess_est_method_2)

tableVariableNames = {'Prob. No.','Problem Name'};

metrics = {'Build Time','Solve Time','Iterations','Final Cost','Solved'};
for m = 1:numel(metrics)
    tableVariableNames = [tableVariableNames, ...
        [metrics{m} ' (CD)'], [metrics{m} ' (SQ)'], [metrics{m} ' (PEN)']];
    if enable_second_sequential
        tableVariableNames = [tableVariableNames, [metrics{m} ' (SQ ' hess_est_method_2 ')']];
    end
end

sizeTableVariableNames = {'Prob. No.','Problem Name','Size Gram matrices','no. con. (SDP)','no. dec. (SDP)'};
end
