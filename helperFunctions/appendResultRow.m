function [tableRows, sizeTableRows] = appendResultRow(tableRows, sizeTableRows, probStruct, solStruct_cd, solStruct_seq, solStruct_seq_hessApprox2, solStruct_pen, includeSolved)

% check input
if nargin < 6
    solStruct_seq_hessApprox2 = [];
end
if nargin < 7
    solStruct_pen = [];
end
if nargin < 8
    includeSolved = false;
end
if islogical(solStruct_seq_hessApprox2)
    includeSolved = solStruct_seq_hessApprox2;
    solStruct_seq_hessApprox2 = [];
end
if islogical(solStruct_pen)
    includeSolved = solStruct_pen;
    solStruct_pen = [];
end

hasCD  = ~isempty(solStruct_cd);
hasPEN = ~isempty(solStruct_pen);

% get data
if hasCD
    solveTimeCD  = solStruct_cd.stats.totalSolveTime;
    iterationsCD = solStruct_cd.stats.iterations;
    buildTimeCD  = solStruct_cd.stats.totalBuildTime;
    finalCostCD  = solStruct_cd.stats.cost(end);
end

solveTimeSeq  = solStruct_seq.stats.total_solve_time;
buildTimeSeq  = solStruct_seq.stats.solver_build_time;
finalCostSeq  = solStruct_seq.stats.single_iterations{end}.cost;
iterationsSeq = solStruct_seq.stats.iterations;

if hasPEN
    solveTimePEN  = solStruct_pen.stats.penlab_stats_time_total;
    iterationsPEN = solStruct_pen.stats.penlab_outer_iterations;
    buildTimePEN  = solStruct_pen.stats.buildtime;
    finalCostPEN  = full(solStruct_pen.sol.f);
end

n_con = int64(solStruct_seq.info.sossol_convex.sdpsol.conic.size_a(1));
n_dec = int64(solStruct_seq.info.sossol_convex.sdpsol.conic.size_a(2));
sizeGram = strjoin(string(solStruct_seq.info.sossol_convex.gram.Kc(:)).', ', ');

% build main row
probNo = size(tableRows,1) + 1;
row = {sprintf('#%d',probNo), probStruct.Name};

if hasCD, row = [row, buildTimeCD]; end
row = [row, buildTimeSeq];
if hasPEN, row = [row, buildTimePEN]; else, row = [row, NaN]; end
if ~isempty(solStruct_seq_hessApprox2), row = [row, solStruct_seq_hessApprox2.stats.solver_build_time]; end

if hasCD, row = [row, solveTimeCD]; end
row = [row, solveTimeSeq];
if hasPEN, row = [row, solveTimePEN]; else, row = [row, NaN]; end
if ~isempty(solStruct_seq_hessApprox2), row = [row, solStruct_seq_hessApprox2.stats.total_solve_time]; end

if hasCD, row = [row, iterationsCD]; end
row = [row, iterationsSeq];
if hasPEN, row = [row, iterationsPEN]; else, row = [row, NaN]; end
if ~isempty(solStruct_seq_hessApprox2), row = [row, solStruct_seq_hessApprox2.stats.iterations]; end

if hasCD, row = [row, finalCostCD]; end
row = [row, finalCostSeq];
if hasPEN, row = [row, finalCostPEN]; else, row = [row, NaN]; end
if ~isempty(solStruct_seq_hessApprox2), row = [row, solStruct_seq_hessApprox2.stats.single_iterations{end}.cost]; end

if includeSolved
    solvedSeq = double(strcmp(solStruct_seq.stats.UNIFIED_RETURN_STATUS, 'SOLVER_RET_SUCCESS'));
    if hasCD
        solvedCD = double(strcmp(solStruct_cd.stats.UNIFIED_RETURN_STATUS,  'SOLVER_RET_SUCCESS'));
        row = [row, solvedCD];
    end
    row = [row, solvedSeq];
    if hasPEN
        solvedPEN = double(strcmp(solStruct_pen.stats.UNIFIED_RETURN_STATUS, 'SOLVER_RET_SUCCESS'));
        row = [row, solvedPEN];
    else
        row = [row, NaN];
    end
    if ~isempty(solStruct_seq_hessApprox2)
        solvedSeq2 = double(strcmp(solStruct_seq_hessApprox2.stats.UNIFIED_RETURN_STATUS, 'SOLVER_RET_SUCCESS'));
        row = [row, solvedSeq2];
    end
end

tableRows(end+1, :) = row;

% build size row
sizeRow = {sprintf('#%d',probNo), probStruct.Name, sizeGram, n_con, n_dec};
sizeTableRows(end+1, :) = sizeRow;
end
