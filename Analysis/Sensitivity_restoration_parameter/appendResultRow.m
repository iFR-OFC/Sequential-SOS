function tableRows = appendResultRow(tableRows,probStruct,solStruct_seq,solStruct_seq_hessApprox2,includeSolved)

if nargin < 4
    solStruct_seq_hessApprox2 = [];
end

if nargin < 5
    includeSolved = false;
end

if islogical(solStruct_seq_hessApprox2)
    includeSolved = solStruct_seq_hessApprox2;
    solStruct_seq_hessApprox2 = [];
end

solveTimeSeq  = solStruct_seq.stats.total_solve_time;
buildTimeSeq  = solStruct_seq.stats.solver_build_time;
finalCostSeq  = solStruct_seq.stats.single_iterations{end}.cost;
iterationsSeq = solStruct_seq.stats.iterations;
timePerIterSeq = solStruct_seq.stats.time_per_iteration;

n_con = int64(solStruct_seq.info.sossol_convex.sdpsol.conic.size_a(1));
n_dec = int64(solStruct_seq.info.sossol_convex.sdpsol.conic.size_a(2));

sizeGram = strjoin(string(solStruct_seq.info.sossol_convex.gram.Kc(:)).', ', ');

probNo = size(tableRows,1) + 1;
row = {sprintf('#%d',probNo), probStruct.Name, n_con, n_dec, sizeGram, ...
    buildTimeSeq, solveTimeSeq, iterationsSeq, timePerIterSeq, finalCostSeq};

if includeSolved
    solvedSeq = double(strcmp(solStruct_seq.stats.UNIFIED_RETURN_STATUS, 'SOLVER_RET_SUCCESS'));
    row = [row, solvedSeq];
end

if ~isempty(solStruct_seq_hessApprox2)
    solveTimeSeq2   = solStruct_seq_hessApprox2.stats.total_solve_time;
    buildTimeSeq2   = solStruct_seq_hessApprox2.stats.solver_build_time;
    iterationsSeq2  = solStruct_seq_hessApprox2.stats.iterations;
    finalCostSeq2   = solStruct_seq_hessApprox2.stats.single_iterations{end}.cost;
    timePerIterSeq2 = solStruct_seq_hessApprox2.stats.time_per_iteration;

    row = [row, buildTimeSeq2, solveTimeSeq2, iterationsSeq2, timePerIterSeq2, finalCostSeq2];

    if includeSolved
        solvedSeq2 = double(strcmp(solStruct_seq_hessApprox2.stats.UNIFIED_RETURN_STATUS, 'SOLVER_RET_SUCCESS'));
        row = [row, solvedSeq2];
    end
end

tableRows(end+1, :) = row;
end
