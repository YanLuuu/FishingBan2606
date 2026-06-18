% main3_parallel5.m
% Parallel version of the initial parameter-pool construction workflow.
% For each random q/a parameter set, the script optimizes a fishing
% mortality vector that closes the one-year calibration period, then runs a
% long-term simulation and keeps numerically feasible parameter sets.
% Fishing mortality is applied during the first 365 days and is stopped
% afterward. Outputs use the *_parallel5 suffix.
clc
clear

%% 1. Load base model parameters
BS = GetBS;

%% 2. Configure simulation parameters
B0 = BS.B;
B0([1,3,5,7,9,11,13,15]) = B0([1,3,5,7,9,11,13,15]) / 2;
B0([2,4,6,8,10,12,14,16]) = B0([2,4,6,8,10,12,14,16]) / 2;

Nmax = 5;
pmax = 1;
TimeLength = 365 * 21;
tspan = 0:1:TimeLength;
progress_print_every = 5;
living_group_labels = {'G1_JTP','G2_ATP','G3_JPM','G4_APM','G5_JBM','G6_ABM', ...
    'G7_JFF','G8_AFF','G9_JHF','G10_AHF','G11_JUO','G12_AUO', ...
    'G13_JBO','G14_ABO','G15_JDF','G16_ADF','G17_BI','G18_ZP','G19_PP','G20_SM'};

%% 3. Configure parallel pool
pool = gcp('nocreate');
if isempty(pool)
    parpool('local', 5);
elseif pool.NumWorkers ~= 5
    delete(pool);
    parpool('local', 5);
end

%% 4. Generate random parameter matrices
[q_matrix, a_matrix] = Get_q_and_a4(BS, Nmax);

%% 5. Preallocate outputs
nState = BS.N;
nFish = length(BS.fish);

BIO_cell = cell(1, Nmax);
BIOnd_cell = cell(1, Nmax);
TTL_cell = cell(1, Nmax);
TOP_cell = cell(1, Nmax);
AllBout_cell = cell(1, Nmax);
tvectorout_cell = cell(1, Nmax);
AllOptimalFish_cell = cell(1, Nmax);
OptimizationFval = nan(1, Nmax);
ClosureLogSSE = nan(1, Nmax);
ClosureLogRMSE = nan(1, Nmax);
ClosureMaxAbsLogDiff = nan(1, Nmax);
OptimizationExitflag = nan(1, Nmax);
OptimizationIterations = nan(1, Nmax);
OptimizationFuncCount = nan(1, Nmax);
OptimizationFirstOrderOpt = nan(1, Nmax);
LongRunSurvivorCount = nan(1, Nmax);
LongRunMissingGroupCount = nan(1, Nmax);
LongRunMissingGroupNames = strings(1, Nmax);
IsLongRunValid = false(1, Nmax);

%% 6. Optimize each parameter set and run long-term simulations
parfor j = 1:Nmax
    BS1 = BS;
    BS1.q = q_matrix(:, j);
    BS1.a = a_matrix(:, j);
    FR = Myfunctionalform(BS1);

    fish_initial_guess = BS1.fish;
    lb = zeros(size(fish_initial_guess));
    ub = ones(size(fish_initial_guess)) * 0.5;

    options_fmincon = optimoptions('fmincon', ...
                                   'Display', 'off', ...
                                   'Algorithm', 'sqp', ...
                                   'MaxIterations', 100, ...
                                   'FunctionTolerance', 1e-2);

    objective = @(fish_guess) objective_fish(fish_guess, BS1, FR, B0);
    [optimal_fish, fval, exitflag, output] = fmincon(objective, fish_initial_guess, [], [], [], [], lb, ub, [], options_fmincon);

    BS1.fish = optimal_fish;
    AllOptimalFish_cell{j} = optimal_fish;
    OptimizationFval(j) = fval;
    OptimizationExitflag(j) = exitflag;
    if isfield(output, 'iterations')
        OptimizationIterations(j) = output.iterations;
    end
    if isfield(output, 'funcCount')
        OptimizationFuncCount(j) = output.funcCount;
    end
    if isfield(output, 'firstorderopt')
        OptimizationFirstOrderOpt(j) = output.firstorderopt;
    end

    try
        options_check = odeset('Events', @(t, B) odeEventFun(t, B, 365, 0), ...
                               'NonNegative', 1:BS1.N);
        [tout_opt_check, Bout_opt_check] = ode45(@(t, B) Myfunc(t, B, BS1, FR, 0, 0), ...
                                                 [0 365], B0, options_check);
        if tout_opt_check(end) < 365
            ClosureLogSSE(j) = inf;
            ClosureLogRMSE(j) = inf;
            ClosureMaxAbsLogDiff(j) = inf;
        else
            B_start_check = max(Bout_opt_check(1, 1:21), 0);
            B_end_check = max(Bout_opt_check(end, 1:21), 0);
            epsilon = 1e-6;
            log_diff = log(B_end_check + epsilon) - log(B_start_check + epsilon);
            ClosureLogSSE(j) = sum(log_diff .^ 2);
            ClosureLogRMSE(j) = sqrt(mean(log_diff .^ 2));
            ClosureMaxAbsLogDiff(j) = max(abs(log_diff));
        end
    catch
        ClosureLogSSE(j) = nan;
        ClosureLogRMSE(j) = nan;
        ClosureMaxAbsLogDiff(j) = nan;
    end

    B1 = B0;
    B2 = [];
    tvector = [];
    timeend = 0;
    Bout_last = [];
    top_local = [];
    bioend_local = [];
    ttl_local = [];
    valid_local = false;
    missing_names_local = "None";
    survivor_count_local = nan;
    missing_count_local = nan;

    for pp = 1:pmax
        options = odeset('Events', @(t, B) odeEventFun(t, B, TimeLength, timeend), ...
                        'NonNegative', 1:BS1.N);
        [tout, Bout] = ode45(@(t, B) Myfunc(t, B, BS1, FR, timeend, j), tspan, B1, options);

        if pp == 1
            treal = tout;
        else
            treal = tout + tvector(end);
        end

        tvector = [tvector; treal];
        timeend = tvector(end);
        Bout_last = Bout;

        Bend = Bout(end, :)';
        idxdeath = find(abs(Bend) < 1e-5);
        B2 = Bend;
        B2(idxdeath) = 0;

        idx2 = find(B2 > 0);
        idx1 = find(B1 > 0);
        idx_survive = intersect(idx2, idx1);

        if isempty(idx_survive)
            break
        end

        if timeend >= TimeLength
            break
        else
            B1 = B2;
        end
    end

    if ~isempty(B2) && sum(B2(BS1.idxpro)) >= 1e-2
        [Bendend, BSend, FRend] = Get_Update(B2, B0, BS1, FR);
        OP = Get_MyIndex(Bendend, BSend, FRend);

        top_local = [OP.S, OP.D1, OP.D2, OP.H, OP.J, OP.MTL, OP.C, OP.Cw, ...
                     OP.B, OP.M, OP.SP, OP.GS, OP.D, OP.PP, OP.Q1, OP.Q2];
        bioend_local = zeros(1, nState);
        bioend_local(1:length(Bendend)) = Bendend;
        ttl_local = zeros(1, nState);
        ttl_local(1:length(OP.TL)) = OP.TL;
        valid_local = true;
    end

    if ~isempty(B2)
        missing_idx = find(B2(BS1.idxliving) < 1e-5);
        survivor_count_local = numel(BS1.idxliving) - numel(missing_idx);
        missing_count_local = numel(missing_idx);
        if isempty(missing_idx)
            missing_names_local = "None";
        else
            missing_names_local = strjoin(living_group_labels(missing_idx), ', ');
        end
    end

    BIO_cell{j} = bioend_local;
    BIOnd_cell{j} = B2';
    TTL_cell{j} = ttl_local;
    TOP_cell{j} = top_local;
    AllBout_cell{j} = Bout_last;
    tvectorout_cell{j} = tvector';
    IsLongRunValid(j) = valid_local;
    LongRunSurvivorCount(j) = survivor_count_local;
    LongRunMissingGroupCount(j) = missing_count_local;
    LongRunMissingGroupNames(j) = missing_names_local;

    if mod(j, progress_print_every) == 0 || j == 1 || j == Nmax
        fprintf(['--> [worker] Progress %d/%d | fval=%.4f | exitflag=%d | closureSSE=%.4f | ' ...
                 'closureRMSE=%.4f | maxAbsLogDiff=%.4f | survivors=%d | missing=%s\n'], ...
                 j, Nmax, OptimizationFval(j), OptimizationExitflag(j), ...
                 ClosureLogSSE(j), ClosureLogRMSE(j), ClosureMaxAbsLogDiff(j), ...
                 round(LongRunSurvivorCount(j)), LongRunMissingGroupNames(j));
    end
end

BIO = zeros(Nmax, nState);
BIOnd = zeros(Nmax, nState);
TTL = zeros(Nmax, nState);
TOP = zeros(Nmax, 16);
AllBout = zeros(Nmax, nState, TimeLength + 1);
tvectorout = zeros(Nmax, TimeLength + 1);
AllOptimalFish = zeros(nFish, Nmax);

for j = 1:Nmax
    if ~isempty(BIO_cell{j})
        BIO(j, :) = BIO_cell{j};
    end
    if ~isempty(BIOnd_cell{j})
        BIOnd(j, 1:length(BIOnd_cell{j})) = BIOnd_cell{j};
    end
    if ~isempty(TTL_cell{j})
        TTL(j, :) = TTL_cell{j};
    end
    if ~isempty(TOP_cell{j})
        TOP(j, 1:length(TOP_cell{j})) = TOP_cell{j};
    end
    if ~isempty(AllBout_cell{j})
        Bout_local = AllBout_cell{j};
        AllBout(j, 1:size(Bout_local, 2), 1:size(Bout_local, 1)) = Bout_local';
    end
    if ~isempty(tvectorout_cell{j})
        tvectorout(j, 1:length(tvectorout_cell{j})) = tvectorout_cell{j};
    end
    if ~isempty(AllOptimalFish_cell{j})
        AllOptimalFish(:, j) = AllOptimalFish_cell{j};
    end
end

idx_invalid_numeric = [];
expected_tlen = size(AllBout, 3);
for jj = 1:size(AllBout, 1)
    tlen = find(tvectorout(jj,:) > 0, 1, 'last');
    if isempty(tlen)
        idx_invalid_numeric = [idx_invalid_numeric, jj];
        continue;
    end
    if tlen < expected_tlen
        idx_invalid_numeric = [idx_invalid_numeric, jj];
        continue;
    end
    data = AllBout(jj, :, 1:tlen);
    if any(data(:) <= 1e-5) || any(data(:) > 500) || any(isnan(data(:)))
        idx_invalid_numeric = [idx_invalid_numeric, jj];
    end
end
idx_invalid_logic = find(~IsLongRunValid);
idx = unique([idx_invalid_numeric(:); idx_invalid_logic(:)])';

if ~isempty(idx)
    fprintf('Removing %d invalid or unreasonable simulations...\n', length(idx));

    BIO(idx, :) = [];
    BIOnd(idx, :) = [];
    TTL(idx, :) = [];
    TOP(idx, :) = [];
    AllBout(idx, :, :) = [];
    tvectorout(idx, :) = [];
    AllOptimalFish(:, idx) = [];
    q_matrix(:, idx) = [];
    a_matrix(:, idx) = [];
    OptimizationFval(idx) = [];
    ClosureLogSSE(idx) = [];
    ClosureLogRMSE(idx) = [];
    ClosureMaxAbsLogDiff(idx) = [];
    OptimizationExitflag(idx) = [];
    OptimizationIterations(idx) = [];
    OptimizationFuncCount(idx) = [];
    OptimizationFirstOrderOpt(idx) = [];
    LongRunSurvivorCount(idx) = [];
    LongRunMissingGroupCount(idx) = [];
    LongRunMissingGroupNames(idx) = [];
    IsLongRunValid(idx) = [];
end

fprintf('Retained %d valid simulation results.\n', size(BIO, 1));

save('tvectorout_parallel5.mat', 'tvectorout');
save('AllBout_parallel5.mat', 'AllBout', '-v7.3');
save('dataTTL_parallel5.mat', 'TTL');
save('dataBS_parallel5.mat', 'BS');
save('dataBIO_parallel5.mat', 'BIO');
save('dataTOP_parallel5.mat', 'TOP');

save('Successful_Parameters_parallel5.mat', ...
    'a_matrix', 'q_matrix', 'AllOptimalFish', ...
    'OptimizationFval', 'ClosureLogSSE', 'ClosureLogRMSE', ...
    'ClosureMaxAbsLogDiff', 'OptimizationExitflag', 'OptimizationIterations', ...
    'OptimizationFuncCount', 'OptimizationFirstOrderOpt', ...
    'LongRunSurvivorCount', 'LongRunMissingGroupCount', 'LongRunMissingGroupNames', ...
    'IsLongRunValid');

disp('All parallel-run data and successful parameter sets saved.');
