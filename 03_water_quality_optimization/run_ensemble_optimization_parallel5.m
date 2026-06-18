% run_ensemble_optimization_parallel5.m
% Five-worker parallel ensemble optimization of fishing strategies.
clc;
clear;
close all;

use_parallel_results = true;
num_workers = 5;

if use_parallel_results
    params_file = 'Successful_Parameters_parallel5.mat';
    output_suffix = '_parallel5_workers5';
else
    params_file = 'Successful_Parameters_workers5';
    output_suffix = '_workers5';
end

fprintf('--- 1. Initialize shared parameters ---\n');
BS_base = GetBS;
B0 = BS_base.B;
B0([1,3,5,7,9,11,13,15]) = B0([1,3,5,7,9,11,13,15]) / 2;
B0([2,4,6,8,10,12,14,16]) = B0([2,4,6,8,10,12,14,16]) / 2;

fishing_periods.stage1_end = 365;
fishing_periods.stage2_end = 365 * 6;
fishing_periods.stage3_start = fishing_periods.stage2_end + 1;
fishing_periods.stage3_end = fishing_periods.stage2_end + 365 * 0.5;
fishing_periods.stage4_end = 365 * 11;
T_measure_SD = fishing_periods.stage3_end;


candidate_groups = 1:16;
num_optim_vars = length(candidate_groups);
lb = zeros(1, num_optim_vars);
ub = 0.5 * ones(1, num_optim_vars);
B_min = 1e-5;
living_idx = setdiff(1:BS_base.N, BS_base.idxdet);

options_fmincon = optimoptions('fmincon', 'Algorithm', 'sqp', 'Display', 'off', ...
                               'MaxIterations', 500, 'StepTolerance', 1e-8);

fprintf('--- 2. Load parameter ensemble ---\n');
params_file = resolve_first_existing_file({ ...
    params_file, ...
    fullfile('..', '01_initial_state_main3', params_file)});

param_data = load(params_file);
q_matrix = param_data.q_matrix;
a_matrix = param_data.a_matrix;
num_ensembles_to_run = size(q_matrix, 2);
fprintf('Running five-worker parallel optimization for %d parameter sets.\n', num_ensembles_to_run);

pool = gcp('nocreate');
if isempty(pool)
    parpool('local', num_workers);
elseif pool.NumWorkers ~= num_workers
    delete(pool);
    parpool('local', num_workers);
end

fprintf('--- 3. Start batch parallel optimization ---\n');
fprintf('Progress: one status line is printed after each completed parameter set.\n');

all_optimal_strategies = zeros(num_optim_vars, num_ensembles_to_run);
all_final_kd = zeros(1, num_ensembles_to_run);
all_final_sd = zeros(1, num_ensembles_to_run);
all_final_fish = zeros(1, num_ensembles_to_run);
source_parameter_indices = 1:num_ensembles_to_run;
OptimizationExitflag = nan(1, num_ensembles_to_run);
OptimizationIterations = nan(1, num_ensembles_to_run);
OptimizationFuncCount = nan(1, num_ensembles_to_run);
OptimizationFirstOrderOpt = nan(1, num_ensembles_to_run);
OptimizationStatus = strings(1, num_ensembles_to_run);
OptimizationFailureReason = strings(1, num_ensembles_to_run);

tic;
parfor i = 1:num_ensembles_to_run
    BS_current = BS_base;
    BS_current.fishing_periods = fishing_periods;
    BS_current.q = q_matrix(:, i);
    BS_current.a = a_matrix(:, i);

    FR_current = Myfunctionalform(BS_current);
    BS_exp = BS_current;
    BS_exp.idx_to_optimize = candidate_groups;
    fish_initial_guess = BS_current.fish(candidate_groups);
    objective = @(fish_guess) objective_SD(fish_guess, BS_exp, FR_current, B0, T_measure_SD);

    local_optimal_strategy = nan(num_optim_vars, 1);
    local_final_kd = nan;
    local_final_sd = nan;
    local_final_fish = nan;
    local_exitflag = nan;
    local_iterations = nan;
    local_funcCount = nan;
    local_firstorderopt = nan;
    local_status = "not_run";
    local_reason = "None";

    try
        [f_star, kd_min, exitflag, output] = fmincon(objective, fish_initial_guess, [], [], [], [], lb, ub, [], options_fmincon);

        local_exitflag = exitflag;
        if isfield(output, 'iterations')
            local_iterations = output.iterations;
        end
        if isfield(output, 'funcCount')
            local_funcCount = output.funcCount;
        end
        if isfield(output, 'firstorderopt')
            local_firstorderopt = output.firstorderopt;
        end

        threshold_kd = 10;
        if exitflag > 0 && kd_min < threshold_kd
            BS_optimal_temp = BS_current;
            BS_optimal_temp.optimal_rates = f_star;
            BS_optimal_temp.idx_to_optimize = candidate_groups;

            ode_options_temp = odeset('NonNegative', 1:BS_base.N, ...
                                      'Events', @(t,B) livingExtinctionEvent(t, B, B_min, living_idx));

            [~, Bout_optimal, te_optimal] = ode45(@(t,B) Myfunc_obj(t, B, BS_optimal_temp, FR_current, 0, 0), ...
                                                  [0, T_measure_SD], B0, ode_options_temp);

            if ~isempty(te_optimal) || size(Bout_optimal, 1) < 2 || any(Bout_optimal(end, living_idx) < B_min)
                local_status = "rejected_after_resimulation";
                if ~isempty(te_optimal)
                    local_reason = "living threshold triggered during post-optimization simulation";
                elseif size(Bout_optimal, 1) < 2
                    local_reason = "post-optimization simulation returned fewer than 2 time steps";
                else
                    local_reason = "living biomass below threshold at end of post-optimization simulation";
                end
            else
                B_final_optimal = Bout_optimal(end, :);
                local_optimal_strategy = f_star(:);
                local_final_kd = kd_min;
                local_final_sd = BS_base.C_secchi / kd_min;
                local_final_fish = sum(B_final_optimal(1:16));
                local_status = "optimized";
                local_reason = "None";
            end
        else
            local_status = "rejected_after_fmincon";
            if ~(exitflag > 0)
                local_reason = "fmincon did not converge to a positive-exit solution";
            elseif ~(kd_min < threshold_kd)
                local_reason = "optimized Kd did not pass threshold_kd";
            else
                local_reason = "failed ensemble acceptance rule";
            end
        end
    catch ME
        local_status = "error";
        local_reason = string(ME.message);
    end

    all_optimal_strategies(:, i) = local_optimal_strategy;
    all_final_kd(i) = local_final_kd;
    all_final_sd(i) = local_final_sd;
    all_final_fish(i) = local_final_fish;
    OptimizationExitflag(i) = local_exitflag;
    OptimizationIterations(i) = local_iterations;
    OptimizationFuncCount(i) = local_funcCount;
    OptimizationFirstOrderOpt(i) = local_firstorderopt;
    OptimizationStatus(i) = local_status;
    OptimizationFailureReason(i) = local_reason;

    if isfinite(local_final_kd)
        kd_text = sprintf('%.4f', local_final_kd);
    else
        kd_text = 'NaN';
    end

    if isfinite(local_exitflag)
        exitflag_text = sprintf('%.0f', local_exitflag);
    else
        exitflag_text = 'NaN';
    end

    fprintf('[%s] completed parameter set %d/%d | status=%s | exitflag=%s | finalKd=%s\n', ...
        datestr(now, 'HH:MM:SS'), i, num_ensembles_to_run, char(local_status), exitflag_text, kd_text);
end
total_time = toc;

fprintf('--- Batch parallel optimization completed ---\n');
fprintf('Total elapsed time: %.2f seconds.\n', total_time);

all_optimal_strategies_raw = all_optimal_strategies;
all_final_kd_raw = all_final_kd;
all_final_sd_raw = all_final_sd;
all_final_fish_raw = all_final_fish;
OptimizationExitflag_raw = OptimizationExitflag;
OptimizationIterations_raw = OptimizationIterations;
OptimizationFuncCount_raw = OptimizationFuncCount;
OptimizationFirstOrderOpt_raw = OptimizationFirstOrderOpt;
OptimizationStatus_raw = OptimizationStatus;
OptimizationFailureReason_raw = OptimizationFailureReason;
source_parameter_indices_raw = source_parameter_indices;

valid_strategy = all(isfinite(all_optimal_strategies), 1) & ...
                 all(all_optimal_strategies >= lb(:) - 1e-10, 1) & ...
                 all(all_optimal_strategies <= ub(:) + 1e-10, 1);
valid_metrics = isfinite(all_final_kd) & all_final_kd > 0 & ...
                isfinite(all_final_sd) & all_final_sd > 0 & ...
                isfinite(all_final_fish) & all_final_fish > 0;
valid_status = OptimizationStatus == "optimized";
idx_valid_optimization = find(valid_strategy & valid_metrics & valid_status);
idx_invalid_optimization = setdiff(1:num_ensembles_to_run, idx_valid_optimization);

if ~isempty(idx_invalid_optimization)
    fprintf('Removing %d invalid or abnormal optimization results.\n', numel(idx_invalid_optimization));
    all_optimal_strategies = all_optimal_strategies(:, idx_valid_optimization);
    all_final_kd = all_final_kd(idx_valid_optimization);
    all_final_sd = all_final_sd(idx_valid_optimization);
    all_final_fish = all_final_fish(idx_valid_optimization);
    OptimizationExitflag = OptimizationExitflag(idx_valid_optimization);
    OptimizationIterations = OptimizationIterations(idx_valid_optimization);
    OptimizationFuncCount = OptimizationFuncCount(idx_valid_optimization);
    OptimizationFirstOrderOpt = OptimizationFirstOrderOpt(idx_valid_optimization);
    OptimizationStatus = OptimizationStatus(idx_valid_optimization);
    OptimizationFailureReason = OptimizationFailureReason(idx_valid_optimization);
    source_parameter_indices = source_parameter_indices(idx_valid_optimization);
end

fprintf('Retained %d valid optimization results.\n', numel(source_parameter_indices));

fprintf('--- 4. Save all optimization results ---\n');
output_folder = 'Ensemble_Optimization_Results';
if ~exist(output_folder, 'dir')
    mkdir(output_folder);
end

save(fullfile(output_folder, ['ensemble_optimal_strategies', output_suffix, '.mat']), ...
    'all_optimal_strategies', 'all_final_kd', 'all_final_sd', 'all_final_fish', ...
    'candidate_groups', 'params_file', 'source_parameter_indices', ...
    'idx_valid_optimization', 'idx_invalid_optimization', ...
    'OptimizationExitflag', 'OptimizationIterations', 'OptimizationFuncCount', ...
    'OptimizationFirstOrderOpt', 'OptimizationStatus', 'OptimizationFailureReason', ...
    'all_optimal_strategies_raw', 'all_final_kd_raw', 'all_final_sd_raw', ...
    'all_final_fish_raw', 'source_parameter_indices_raw', ...
    'OptimizationExitflag_raw', 'OptimizationIterations_raw', ...
    'OptimizationFuncCount_raw', 'OptimizationFirstOrderOpt_raw', ...
    'OptimizationStatus_raw', 'OptimizationFailureReason_raw');

fprintf('Five-worker parallel optimization results for %d valid parameter sets saved to folder "%s"\n', numel(source_parameter_indices), output_folder);

figure('Name', 'Optimal Fishing Strategy Distribution (Five-Worker Robustness Analysis)');
boxplot(all_optimal_strategies', 'Labels', arrayfun(@(x) sprintf('G%d', x), candidate_groups, 'UniformOutput', false));
xlabel('Functional group');
ylabel('Optimal fishing mortality f^*');
title(sprintf('Optimal Strategy Distribution across %d Parameter Sets', numel(source_parameter_indices)));
grid on;
xtickangle(45);

function [value, isterminal, direction] = livingExtinctionEvent(~, B, B_min, living_idx)
    value = B(living_idx) - B_min;
    isterminal = ones(size(value));
    direction = -1 * ones(size(value));
end

function selected_file = resolve_first_existing_file(candidate_files)
for i = 1:numel(candidate_files)
    if isfile(candidate_files{i})
        selected_file = candidate_files{i};
        return;
    end
end

error('No available input file found. Candidate paths:\n%s', strjoin(candidate_files, '\n'));
end
