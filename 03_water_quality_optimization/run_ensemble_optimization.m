% run_ensemble_optimization.m
% Serial ensemble optimization of fishing strategies across accepted parameter sets.
clc;
clear;
close all;

use_parallel_results = true;
if use_parallel_results
    params_file = 'Successful_Parameters_parallel5.mat';
    output_suffix = '_parallel5';
else
    params_file = 'Successful_Parameters.mat';
    output_suffix = '';
end

fprintf('--- 1. Initialize shared parameters ---\n');
BS_base = GetBS; 
B0 = BS_base.B;  
B0([1,3,5,7,9,11,13,15]) = B0([1,3,5,7,9,11,13,15])/2;
B0([2,4,6,8,10,12,14,16]) = B0([2,4,6,8,10,12,14,16])/2;

fishing_periods.stage1_end = 365;
fishing_periods.stage2_end = 365 * 11;
fishing_periods.stage3_start = fishing_periods.stage2_end + 1;
fishing_periods.stage3_end = fishing_periods.stage2_end + 365 * 0.5;
fishing_periods.stage4_end = 365 * 12;
T_measure_SD = fishing_periods.stage3_end; 

candidate_groups = 1:16;
num_optim_vars = length(candidate_groups);
lb = zeros(1, num_optim_vars);
ub = 0.5 * ones(1, num_optim_vars);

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

fprintf('Running serial optimization for %d parameter sets.\n', num_ensembles_to_run);


fprintf('--- 3. Start batch optimization ---\n');

all_optimal_strategies = zeros(num_optim_vars, num_ensembles_to_run);
all_final_kd = zeros(1, num_ensembles_to_run);
all_final_sd = zeros(1, num_ensembles_to_run);
all_final_fish = zeros(1, num_ensembles_to_run);
OptimizationExitflag = nan(1, num_ensembles_to_run);
OptimizationIterations = nan(1, num_ensembles_to_run);
OptimizationFuncCount = nan(1, num_ensembles_to_run);
OptimizationFirstOrderOpt = nan(1, num_ensembles_to_run);
OptimizationStatus = strings(1, num_ensembles_to_run);
OptimizationFailureReason = strings(1, num_ensembles_to_run);
B_min = 1e-5;
living_idx = setdiff(1:BS_base.N, BS_base.idxdet);

tic;
for i = 1:num_ensembles_to_run
    
    fprintf('  Optimizing parameter set %d / %d...\n', i, num_ensembles_to_run);
    
    BS_current = BS_base;
    BS_current.fishing_periods = fishing_periods;
    BS_current.q = q_matrix(:, i);
    BS_current.a = a_matrix(:, i);
    
    FR_current = Myfunctionalform(BS_current);
    BS_exp = BS_current;
    BS_exp.idx_to_optimize = candidate_groups;
    fish_initial_guess = BS_current.fish(candidate_groups);
    
    objective = @(fish_guess) objective_SD(fish_guess, BS_exp, FR_current, B0, T_measure_SD);
    
    try
        [f_star, kd_min, exitflag, output] = fmincon(objective, fish_initial_guess, [], [], [], [], lb, ub, [], options_fmincon);
        OptimizationExitflag(i) = exitflag;
        if isfield(output, 'iterations')
            OptimizationIterations(i) = output.iterations;
        end
        if isfield(output, 'funcCount')
            OptimizationFuncCount(i) = output.funcCount;
        end
        if isfield(output, 'firstorderopt')
            OptimizationFirstOrderOpt(i) = output.firstorderopt;
        end
        
        threshold_kd = 10;
        if exitflag > 0 && kd_min < threshold_kd
            all_optimal_strategies(:, i) = f_star;
            all_final_kd(i) = kd_min;
            OptimizationStatus(i) = "optimized";
            
            BS_optimal_temp = BS_current;
            BS_optimal_temp.optimal_rates = f_star;
            BS_optimal_temp.idx_to_optimize = candidate_groups;
            
            ode_options_temp = odeset('NonNegative', 1:BS_base.N, ...
                                      'Events', @(t,B)livingExtinctionEvent(t, B, B_min, living_idx));
            
            [~, Bout_optimal, te_optimal] = ode45(@(t,B)Myfunc_obj(t,B,BS_optimal_temp,FR_current,0,0), [0, T_measure_SD], B0, ode_options_temp);

            if ~isempty(te_optimal) || size(Bout_optimal, 1) < 2 || any(Bout_optimal(end, living_idx) < B_min)
                all_optimal_strategies(:, i) = NaN;
                all_final_kd(i) = NaN;
                all_final_sd(i) = NaN;
                all_final_fish(i) = NaN;
                OptimizationStatus(i) = "rejected_after_resimulation";
                if ~isempty(te_optimal)
                    OptimizationFailureReason(i) = "living threshold triggered during post-optimization simulation";
                elseif size(Bout_optimal, 1) < 2
                    OptimizationFailureReason(i) = "post-optimization simulation returned fewer than 2 time steps";
                else
                    OptimizationFailureReason(i) = "living biomass below threshold at end of post-optimization simulation";
                end
                fprintf('    Warning: parameter set %d triggered the living-biomass threshold during optimal-strategy resimulation and was marked as NaN.\n', i);
                continue;
            end
            
            B_final_optimal = Bout_optimal(end, :);
            
            all_final_sd(i) = BS_base.C_secchi / kd_min;
            all_final_fish(i) = sum(B_final_optimal(1:16));
            OptimizationFailureReason(i) = "None";
        else
            all_optimal_strategies(:, i) = NaN;
            all_final_kd(i) = NaN;
            all_final_sd(i) = NaN;
            all_final_fish(i) = NaN;
            OptimizationStatus(i) = "rejected_after_fmincon";
            if ~(exitflag > 0)
                OptimizationFailureReason(i) = "fmincon did not converge to a positive-exit solution";
            elseif ~(kd_min < threshold_kd)
                OptimizationFailureReason(i) = "optimized Kd did not pass threshold_kd";
            else
                OptimizationFailureReason(i) = "failed ensemble acceptance rule";
            end
            fprintf('    Warning: parameter set %d failed optimization or produced invalid results and was marked as NaN.\n', i);
        end
    catch ME
        all_optimal_strategies(:, i) = NaN;
        all_final_kd(i) = NaN;
        all_final_sd(i) = NaN;
        all_final_fish(i) = NaN;
        OptimizationStatus(i) = "error";
        OptimizationFailureReason(i) = string(ME.message);
        fprintf('    Error while optimizing parameter set %d: %s\n', i, ME.message);
    end
end
total_time = toc;
fprintf('--- Batch optimization completed ---\n');
fprintf('Total elapsed time: %.2f seconds.\n', total_time);

fprintf('--- 4. Save all optimization results ---\n');
output_folder = 'Ensemble_Optimization_Results';
if ~exist(output_folder, 'dir'), mkdir(output_folder); end

save(fullfile(output_folder, ['ensemble_optimal_strategies', output_suffix, '.mat']), ...
    'all_optimal_strategies', 'all_final_kd', 'all_final_sd', 'all_final_fish', ...
    'candidate_groups', 'params_file', ...
    'OptimizationExitflag', 'OptimizationIterations', 'OptimizationFuncCount', ...
    'OptimizationFirstOrderOpt', 'OptimizationStatus', 'OptimizationFailureReason');

fprintf('Optimization results for %d parameter sets saved to folder "%s"\n', num_ensembles_to_run, output_folder);

figure('Name', 'Optimal Fishing Strategy Distribution (Robustness Analysis)');
boxplot(all_optimal_strategies', 'Labels', arrayfun(@(x) sprintf('G%d',x), candidate_groups, 'UniformOutput', false));
xlabel('Functional group');
ylabel('Optimal fishing mortality f^*');
title(sprintf('Optimal Strategy Distribution across %d Parameter Sets', sum(~isnan(all_final_kd))));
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
