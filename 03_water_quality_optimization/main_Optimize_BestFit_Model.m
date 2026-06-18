% main_Optimize_BestFit_Model.m
% Selects the best-fitting parameter set, optimizes fishing mortality,
% and validates the optimized strategy over a 12-year simulation.
clc;
clear;
close all;

global optimization_history
optimization_history = []; 

use_parallel_results = true;
manual_best_fit_index = [];

if use_parallel_results
    params_file = 'Successful_Parameters_parallel5.mat';
    result_suffix = '_parallel5';
else
    params_file = 'Successful_Parameters.mat';
    result_suffix = '';
end

fprintf('--- 1. Initialize base model parameters ---\n');
BS = GetBS;
B0 = BS.B;  
B0([1,3,5,7,9,11,13,15]) = B0([1,3,5,7,9,11,13,15])/2;
B0([2,4,6,8,10,12,14,16]) = B0([2,4,6,8,10,12,14,16])/2;

fprintf('--- 2. Define optimization settings ---\n');
fishing_periods.stage1_end = 365;
fishing_periods.stage2_end = 365 * 11;
fishing_periods.stage3_start = fishing_periods.stage2_end + 1;
fishing_periods.stage3_end = fishing_periods.stage2_end + 365 * 0.5;
fishing_periods.stage4_end = 365 * 12;
T_measure_SD = fishing_periods.stage3_end; 
T_simulation_end = fishing_periods.stage4_end;
BS.fishing_periods = fishing_periods;
candidate_groups = 1:16;
num_optim_vars = length(candidate_groups);
lb = zeros(1, num_optim_vars);
ub = 0.5 * ones(1, num_optim_vars);

options_fmincon = optimoptions('fmincon', 'Algorithm', 'sqp', 'Display', 'iter', ...
                               'MaxIterations', 500, 'StepTolerance', 1e-8, ...
                               'OutputFcn', @saveOptimizationHistory);


fprintf('--- 3. Load and apply best-fit model parameters ---\n');
params_file = resolve_first_existing_file({ ...
    params_file, ...
    fullfile('..', '01_initial_state_main3', params_file)});

param_data = load(params_file);
q_matrix = param_data.q_matrix;
a_matrix = param_data.a_matrix;

if ~isempty(manual_best_fit_index)
    best_fit_index = manual_best_fit_index;
    selection_method = 'manual';
else
    candidate_idx = 1:size(q_matrix, 2);

    if isfield(param_data, 'ClosureLogSSE')
        score = param_data.ClosureLogSSE(:)';
        valid_mask = isfinite(score);
        if isfield(param_data, 'IsLongRunValid')
            valid_mask = valid_mask & logical(param_data.IsLongRunValid(:)');
        end
        if any(valid_mask)
            [~, local_idx] = min(score(valid_mask));
            best_fit_index = candidate_idx(valid_mask);
            best_fit_index = best_fit_index(local_idx);
            selection_method = 'min ClosureLogSSE';
        else
            error('No valid candidate parameter set with finite ClosureLogSSE was found.');
        end
    elseif isfield(param_data, 'OptimizationFval')
        score = param_data.OptimizationFval(:)';
        valid_mask = isfinite(score);
        if any(valid_mask)
            [~, local_idx] = min(score(valid_mask));
            best_fit_index = candidate_idx(valid_mask);
            best_fit_index = best_fit_index(local_idx);
            selection_method = 'min OptimizationFval';
        else
            error('No valid candidate parameter set with finite OptimizationFval was found.');
        end
    else
        best_fit_index = 1;
        selection_method = 'fallback first valid group';
    end
end

if best_fit_index < 1 || best_fit_index > size(q_matrix, 2)
    error('best_fit_index=%d is outside the parameter-pool range. Current number of parameter sets: %d.', ...
        best_fit_index, size(q_matrix, 2));
end

BS.q = q_matrix(:, best_fit_index);
BS.a = a_matrix(:, best_fit_index);
fprintf('Loaded best-fit parameter set with index %d.\n', best_fit_index);
fprintf('Parameter-set selection method: %s\n', selection_method);
if isfield(param_data, 'ClosureLogSSE')
    fprintf('  ClosureLogSSE = %.6f\n', param_data.ClosureLogSSE(best_fit_index));
end
if isfield(param_data, 'ClosureLogRMSE')
    fprintf('  ClosureLogRMSE = %.6f\n', param_data.ClosureLogRMSE(best_fit_index));
end
if isfield(param_data, 'ClosureMaxAbsLogDiff')
    fprintf('  ClosureMaxAbsLogDiff = %.6f\n', param_data.ClosureMaxAbsLogDiff(best_fit_index));
end
if isfield(param_data, 'OptimizationFval')
    fprintf('  OptimizationFval = %.6f\n', param_data.OptimizationFval(best_fit_index));
end

fprintf('\n--- 4. Start global optimization for the best-fit model ---\n');
FR = Myfunctionalform(BS);
BS_exp = BS;
BS_exp.idx_to_optimize = candidate_groups; 
fish_initial_guess = BS.fish(candidate_groups);
objective = @(fish_guess) objective_SD(fish_guess, BS_exp, FR, B0, T_measure_SD);
tic;
[final_f_star, final_kd_min, exitflag, output] = fmincon(objective, fish_initial_guess, [], [], [], [], lb, ub, [], options_fmincon);
toc;
fprintf('\n--- Optimization completed ---\n');
disp(output);
threshold_kd = 10; 
if exitflag > 0 && final_kd_min < threshold_kd
    fprintf('Optimal solution found.\n');
    fprintf('  - Minimum turbidity at T = 11.5 years (Kd_min) = %f\n', final_kd_min);
    results_table = table(candidate_groups', final_f_star, 'VariableNames', {'GroupIndex', 'OptimalFishingMortality'});
    disp(results_table);
else
    fprintf('Warning: optimization did not find a feasible solution.\n');
    error('Optimization failed; validation simulation cannot proceed.');
end

fprintf('\n--- 6. Run the 12-year validation simulation under the optimal strategy ---\n');
BS_optimal = BS;
BS_optimal.idx_to_optimize = candidate_groups; 
BS_optimal.optimal_rates = final_f_star(:);
B_min = 1e-5;
living_idx = setdiff(1:BS_optimal.N, BS_optimal.idxdet);
tspan_full = [0 T_simulation_end]; 
options_full = odeset('NonNegative', 1:BS_optimal.N, ...
                      'Events', @(t,B)livingExtinctionEvent(t, B, B_min, living_idx));
[Tout, Bout, te_full, Be_full, ie_full] = ode45(@(t,B)Myfunc_obj(t,B,BS_optimal,FR,0,0), tspan_full, B0, options_full);
fprintf('12-year validation simulation completed.\n');
if ~isempty(te_full)
    fprintf('Warning: validation simulation stopped early at day %.2f; living group indices that triggered the threshold: %s.\n', ...
        te_full(end), mat2str(living_idx(ie_full)));
end

output_folder_figs = 'BestFit_Optimization_Figures';
if ~exist(output_folder_figs, 'dir'), mkdir(output_folder_figs); end


fig1 = figure('Name', '12-Year Ecosystem Dynamics under the Optimal Strategy', 'Position', [100, 100, 1200, 600]);
semilogy(Tout, Bout, 'LineWidth', 1.5);
grid on;
xlabel('Time (days)', 'FontSize', 14); ylabel('Biomass (g ww m^{-2})', 'FontSize', 14);
title(sprintf('12-Year Recovery Trajectory under the Optimal Strategy (Kd = %.4f at T = 11.5 years)', final_kd_min), 'FontSize', 16);
xlim([0, T_simulation_end]); ylim([1e-3, 1e3]);
hold on;
xline(fishing_periods.stage1_end, 'k--', 'Historical fishing ends', 'LineWidth', 1.5);
xline(fishing_periods.stage2_end, 'b--', 'Fishing ban ends', 'LineWidth', 1.5);
xline(fishing_periods.stage3_end, 'r--', 'Optimized fishing ends', 'LineWidth', 1.5);
hold off;

disp('Saving biomass dynamics figure...');
print(fig1, fullfile(output_folder_figs, ['Biomass_Dynamics_Optimal_Strategy', result_suffix, '.png']), '-dpng', '-r300');
fprintf('Figure saved to "%s"\n', fullfile(output_folder_figs, ['Biomass_Dynamics_Optimal_Strategy', result_suffix, '.png']));

Kd_timeseries = zeros(length(Tout), 1);
for i = 1:length(Tout)
    B_t = Bout(i, :);
    Bphyto_t = B_t(BS.idxpro(1)); Bsub_t = B_t(BS.idxpro(2));
    Bdet_t = B_t(BS.idxdet); Bbenthivores_t = sum(B_t(BS.idxbenthivores));
    Kd_timeseries(i) = BS.kw + BS.kc_pro(1) * Bphyto_t + BS.ke * Bdet_t + BS.ks * Bbenthivores_t + BS.kc_pro(2) * Bsub_t;
end

C_secchi = BS.C_secchi;
Sd_timeseries = C_secchi ./ Kd_timeseries;

fig2 = figure('Name', '12-Year Key Ecological Indicator Dynamics', 'Position', [150, 150, 1200, 500]);
yyaxis left;
plot(Tout, Kd_timeseries, 'r-', 'LineWidth', 2);
ylabel('Water turbidity (K_d)', 'FontSize', 14, 'Color', 'r');
ylim([0, max(Kd_timeseries)*1.1]);

yyaxis right;
plot(Tout, Sd_timeseries, 'b-', 'LineWidth', 2);
ylabel('Secchi depth (Sd, m)', 'FontSize', 14, 'Color', 'b');
ylim([0, max(Sd_timeseries)*1.1]);

grid on;
xlabel('Time (days)', 'FontSize', 14);
title('Water Turbidity (Kd) and Secchi Depth (Sd) under the Optimal Strategy', 'FontSize', 16);
xlim([0, T_simulation_end]);
legend('Turbidity (Kd)', 'Secchi depth (Sd)', 'Location', 'best');
hold on;
xline(fishing_periods.stage1_end, 'k--', 'Historical fishing ends', 'LineWidth', 1.5);
xline(fishing_periods.stage2_end, 'g--', 'Fishing ban ends', 'LineWidth', 1.5);
xline(fishing_periods.stage3_end, 'm--', 'Optimized fishing ends', 'LineWidth', 1.5);
hold off;

disp('Saving key ecological indicator figure...');
print(fig2, fullfile(output_folder_figs, ['Key_Indicators_Dynamics_Optimal_Strategy', result_suffix, '.png']), '-dpng', '-r300');
fprintf('Figure saved to "%s"\n', fullfile(output_folder_figs, ['Key_Indicators_Dynamics_Optimal_Strategy', result_suffix, '.png']));


fprintf('--- 7. Save all results ---\n');
output_folder = ['BestFit_Optimization_Result_10yr', result_suffix];
if ~exist(output_folder, 'dir'), mkdir(output_folder); end


save(fullfile(output_folder, 'BestFit_Optimization_Result_With_10yr_Simulation.mat'), ...
    'final_kd_min', 'final_f_star', 'best_fit_index', 'candidate_groups', 'output', ...
    'BS_optimal', 'Tout', 'Bout', 'Kd_timeseries', ...
    'Sd_timeseries', 'optimization_history', 'selection_method', 'params_file');

fprintf('All optimization and 12-year simulation results saved to folder "%s"\n', output_folder);


function stop = saveOptimizationHistory(~, optimValues, state)
    global optimization_history
    
    stop = false;

    if strcmp(state, 'iter')
        current_data = [optimValues.iteration, optimValues.fval];
        optimization_history = [optimization_history; current_data];
    end
end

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
