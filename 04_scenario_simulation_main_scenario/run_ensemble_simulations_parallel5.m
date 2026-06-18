% run_ensemble_simulations_parallel5.m
% Runs six-scenario ensemble simulations using calibrated parameter sets.
clc;
clear;
close all;

use_parallel_results = true;
f_max = 0.1;
B_min = 1e-5;

%% 1. best-fit
fprintf('--- 1. Load best-fit result template ---\n');

bestfit_result_filename = 'BestFit_Optimization_Result_With_10yr_Simulation.mat';
bestfit_file = resolve_first_existing_file({ ...
    fullfile('..', '03_water_quality_optimization', 'BestFit_Optimization_Result_10yr_parallel5', bestfit_result_filename), ...
    fullfile('..', '03_water_quality_optimization', 'BestFit_Optimization_Result_10yr', bestfit_result_filename), ...
    fullfile('BestFit_Optimization_Result_10yr_parallel5', bestfit_result_filename), ...
    fullfile('BestFit_Optimization_Result_10yr', bestfit_result_filename)});

bestfit_data = load(bestfit_file);
required_bestfit_fields = {'BS_optimal', 'Tout', 'final_f_star'};
for k = 1:numel(required_bestfit_fields)
    if ~isfield(bestfit_data, required_bestfit_fields{k})
        error('Best-fit result is missing field: %s', required_bestfit_fields{k});
    end
end

BS_template = bestfit_data.BS_optimal;
FR_template = Myfunctionalform(BS_template); %#ok<NASGU>
tspan = bestfit_data.Tout;
final_f_star = bestfit_data.final_f_star(:);

B0 = BS_template.B;
B0([1,3,5,7,9,11,13,15]) = B0([1,3,5,7,9,11,13,15]) / 2;
B0([2,4,6,8,10,12,14,16]) = B0([2,4,6,8,10,12,14,16]) / 2;

evaluation_time = BS_template.fishing_periods.stage3_end;
living_idx = setdiff(1:BS_template.N, BS_template.idxdet);

fprintf('Using best-fit file: %s\n', bestfit_file);
fprintf('Evaluation time: %.1f day\n', evaluation_time);

fprintf('--- 2. Load Successful_Parameters_parallel5 parameter pool ---\n');

if use_parallel_results
    params_file = resolve_first_existing_file({ ...
        fullfile('..', '03_water_quality_optimization', 'Successful_Parameters_parallel5.mat'), ...
        fullfile('..', '01_initial_state_main3', 'Successful_Parameters_parallel5.mat'), ...
        'Successful_Parameters_parallel5.mat'});
else
    params_file = resolve_first_existing_file({ ...
        fullfile('..', '03_water_quality_optimization', 'Successful_Parameters.mat'), ...
        fullfile('..', '01_initial_state_main3', 'Successful_Parameters.mat'), ...
        'Successful_Parameters.mat'});
end

param_data = load(params_file);
required_param_fields = {'q_matrix', 'a_matrix'};
for k = 1:numel(required_param_fields)
    if ~isfield(param_data, required_param_fields{k})
        error('Parameter pool is missing field: %s', required_param_fields{k});
    end
end
if ~isfield(param_data, 'AllOptimalFish')
    error('Parameter pool is missing AllOptimalFish; cannot build parameter-specific f_cal for S1.');
end

q_matrix = param_data.q_matrix;
a_matrix = param_data.a_matrix;
all_optimal_fish = param_data.AllOptimalFish;
num_ensembles = size(q_matrix, 2);
source_parameter_indices = 1:num_ensembles;
optimization_file = '';

if size(all_optimal_fish, 2) < num_ensembles
    error('AllOptimalFish has fewer columns than the number of parameter sets; cannot build S1 for each set.');
end

if use_parallel_results
    opt_candidate_files = { ...
        fullfile('..', '03_water_quality_optimization', 'Ensemble_Optimization_Results', 'ensemble_optimal_strategies_parallel5_workers5.mat'), ...
        fullfile('..', '03_water_quality_optimization', 'Ensemble_Optimization_Results', 'ensemble_optimal_strategies_parallel5.mat'), ...
        fullfile('Ensemble_Optimization_Results', 'ensemble_optimal_strategies_parallel5_workers5.mat'), ...
        fullfile('Ensemble_Optimization_Results', 'ensemble_optimal_strategies_parallel5.mat')};
else
    opt_candidate_files = { ...
        fullfile('..', '03_water_quality_optimization', 'Ensemble_Optimization_Results', 'ensemble_optimal_strategies.mat'), ...
        fullfile('Ensemble_Optimization_Results', 'ensemble_optimal_strategies.mat')};
end

for k = 1:numel(opt_candidate_files)
    if isfile(opt_candidate_files{k})
        optimization_file = opt_candidate_files{k};
        break;
    end
end

if ~isempty(optimization_file)
    opt_data = load(optimization_file);
    if all(isfield(opt_data, {'all_optimal_strategies', 'all_final_sd', 'all_final_fish'}))
        opt_n = min([size(opt_data.all_optimal_strategies, 2), numel(opt_data.all_final_sd), numel(opt_data.all_final_fish)]);
        if isfield(opt_data, 'source_parameter_indices') && numel(opt_data.source_parameter_indices) >= opt_n
            opt_source_idx = opt_data.source_parameter_indices(1:opt_n);
        else
            opt_source_idx = 1:opt_n;
        end
        opt_valid = ~all(isnan(opt_data.all_optimal_strategies(:, 1:opt_n)), 1) & ...
                    isfinite(opt_data.all_final_sd(1:opt_n)) & ...
                    isfinite(opt_data.all_final_fish(1:opt_n));
        keep_idx = opt_source_idx(opt_valid);
        keep_idx = keep_idx(keep_idx <= num_ensembles);

        if ~isempty(keep_idx) && numel(keep_idx) < num_ensembles
            fprintf('Detected %d valid optimization sets; filtering scenario-simulation pool from %d to %d sets.\n', ...
                numel(keep_idx), num_ensembles, numel(keep_idx));
            q_matrix = q_matrix(:, keep_idx);
            a_matrix = a_matrix(:, keep_idx);
            all_optimal_fish = all_optimal_fish(:, keep_idx);
            source_parameter_indices = keep_idx;
            num_ensembles = size(q_matrix, 2);
        elseif opt_n < num_ensembles
            keep_idx = 1:opt_n;
            fprintf('Optimization set has %d columns, fewer than the %d parameter sets; truncating scenario simulations to the first %d sets.\n', ...
                opt_n, num_ensembles, opt_n);
            q_matrix = q_matrix(:, keep_idx);
            a_matrix = a_matrix(:, keep_idx);
            all_optimal_fish = all_optimal_fish(:, keep_idx);
            source_parameter_indices = keep_idx;
            num_ensembles = size(q_matrix, 2);
        end
    else
        warning('Optimization result file lacks required fields; scenario simulations will use the full parameter pool: %s', optimization_file);
    end
else
    warning('No stage-03 ensemble optimization result found; scenario simulations will use the full parameter pool.');
end

fprintf('Using parameter-pool file: %s\n', params_file);
if ~isempty(optimization_file)
    fprintf('Optimization result file used for synchronized filtering: %s\n', optimization_file);
end
fprintf('Number of parameter sets: %d\n', num_ensembles);

fprintf('--- 3. Define six scenarios ---\n');

scenarios = struct();
num_scenarios = 6;

scenarios(1).title_name = 'S0: No-Fishing Scenario';
scenarios(1).name = 'S0_No_Fishing_Scenario';
scenarios(1).plot_settings.color = [0.4660 0.6740 0.1880];

scenarios(2).title_name = 'S1: Historical-Fishing Scenario';
scenarios(2).name = 'S1_Historical_Fishing_Scenario';
scenarios(2).plot_settings.color = [0.6350 0.0780 0.1840];

scenarios(3).title_name = 'S2: Carnivorous Fish-Targeted Scenario';
scenarios(3).name = 'S2_Carnivorous_Fish_Targeted_Scenario';
scenarios(3).plot_settings.color = [0.8500 0.3250 0.0980];

scenarios(4).title_name = 'S3: Benthivorous Fish-Targeted Scenario';
scenarios(4).name = 'S3_Benthivorous_Fish_Targeted_Scenario';
scenarios(4).plot_settings.color = [0.9290 0.6940 0.1250];

scenarios(5).title_name = 'S4: Commercial Fish-Targeted Scenario';
scenarios(5).name = 'S4_Commercial_Fish_Targeted_Scenario';
scenarios(5).plot_settings.color = [0.4940 0.1840 0.5560];

scenarios(6).title_name = 'S5: Transparency-Optimized Scenario';
scenarios(6).name = 'S5_Transparency_Optimized_Scenario';
scenarios(6).plot_settings.color = [0 0.4470 0.7410];

f_s2 = zeros(16, 1); f_s2(1:6) = 0.4 * f_max;
f_s3 = zeros(16, 1); f_s3(13:16) = 0.4 * f_max;
f_s4 = zeros(16, 1); f_s4(7:14) = 0.4 * f_max;

fprintf('Six scenario definitions completed.\n');

%% 4. ensemble
fprintf('--- 4. Start six-scenario ensemble simulations ---\n');

ensemble_sd_at_eval_time = nan(num_ensembles, num_scenarios);
ensemble_fish_at_eval_time = nan(num_ensembles, num_scenarios);
ensemble_status = strings(num_ensembles, num_scenarios);

ode_options = odeset('NonNegative', 1:BS_template.N, ...
                     'Events', @(t, B) livingExtinctionEvent(t, B, B_min, living_idx));

tic;
for i = 1:num_ensembles
    if mod(i, 5) == 1 || i == num_ensembles
        fprintf('[%s] Processing parameter set %d / %d\n', datestr(now, 'HH:MM:SS'), i, num_ensembles);
    end

    BS_ensemble = BS_template;
    BS_ensemble.q = q_matrix(:, i);
    BS_ensemble.a = a_matrix(:, i);
    FR_ensemble = Myfunctionalform(BS_ensemble);

    f_cal_i = all_optimal_fish(1:16, i);
    scenario_f_vectors = { ...
        zeros(16, 1), ...
        f_cal_i(:), ...
        f_s2, ...
        f_s3, ...
        f_s4, ...
        final_f_star};

    for j = 1:num_scenarios
        BS_scenario = BS_ensemble;
        BS_scenario.optimal_rates = scenario_f_vectors{j};
        BS_scenario.idx_to_optimize = 1:16;

        try
            [t_out, Bout, te] = ode45(@(t, B) Myfunc_obj(t, B, BS_scenario, FR_ensemble, 0, 0), ...
                                      [0, evaluation_time], B0, ode_options);

            if ~isempty(te) || isempty(t_out) || t_out(end) < evaluation_time || size(Bout, 1) < 2
                ensemble_status(i, j) = "failed_before_eval";
                continue;
            end

            B_eval = Bout(end, :);
            if any(B_eval(living_idx) < B_min)
                ensemble_status(i, j) = "below_threshold_at_eval";
                continue;
            end

            Bphyto = B_eval(BS_scenario.idxpro(1));
            Bsub = B_eval(BS_scenario.idxpro(2));
            Bdet = B_eval(BS_scenario.idxdet);
            Bbenthivores = sum(B_eval(BS_scenario.idxbenthivores));

            kd = BS_scenario.kw + ...
                 BS_scenario.kc_pro(1) * Bphyto + ...
                 BS_scenario.ke * Bdet + ...
                 BS_scenario.ks * Bbenthivores + ...
                 BS_scenario.kc_pro(2) * Bsub;

            if ~(isfinite(kd) && kd > 0)
                ensemble_status(i, j) = "invalid_kd";
                continue;
            end

            ensemble_sd_at_eval_time(i, j) = BS_scenario.C_secchi / kd;
            ensemble_fish_at_eval_time(i, j) = sum(B_eval(1:16));
            ensemble_status(i, j) = "ok";

        catch ME
            ensemble_status(i, j) = "error: " + string(ME.message);
        end
    end
end
total_time = toc;

fprintf('--- Six-scenario ensemble simulations completed ---\n');
fprintf('Total elapsed time: %.2f seconds\n', total_time);

fprintf('--- 5. Save results ---\n');

output_folder = 'Ensemble_Simulation_Results';
if ~exist(output_folder, 'dir')
    mkdir(output_folder);
end

save(fullfile(output_folder, 'ensemble_simulation_results_parallel5.mat'), ...
    'ensemble_sd_at_eval_time', 'ensemble_fish_at_eval_time', 'ensemble_status', ...
    'scenarios', 'evaluation_time', 'params_file', 'bestfit_file', ...
    'optimization_file', 'source_parameter_indices');

fprintf('Results saved to: %s\n', fullfile(output_folder, 'ensemble_simulation_results_parallel5.mat'));

function selected_file = resolve_first_existing_file(candidate_files)
for i = 1:numel(candidate_files)
    if isfile(candidate_files{i})
        selected_file = candidate_files{i};
        return;
    end
end

error('No available input file found. Candidate paths:\n%s', strjoin(candidate_files, '\n'));
end

function [value, isterminal, direction] = livingExtinctionEvent(~, B, B_min, living_idx)
value = B(living_idx) - B_min;
isterminal = ones(size(value));
direction = -1 * ones(size(value));
end
