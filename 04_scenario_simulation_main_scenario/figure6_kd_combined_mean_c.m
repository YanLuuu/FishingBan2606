%                   figure6_kd_combined_mean_c.m
% Generate the publication Figure 6 2x2 composite panel.
% Panel (c) uses ensemble-mean Kd components at the evaluation time instead
% of a single best-fit simulation. Only the English figure is rendered.
%                Kd_composition_analysisR3_combined
% Usage:
%   Kd_composition_analysisR3_combined

clc;
close all;
script_dir = fileparts(mfilename('fullpath'));

if ~exist('languages', 'var') || isempty(languages)
    languages = {'EN'};
elseif ischar(languages) || isstring(languages)
    languages = {char(languages)};
end
languages = languages(strcmpi(languages, 'EN'));
if isempty(languages)
    error('Only English output is supported in this repository version.');
end

if ~exist('use_parallel_results', 'var') || isempty(use_parallel_results)
    use_parallel_results = true;
end
if ~exist('use_saved_plot_data', 'var') || isempty(use_saved_plot_data)
    use_saved_plot_data = true;
end
if ~exist('force_recompute_plot_data', 'var') || isempty(force_recompute_plot_data)
    force_recompute_plot_data = false;
end

%% 1. Load data
fprintf('--- 1. Loading all required data ---\n');

sim_data_folder = fullfile(script_dir, 'Ensemble_Simulation_Results');
opt_data_folder = fullfile(script_dir, 'Ensemble_Optimization_Results');
output_folder   = fullfile(script_dir, 'Final_Publication_Figures');
if ~exist(output_folder, 'dir')
    mkdir(output_folder);
end
plot_data_file = fullfile(output_folder, 'Fig6_2x2_Combined_MeanC_plot_data.mat');

sim_file = resolve_first_existing_file({ ...
    fullfile(sim_data_folder, 'ensemble_simulation_results_parallel5.mat'), ...
    fullfile(script_dir, '..', 'Ensemble_Simulation_Results', 'ensemble_simulation_results_parallel5.mat'), ...
    fullfile(sim_data_folder, 'ensemble_simulation_results.mat'), ...
    fullfile(script_dir, '..', 'Ensemble_Simulation_Results', 'ensemble_simulation_results.mat')});

if use_parallel_results
    opt_file = resolve_first_existing_file({ ...
        fullfile(opt_data_folder, 'ensemble_optimal_strategies_parallel5_workers5.mat'), ...
        fullfile(script_dir, '..', '03_water_quality_optimization', 'Ensemble_Optimization_Results', 'ensemble_optimal_strategies_parallel5_workers5.mat'), ...
        fullfile(opt_data_folder, 'ensemble_optimal_strategies_parallel5.mat'), ...
        fullfile(script_dir, '..', '03_water_quality_optimization', 'Ensemble_Optimization_Results', 'ensemble_optimal_strategies_parallel5.mat'), ...
        fullfile(opt_data_folder, 'ensemble_optimal_strategies.mat'), ...
        fullfile(script_dir, '..', '03_water_quality_optimization', 'Ensemble_Optimization_Results', 'ensemble_optimal_strategies.mat')});
else
    opt_file = resolve_first_existing_file({ ...
        fullfile(opt_data_folder, 'ensemble_optimal_strategies.mat'), ...
        fullfile(script_dir, '..', '03_water_quality_optimization', 'Ensemble_Optimization_Results', 'ensemble_optimal_strategies.mat')});
end

sim_results = load(sim_file);
opt_results = load(opt_file);
fprintf('Data loaded successfully.\n');
fprintf('Using ensemble simulation file: %s\n', sim_file);
fprintf('Using ensemble optimization file: %s\n', opt_file);

%% 2. Prepare shared data
shared = struct();
shared.sd_data = sim_results.ensemble_sd_at_eval_time;
shared.fish_data = sim_results.ensemble_fish_at_eval_time;
shared.scenarios_sim = sim_results.scenarios;
shared.f_star_ensemble = opt_results.all_optimal_strategies;
shared.sd_optimal_points = opt_results.all_final_sd;
shared.fish_optimal_points = opt_results.all_final_fish;

max_plausible_sd = 2;
min_positive_kd = 1e-6;
[shared.sd_data, shared.fish_data, shared.f_star_ensemble, ...
    shared.sd_optimal_points, shared.fish_optimal_points, shared.source_parameter_indices] = ...
    align_ensemble_inputs(shared.sd_data, shared.fish_data, shared.f_star_ensemble, ...
    shared.sd_optimal_points, shared.fish_optimal_points, sim_results, opt_results, ...
    sim_file, opt_file, max_plausible_sd, min_positive_kd);

shared.FontSize_axis = 14;
shared.FontSize_label = 16;
shared.FontSize_legend = 14;
shared.FontName_global = 'Arial';

shared.num_strategies = length(shared.scenarios_sim);
shared.strategy_names_short = {'S0', 'S1', 'S2', 'S3', 'S4', 'S5'};
shared.colors = zeros(shared.num_strategies, 3);
for i = 1:shared.num_strategies
    shared.colors(i, :) = shared.scenarios_sim(i).plot_settings.color;
end

shared.color_water = [0.55, 0.75, 0.90];
shared.color_phyto = [0.20, 0.40, 0.60];
shared.color_benth = [0.95, 0.78, 0.40];
shared.color_sub = [0.60, 0.85, 0.60];
shared.color_juvenile = [78 158 168] / 255;
shared.color_adult = [253 207 158] / 255;

shared.mean_sd = zeros(1, shared.num_strategies);
shared.std_sd = zeros(1, shared.num_strategies);
shared.mean_fish = zeros(1, shared.num_strategies);
shared.std_fish = zeros(1, shared.num_strategies);

for i = 1:shared.num_strategies
    if i == 6
        valid_opt = isfinite(shared.sd_optimal_points) & isfinite(shared.fish_optimal_points);
        shared.mean_sd(i) = mean(shared.sd_optimal_points(valid_opt));
        shared.std_sd(i) = std(shared.sd_optimal_points(valid_opt));
        shared.mean_fish(i) = mean(shared.fish_optimal_points(valid_opt));
        shared.std_fish(i) = std(shared.fish_optimal_points(valid_opt));
    else
        valid_i = isfinite(shared.sd_data(:, i)) & isfinite(shared.fish_data(:, i));
        shared.mean_sd(i) = mean(shared.sd_data(valid_i, i));
        shared.std_sd(i) = std(shared.sd_data(valid_i, i));
        shared.mean_fish(i) = mean(shared.fish_data(valid_i, i));
        shared.std_fish(i) = std(shared.fish_data(valid_i, i));
    end
end

params_file = resolve_first_existing_file({ ...
    fullfile(script_dir, '..', '03_water_quality_optimization', 'Successful_Parameters_parallel5.mat'), ...
    fullfile(script_dir, '..', '01_initial_state_main3', 'Successful_Parameters_parallel5.mat'), ...
    fullfile(script_dir, 'Successful_Parameters_parallel5.mat')});
bestfit_result_filename = 'BestFit_Optimization_Result_With_10yr_Simulation.mat';
bestfit_file = resolve_first_existing_file({ ...
    fullfile(script_dir, '..', '03_water_quality_optimization', 'BestFit_Optimization_Result_10yr_parallel5', bestfit_result_filename), ...
    fullfile(script_dir, '..', '03_water_quality_optimization', 'BestFit_Optimization_Result_10yr', bestfit_result_filename), ...
    fullfile(script_dir, 'BestFit_Optimization_Result_10yr_parallel5', bestfit_result_filename), ...
    fullfile(script_dir, 'BestFit_Optimization_Result_10yr', bestfit_result_filename)});

plot_data_metadata = struct();
plot_data_metadata.created_at = datestr(now, 'yyyy-mm-dd HH:MM:SS');
plot_data_metadata.script_file = mfilename('fullpath');
plot_data_metadata.sim_file = file_signature(sim_file);
plot_data_metadata.opt_file = file_signature(opt_file);
plot_data_metadata.params_file = file_signature(params_file);
plot_data_metadata.bestfit_file = file_signature(bestfit_file);
plot_data_metadata.source_parameter_indices = shared.source_parameter_indices;
plot_data_metadata.f_star_size = size(shared.f_star_ensemble);

loaded_saved_plot_data = false;
if use_saved_plot_data && ~force_recompute_plot_data && isfile(plot_data_file)
    cached = load(plot_data_file, 'shared_plot_data', 'plot_data_metadata');
    if isfield(cached, 'shared_plot_data') && isfield(cached, 'plot_data_metadata') && ...
            plot_data_metadata_matches(cached.plot_data_metadata, plot_data_metadata)
        fprintf('--- Loading saved Figure 6 plotting data ---\n');
        fprintf('Saved data file: %s\n', plot_data_file);
        shared.kd_pos = cached.shared_plot_data.kd_pos;
        shared.kd_neg = cached.shared_plot_data.kd_neg;
        loaded_saved_plot_data = true;
    else
        fprintf('Saved Figure 6 plotting data is stale; recomputing panel (c).\n');
    end
end

if ~loaded_saved_plot_data
    [shared.kd_pos, shared.kd_neg] = compute_ensemble_mean_kd_components( ...
        shared.source_parameter_indices, shared.f_star_ensemble, params_file, bestfit_file);
end

shared.total_pos_kd = sum(shared.kd_pos, 2);
shared.total_net_kd = max(shared.total_pos_kd - shared.kd_neg, 0.01);

shared_plot_data = shared;
save(plot_data_file, 'shared_plot_data', 'plot_data_metadata', '-v7.3');
fprintf('Figure 6 plotting data saved: %s\n', plot_data_file);

%% 3. Render requested languages
for k = 1:numel(languages)
    language = upper(string(languages{k}));
    render_language_figure(shared, language, output_folder);
end

fprintf('Finished Kd combined figure generation.\n');

function render_language_figure(shared, language, output_folder)
fprintf('--- 2. Rendering %s version ---\n', language);

cfg = build_language_config(language, shared.strategy_names_short);

fig = figure('Name', sprintf('Figure 6 - 2x2 Combined (%s)', char(language)), ...
    'Position', [50, 50, 1250, 900], 'Color', 'w');
add_bottom_strategy_descriptions(fig, shared, cfg);

% Panel (a)
ax_a = axes('Position', [0.10, 0.58, 0.38, 0.35]); hold on; box on;
for i = 1:shared.num_strategies
    xi = i;
    sd_bottom = shared.mean_sd(i) - shared.std_sd(i);
    sd_top = shared.mean_sd(i) + shared.std_sd(i);

    plot([xi, xi], [sd_bottom, sd_top], '-', 'Color', [shared.colors(i, :), 0.4], 'LineWidth', 7);
    plot([xi-0.12, xi+0.12], [sd_bottom, sd_bottom], '-', 'Color', [shared.colors(i, :), 0.7], 'LineWidth', 1.5);
    plot([xi-0.12, xi+0.12], [sd_top, sd_top], '-', 'Color', [shared.colors(i, :), 0.7], 'LineWidth', 1.5);
    plot(xi, shared.mean_sd(i), 'o', 'MarkerSize', 10, 'MarkerFaceColor', shared.colors(i, :), ...
        'MarkerEdgeColor', 'k', 'LineWidth', 1);
end
h_ref1 = yline(0.48, '--', 'Color', [0.4660 0.6740 0.1880], 'LineWidth', 1.5, 'Alpha', 0.6);
h_ref2 = yline(0.565, ':', 'Color', [0.6350 0.0780 0.1840], 'LineWidth', 1.5, 'Alpha', 0.6);
xlim([0.35, shared.num_strategies + 0.65]);
sd_limits = [shared.mean_sd(:) - shared.std_sd(:); shared.mean_sd(:) + shared.std_sd(:); 0.48; 0.565];
sd_limits = sd_limits(isfinite(sd_limits));
if isempty(sd_limits)
    ylim([0.35, 0.85]);
else
    sd_min = min(sd_limits);
    sd_max = max(sd_limits);
    sd_span = sd_max - sd_min;
    if sd_span < 1e-6
        sd_span = max(abs(sd_max), 0.1) * 0.2;
    end
    ylim([max(0, sd_min - 0.12 * sd_span), sd_max + 0.18 * sd_span]);
end
set(ax_a, 'XTick', 1:shared.num_strategies, 'XTickLabel', cfg.xtick_labels, ...
    'FontSize', shared.FontSize_axis, 'FontName', shared.FontName_global, 'LineWidth', 1);
xtickangle(ax_a, 25);
ylabel(cfg.ylabel_sd, 'FontSize', shared.FontSize_label, 'FontName', shared.FontName_global);
legend([h_ref1, h_ref2], cfg.ref_legend, 'Location', 'northwest', ...
    'FontSize', shared.FontSize_legend, 'FontName', shared.FontName_global);
text(-0.23, 1.08, '(a)', 'Units', 'normalized', 'FontSize', 18, 'FontName', shared.FontName_global);

% Panel (b)
ax_b = axes('Position', [0.58, 0.58, 0.38, 0.35]); hold on; box on;
for i = 1:shared.num_strategies
    if i == 6
        valid_opt = isfinite(shared.sd_optimal_points) & isfinite(shared.fish_optimal_points);
        scatter(shared.sd_optimal_points(valid_opt), shared.fish_optimal_points(valid_opt), ...
            25, shared.colors(i, :), 'filled', 'MarkerFaceAlpha', 0.2, 'MarkerEdgeAlpha', 0.05);
    else
        valid_i = isfinite(shared.sd_data(:, i)) & isfinite(shared.fish_data(:, i));
        scatter(shared.sd_data(valid_i, i), shared.fish_data(valid_i, i), ...
            25, shared.colors(i, :), 'filled', 'MarkerFaceAlpha', 0.2, 'MarkerEdgeAlpha', 0.05);
    end
end
scatter(shared.mean_sd, shared.mean_fish, 160, shared.colors, 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 1.2);

for i = 1:shared.num_strategies
    text(shared.mean_sd(i), shared.mean_fish(i) - 4.0, shared.strategy_names_short{i}, ...
        'FontSize', shared.FontSize_axis, 'FontWeight', 'bold', 'Color', shared.colors(i, :), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
end
xlim([0.35, 1.4]);
xlabel(cfg.ylabel_sd, 'FontSize', shared.FontSize_label, 'FontName', shared.FontName_global);
ylabel(cfg.ylabel_fish, 'FontSize', shared.FontSize_label, 'FontName', shared.FontName_global);
set(ax_b, 'FontSize', shared.FontSize_axis, 'FontName', shared.FontName_global, 'LineWidth', 1);
h_leg_items = gobjects(shared.num_strategies + 1, 1);
for i = 1:shared.num_strategies
    h_leg_items(i) = plot(NaN, NaN, 'o', 'MarkerSize', 7, 'MarkerFaceColor', shared.colors(i, :), 'MarkerEdgeColor', 'k');
end
leg_labels = shared.strategy_names_short;
legend(h_leg_items(1:shared.num_strategies), leg_labels(1:shared.num_strategies), 'Location', 'northeast', ...
    'FontSize', shared.FontSize_legend, 'FontName', shared.FontName_global);
text(-0.23, 1.08, '(b)', 'Units', 'normalized', 'FontSize', 18, 'FontName', shared.FontName_global);

% Panel (c)
ax_c = axes('Position', [0.10, 0.18, 0.38, 0.32]); hold on; box on;
x_pos = 1:shared.num_strategies;
bar_width = 0.55;
h_bar_pos = bar(x_pos, shared.kd_pos, 'stacked', 'BarWidth', bar_width, 'EdgeColor', 'none');
h_bar_pos(1).FaceColor = shared.color_water;
h_bar_pos(2).FaceColor = shared.color_phyto;
h_bar_pos(3).FaceColor = shared.color_benth;
h_bar_neg = bar(x_pos, -shared.kd_neg, bar_width, 'EdgeColor', 'none', 'FaceColor', shared.color_sub);
for i = 1:shared.num_strategies
    if shared.kd_neg(i) > 0.001
        rectangle('Position', [x_pos(i)-bar_width/2-0.02, -shared.kd_neg(i)-0.02, bar_width+0.04, shared.kd_neg(i)+0.04], ...
            'LineStyle', '--', 'EdgeColor', [0.4 0.4 0.4], 'LineWidth', 0.8);
    end
end
plot([0, shared.num_strategies + 1], [0, 0], 'k-', 'LineWidth', 0.8);
for i = 1:shared.num_strategies
    text(x_pos(i), shared.total_pos_kd(i) + 0.1, sprintf('%.2f', shared.total_net_kd(i)), ...
        'HorizontalAlignment', 'center', 'FontSize', shared.FontSize_axis, ...
        'Color', [0.3 0.3 0.3], 'FontName', shared.FontName_global);
end
xlim([0.5, shared.num_strategies + 0.5]);
ylim([-0.5, 5]);
set(ax_c, 'XTick', x_pos, 'XTickLabel', cfg.xtick_labels, ...
    'FontSize', shared.FontSize_axis, 'FontName', shared.FontName_global, 'LineWidth', 1);
xtickangle(ax_c, 25);
ylabel(cfg.ylabel_kd, 'FontSize', shared.FontSize_label, 'FontName', shared.FontName_global);
lgd_c = legend([h_bar_pos(1), h_bar_pos(2), h_bar_pos(3), h_bar_neg], ...
    cfg.kd_legend, 'Location', 'northeast', 'FontSize', shared.FontSize_legend - 1, ...
    'FontName', shared.FontName_global, 'NumColumns', 1);
lgd_c.ItemTokenSize = [12, 12];
text(-0.23, 1.08, '(c)', 'Units', 'normalized', 'FontSize', 18, 'FontName', shared.FontName_global);

% Panel (d)
ax_d = axes('Position', [0.58, 0.18, 0.38, 0.32]); hold on; box on;
valid_opt_idx = all(isfinite(shared.f_star_ensemble), 1);
f_star_valid = shared.f_star_ensemble(:, valid_opt_idx);
num_groups = size(f_star_valid, 1);
for i = 1:num_groups
    if mod(i, 2) == 1
        bg_col = shared.color_juvenile;
    else
        bg_col = shared.color_adult;
    end
    fill([i-0.5, i+0.5, i+0.5, i-0.5], [0, 0, 0.55, 0.55], bg_col, ...
        'FaceAlpha', 0.12, 'EdgeColor', 'none');
end
for i = 1:num_groups
    data_i = f_star_valid(i, ~isnan(f_star_valid(i, :)));
    if isempty(data_i)
        continue;
    end
    q1 = prctile(data_i, 25); q2 = prctile(data_i, 50); q3 = prctile(data_i, 75);
    iqr_val = q3 - q1;
    whisker_low = max(min(data_i), q1 - 1.5 * iqr_val);
    whisker_high = min(max(data_i), q3 + 1.5 * iqr_val);
    if mod(i, 2) == 1
        box_col = shared.color_juvenile;
    else
        box_col = shared.color_adult;
    end
    bw = 0.6;
    fill([i-bw/2, i+bw/2, i+bw/2, i-bw/2], [q1, q1, q3, q3], box_col, ...
        'FaceAlpha', 0.8, 'EdgeColor', 'k');
    plot([i-bw/2, i+bw/2], [q2, q2], 'k-', 'LineWidth', 1.5);
    plot([i, i], [whisker_low, q1], 'k-', 'LineWidth', 1);
    plot([i, i], [q3, whisker_high], 'k-', 'LineWidth', 1);
    plot([i-bw/4, i+bw/4], [whisker_low, whisker_low], 'k-', 'LineWidth', 1);
    plot([i-bw/4, i+bw/4], [whisker_high, whisker_high], 'k-', 'LineWidth', 1);
    outliers = data_i(data_i < whisker_low | data_i > whisker_high);
    if ~isempty(outliers)
        plot(i * ones(size(outliers)), outliers, '.', 'Color', [0.4 0.4 0.4], 'MarkerSize', 5);
    end
end
xlim([0.5, num_groups + 0.5]);
ylim([0, 0.55]);
set(ax_d, 'XTick', 1:num_groups, 'XTickLabel', cfg.group_names, ...
    'FontSize', shared.FontSize_axis, 'FontName', shared.FontName_global, 'LineWidth', 1);
xtickangle(ax_d, 35);
ylabel(cfg.ylabel_fstar, 'FontSize', shared.FontSize_label, 'FontName', shared.FontName_global);
h_juv = fill(NaN, NaN, shared.color_juvenile, 'FaceAlpha', 0.8, 'EdgeColor', 'k');
h_adu = fill(NaN, NaN, shared.color_adult, 'FaceAlpha', 0.8, 'EdgeColor', 'k');
legend([h_juv, h_adu], cfg.stage_legend, 'Location', 'northwest', ...
    'FontSize', shared.FontSize_legend, 'FontName', shared.FontName_global);
text(-0.23, 1.08, '(d)', 'Units', 'normalized', 'FontSize', 18, 'FontName', shared.FontName_global);

fprintf('--- 3. Saving %s figure ---\n', char(language));
output_file = fullfile(output_folder, cfg.output_name);
print(fig, output_file, '-dpng', '-r400');
fprintf('Figure successfully saved: %s\n', output_file);
close(fig);
end

function add_bottom_strategy_descriptions(fig, shared, cfg)
ax_bottom = axes(fig, 'Position', [0.07, 0.035, 0.90, 0.085], 'Visible', 'off');
hold(ax_bottom, 'on');
rectangle(ax_bottom, 'Position', [-0.02, 0.02, 1.04, 0.92], ...
    'EdgeColor', 'k', 'LineWidth', 1.0, 'FaceColor', 'none', ...
    'Clipping', 'off');

col_x = [0.00, 0.34, 0.68];
row_y = [0.72, 0.24];
for i = 1:shared.num_strategies
    col = mod(i - 1, 3) + 1;
    row = floor((i - 1) / 3) + 1;
    x = col_x(col);
    y = row_y(row);

    plot(ax_bottom, x, y, 'o', 'MarkerSize', 6.5, ...
        'MarkerFaceColor', shared.colors(i, :), 'MarkerEdgeColor', 'k', ...
        'LineWidth', 0.8, 'Clipping', 'off');
    text(ax_bottom, x + 0.018, y, cfg.top_strategy_labels{i}, ...
        'FontSize', shared.FontSize_axis, 'FontName', shared.FontName_global, ...
        'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle', ...
        'Color', [0.05 0.05 0.05], 'Interpreter', 'none');
end

xlim(ax_bottom, [-0.02, 1.02]);
ylim(ax_bottom, [0, 1]);
end

function cfg = build_language_config(language, strategy_names_short)
switch upper(language)
    case 'EN'
        cfg.xtick_labels = strategy_names_short;
        strategy_names_full = {'No-Fishing Scenario', 'Historical-Fishing Scenario', ...
            'Carnivorous Fish-Targeted Scenario', 'Benthivorous Fish-Targeted Scenario', ...
            'Commercial Fish-Targeted Scenario', 'Transparency-Optimized Scenario'};
        cfg.legend_strategy_labels = cell(1, numel(strategy_names_short));
        for i = 1:numel(strategy_names_short)
            cfg.legend_strategy_labels{i} = [strategy_names_short{i}, ': ', strategy_names_full{i}];
        end
        cfg.top_strategy_labels = cfg.legend_strategy_labels;
        cfg.ylabel_sd = 'Water transparency S_d (m)';
        cfg.ylabel_fish = 'Total fish biomass (g ww m^{-2})';
        cfg.ylabel_kd = 'Light attenuation coefficient K_d (m^{-1})';
        cfg.ylabel_fstar = 'Optimal fishing mortality f^*';
        cfg.ref_legend = {'Mean of 2012-2018', 'Mean of 1989'};
        cfg.kd_legend = {'Background attenuation', 'Phytoplankton', 'Benthic disturbance', 'Submerged macrophytes'};
        cfg.group_names = {'JTP', 'ATP', 'JPM', 'APM', 'JBM', 'ABM', 'JFF', 'AFF', ...
            'JHF', 'AHF', 'JPO', 'APO', 'JBO', 'ABO', 'JDF', 'ADF'};
        cfg.stage_legend = {'Juvenile stage', 'Adult stage'};
        cfg.output_name = 'Fig6_2x2_Combined_MeanC_EN.png';
    otherwise
        error('Unsupported language: %s', language);
end
end

function [mean_kd_pos, mean_kd_neg] = compute_ensemble_mean_kd_components( ...
    source_parameter_indices, f_star_ensemble, params_file, bestfit_file)

fprintf('--- Computing ensemble-mean K_d components for panel (c) ---\n');
fprintf('Using parameter file: %s\n', params_file);
fprintf('Using best-fit template: %s\n', bestfit_file);

param_data = load(params_file);
bestfit_data = load(bestfit_file);

required_param_fields = {'q_matrix', 'a_matrix', 'AllOptimalFish'};
for k = 1:numel(required_param_fields)
    if ~isfield(param_data, required_param_fields{k})
        error('Parameter file is missing required field: %s', required_param_fields{k});
    end
end
if ~isfield(bestfit_data, 'BS_optimal')
    error('Best-fit file is missing required field: BS_optimal');
end

q_matrix = param_data.q_matrix;
a_matrix = param_data.a_matrix;
all_optimal_fish = param_data.AllOptimalFish;
source_parameter_indices = source_parameter_indices(:)';

if size(f_star_ensemble, 2) ~= numel(source_parameter_indices)
    error('S5 optimized strategy columns (%d) do not match cleaned source index count (%d).', ...
        size(f_star_ensemble, 2), numel(source_parameter_indices));
end
if max(source_parameter_indices) > size(q_matrix, 2) || max(source_parameter_indices) > size(a_matrix, 2)
    error('Cleaned source index exceeds q/a parameter matrix column count.');
end
if max(source_parameter_indices) > size(all_optimal_fish, 2)
    error('Cleaned source index exceeds AllOptimalFish column count.');
end

BS_template = bestfit_data.BS_optimal;
B0 = BS_template.B;
B0([1,3,5,7,9,11,13,15]) = B0([1,3,5,7,9,11,13,15]) / 2;
B0([2,4,6,8,10,12,14,16]) = B0([2,4,6,8,10,12,14,16]) / 2;

evaluation_time = BS_template.fishing_periods.stage3_end;
living_idx = setdiff(1:BS_template.N, BS_template.idxdet);
B_min = 1e-5;
f_max = 0.1;

f_s2 = zeros(16, 1); f_s2(1:6) = 0.4 * f_max;
f_s3 = zeros(16, 1); f_s3(13:16) = 0.4 * f_max;
f_s4 = zeros(16, 1); f_s4(7:14) = 0.4 * f_max;

num_sources = numel(source_parameter_indices);
num_strategies = 6;
kd_pos_samples = nan(num_sources, num_strategies, 3);
kd_neg_samples = nan(num_sources, num_strategies);

ode_options = odeset('NonNegative', 1:BS_template.N, ...
    'Events', @(t, B) living_extinction_event_for_mean_kd(t, B, B_min, living_idx));

for r = 1:num_sources
    if mod(r, 25) == 1 || r == num_sources
        fprintf('[%s] K_d component mean: source %d / %d\n', datestr(now, 'HH:MM:SS'), r, num_sources);
    end

    source_idx = source_parameter_indices(r);
    BS_ensemble = BS_template;
    BS_ensemble.q = q_matrix(:, source_idx);
    BS_ensemble.a = a_matrix(:, source_idx);
    FR_ensemble = Myfunctionalform(BS_ensemble);

    scenario_f_vectors = { ...
        zeros(16, 1), ...
        all_optimal_fish(1:16, source_idx), ...
        f_s2, ...
        f_s3, ...
        f_s4, ...
        f_star_ensemble(:, r)};

    for j = 1:num_strategies
        if any(~isfinite(scenario_f_vectors{j}))
            continue;
        end

        BS_scenario = BS_ensemble;
        BS_scenario.optimal_rates = scenario_f_vectors{j}(:);
        BS_scenario.idx_to_optimize = 1:16;

        try
            [t_out, Bout, te] = ode45(@(t, B) Myfunc_obj(t, B, BS_scenario, FR_ensemble, 0, 0), ...
                [0, evaluation_time], B0, ode_options);

            if ~isempty(te) || isempty(t_out) || t_out(end) < evaluation_time || size(Bout, 1) < 2
                continue;
            end

            B_eval = Bout(end, :);
            if any(B_eval(living_idx) < B_min)
                continue;
            end

            Bphyto = B_eval(BS_scenario.idxpro(1));
            Bsub = B_eval(BS_scenario.idxpro(2));
            Bbenthivores = sum(B_eval(BS_scenario.idxbenthivores));

            kd_pos_samples(r, j, 1) = BS_scenario.kw;
            kd_pos_samples(r, j, 2) = BS_scenario.kc_pro(1) * Bphyto;
            kd_pos_samples(r, j, 3) = BS_scenario.ks * Bbenthivores;
            kd_neg_samples(r, j) = abs(BS_scenario.kc_pro(2) * Bsub);
        catch ME
            warning('K_d component simulation failed for source %d, strategy S%d: %s', ...
                source_idx, j - 1, ME.message);
        end
    end
end

valid_counts = sum(all(isfinite(kd_pos_samples), 3) & isfinite(kd_neg_samples), 1);
fprintf('Valid endpoint counts by strategy for mean panel (c): %s\n', mat2str(valid_counts));

mean_kd_pos = squeeze(mean(kd_pos_samples, 1, 'omitnan'));
mean_kd_neg = mean(kd_neg_samples, 1, 'omitnan')';
end

function [value, isterminal, direction] = living_extinction_event_for_mean_kd(~, B, B_min, living_idx)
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
error('Data files were not found. Please make sure all required files are in the correct folders.\n%s', ...
    strjoin(candidate_files, '\n'));
end

function signature = file_signature(file_path)
info = dir(file_path);
if isempty(info)
    error('File not found while creating cache signature: %s', file_path);
end
signature = struct();
signature.path = char(file_path);
signature.bytes = info.bytes;
signature.datenum = info.datenum;
end

function tf = plot_data_metadata_matches(cached_meta, current_meta)
required_fields = {'sim_file', 'opt_file', 'params_file', 'bestfit_file', ...
    'source_parameter_indices', 'f_star_size'};
for i = 1:numel(required_fields)
    if ~isfield(cached_meta, required_fields{i}) || ~isfield(current_meta, required_fields{i})
        tf = false;
        return;
    end
end

tf = file_signature_matches(cached_meta.sim_file, current_meta.sim_file) && ...
    file_signature_matches(cached_meta.opt_file, current_meta.opt_file) && ...
    file_signature_matches(cached_meta.params_file, current_meta.params_file) && ...
    file_signature_matches(cached_meta.bestfit_file, current_meta.bestfit_file) && ...
    isequal(cached_meta.source_parameter_indices, current_meta.source_parameter_indices) && ...
    isequal(cached_meta.f_star_size, current_meta.f_star_size);
end

function tf = file_signature_matches(cached_sig, current_sig)
tf = isfield(cached_sig, 'path') && isfield(cached_sig, 'bytes') && isfield(cached_sig, 'datenum') && ...
    strcmp(char(cached_sig.path), char(current_sig.path)) && ...
    isequal(cached_sig.bytes, current_sig.bytes) && ...
    abs(cached_sig.datenum - current_sig.datenum) < 1e-6;
end

function [sd_data, fish_data, f_star_ensemble, sd_optimal_points, fish_optimal_points, source_parameter_indices] = ...
    align_ensemble_inputs(sd_data, fish_data, f_star_ensemble, sd_optimal_points, fish_optimal_points, ...
    sim_results, opt_results, sim_file, opt_file, max_plausible_sd, min_positive_kd)

sim_n = min(size(sd_data, 1), size(fish_data, 1));
sd_data = sd_data(1:sim_n, :);
fish_data = fish_data(1:sim_n, :);

sd_optimal_points = sd_optimal_points(:)';
fish_optimal_points = fish_optimal_points(:)';
opt_n = min([size(f_star_ensemble, 2), numel(sd_optimal_points), numel(fish_optimal_points)]);
f_star_ensemble = f_star_ensemble(:, 1:opt_n);
sd_optimal_points = sd_optimal_points(1:opt_n);
fish_optimal_points = fish_optimal_points(1:opt_n);

opt_valid = ~all(isnan(f_star_ensemble), 1) & isfinite(sd_optimal_points) & isfinite(fish_optimal_points);

if ~any(opt_valid)
    error('No valid optimization ensemble columns were found in: %s', opt_file);
end

if isfield(sim_results, 'source_parameter_indices') && numel(sim_results.source_parameter_indices) >= sim_n
    source_parameter_indices_all = sim_results.source_parameter_indices(:)';
    source_parameter_indices_all = source_parameter_indices_all(1:sim_n);
else
    source_parameter_indices_all = 1:sim_n;
end

if isfield(opt_results, 'source_parameter_indices') && numel(opt_results.source_parameter_indices) >= opt_n
    opt_source_indices_all = opt_results.source_parameter_indices(:)';
    opt_source_indices_all = opt_source_indices_all(1:opt_n);
else
    opt_source_indices_all = 1:opt_n;
end

bad_opt = ~opt_valid | sd_optimal_points > max_plausible_sd;
if isfield(opt_results, 'all_final_kd') && numel(opt_results.all_final_kd) >= opt_n
    final_kd = opt_results.all_final_kd(:)';
    final_kd = final_kd(1:opt_n);
    bad_opt = bad_opt | ~isfinite(final_kd) | final_kd < min_positive_kd;
end

opt_clean = opt_valid & ~bad_opt;
opt_clean_idx = find(opt_clean);
bad_source_indices = unique(opt_source_indices_all(bad_opt));

fprintf('--- Figure 6 data cleaning ---\n');
fprintf('Optimization columns removed before plotting: %d\n', nnz(bad_opt));
if any(bad_opt)
    fprintf('Removed optimization column(s): %s\n', mat2str(find(bad_opt)));
    fprintf('Removed source parameter index/indexes: %s\n', mat2str(bad_source_indices));
end

if isempty(opt_clean_idx)
    error('No clean optimization ensemble columns remained after data cleaning: %s', opt_file);
end

[~, sim_keep_rows, opt_valid_pos] = intersect(source_parameter_indices_all, opt_source_indices_all(opt_clean_idx), 'stable');

if ~isempty(sim_keep_rows)
    opt_keep_cols = opt_clean_idx(opt_valid_pos);
elseif sim_n >= max(opt_clean_idx)
    sim_keep_rows = opt_clean_idx;
    opt_keep_cols = opt_clean_idx;
elseif numel(opt_clean_idx) <= sim_n
    sim_keep_rows = 1:numel(opt_clean_idx);
    opt_keep_cols = opt_clean_idx;
else
    common_n = min(sim_n, opt_n);
    sim_keep_rows = 1:common_n;
    opt_keep_cols = opt_clean_idx(1:common_n);
end

sd_data = sd_data(sim_keep_rows, :);
fish_data = fish_data(sim_keep_rows, :);
f_star_ensemble = f_star_ensemble(:, opt_keep_cols);
sd_optimal_points = sd_optimal_points(opt_keep_cols);
fish_optimal_points = fish_optimal_points(opt_keep_cols);
source_parameter_indices = source_parameter_indices_all(sim_keep_rows);

matched_bad_sim_rows = ismember(source_parameter_indices_all, bad_source_indices);
fprintf('Simulation rows removed by matching cleaned source index: %d\n', nnz(matched_bad_sim_rows));
if any(matched_bad_sim_rows)
    fprintf('Removed simulation row(s): %s\n', mat2str(find(matched_bad_sim_rows)));
end

if sim_n ~= opt_n || numel(opt_clean_idx) ~= opt_n || numel(sim_keep_rows) ~= sim_n
    fprintf(['Ensemble alignment notice:\n' ...
        '  Simulation rows: %d (%s)\n' ...
        '  Optimization columns: %d, clean columns: %d (%s)\n' ...
        '  Rows used for Figure 6: %d\n'], ...
        sim_n, sim_file, opt_n, numel(opt_clean_idx), opt_file, numel(sim_keep_rows));
end
end
