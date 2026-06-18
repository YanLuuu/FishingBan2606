% main_scenario_analysis.m
% Runs six management scenarios and generates the scenario-comparison figures.


clc;
clear;
close all;

use_parallel_results = true;
bestfit_result_filename = 'BestFit_Optimization_Result_With_10yr_Simulation.mat';

fprintf('--- 1. Initialize and load data ---\n');

output_folder = 'Scenario_Comparison_Figures_Final_Polished';
if ~exist(output_folder, 'dir'), mkdir(output_folder); end
output_folder_individual = fullfile(output_folder, 'Individual_Scenario_Biomass_Plots');
if ~exist(output_folder_individual, 'dir'), mkdir(output_folder_individual); end

if use_parallel_results
    bestfit_candidates = { ...
        fullfile('..', '03_water_quality_optimization', 'BestFit_Optimization_Result_10yr_parallel5', bestfit_result_filename), ...
        fullfile('BestFit_Optimization_Result_10yr_parallel5', bestfit_result_filename), ...
        fullfile('..', 'BestFit_Optimization_Result_10yr_parallel5', bestfit_result_filename), ...
        fullfile('BestFit_Optimization_Result_10yr', bestfit_result_filename), ...
        fullfile('..', 'BestFit_Optimization_Result_10yr', bestfit_result_filename)};
else
    bestfit_candidates = { ...
        fullfile('BestFit_Optimization_Result_10yr', bestfit_result_filename), ...
        fullfile('..', 'BestFit_Optimization_Result_10yr', bestfit_result_filename)};
end

bestfit_file = resolve_first_existing_file(bestfit_candidates);
loaded_bestfit = load(bestfit_file);
fprintf('Loaded optimization results and model parameters: %s\n', bestfit_file);

field_names = fieldnames(loaded_bestfit);
for k = 1:numel(field_names)
    eval([field_names{k}, ' = loaded_bestfit.(field_names{k});']);
end

BS_base = BS_optimal; 
FR = Myfunctionalform(BS_base);
tspan = Tout; 
B0 = BS_base.B; 
B0([1,3,5,7,9,11,13,15]) = B0([1,3,5,7,9,11,13,15])/2;
B0([2,4,6,8,10,12,14,16]) = B0([2,4,6,8,10,12,14,16])/2;

f_max = 0.1;
f_cal = resolve_calibrated_fishing_vector(BS_base, loaded_bestfit, bestfit_file);

fprintf('--- 2. Define six comparison scenarios ---\n');
scenarios = struct();
num_scenarios = 6;

% S0
scenarios(1).title_name = 'S0: No-Fishing Scenario';
scenarios(1).name = 'S0_No_Fishing_Scenario';
scenarios(1).f_vector = zeros(16, 1);
scenarios(1).color = [0.4660 0.6740 0.1880];
% S1
scenarios(2).title_name = 'S1: Historical-Fishing Scenario';
scenarios(2).name = 'S1_Historical_Fishing_Scenario';
scenarios(2).f_vector = f_cal;
scenarios(2).color = [0.6350 0.0780 0.1840];
% S2
scenarios(3).title_name = 'S2: Carnivorous Fish-Targeted Scenario';
scenarios(3).name = 'S2_Carnivorous_Fish_Targeted_Scenario';
f_s2 = zeros(16, 1);
f_s2(1:6) = 0.4 * f_max; 
scenarios(3).f_vector = f_s2;
scenarios(3).color = [0.8500 0.3250 0.0980];
% S3
scenarios(4).title_name = 'S3: Benthivorous Fish-Targeted Scenario';
scenarios(4).name = 'S3_Benthivorous_Fish_Targeted_Scenario';
f_s3 = zeros(16, 1);
f_s3(13:16) = 0.4 * f_max; 
scenarios(4).f_vector = f_s3;
scenarios(4).color = [0.9290 0.6940 0.1250];
% S4
scenarios(5).title_name = 'S4: Commercial Fish-Targeted Scenario';
scenarios(5).name = 'S4_Commercial_Fish_Targeted_Scenario';
f_s4 = zeros(16, 1);
f_s4(7:14) = 0.4 * f_max; 
scenarios(5).f_vector = f_s4;
scenarios(5).color = [0.4940 0.1840 0.5560];
% S5
scenarios(6).title_name = 'S5: Transparency-Optimized Scenario';
scenarios(6).name = 'S5_Transparency_Optimized_Scenario';
scenarios(6).f_vector = final_f_star(:);
scenarios(6).color = [0 0.4470 0.7410];

disp('Scenario definitions completed.');


fprintf('--- 3. Run simulations for all scenarios ---\n');
results = struct();
results.Bout = cell(1, num_scenarios);
options = odeset('NonNegative', 1:BS_base.N);
for i = 1:num_scenarios
    fprintf('  Running scenario: %s\n', scenarios(i).title_name);
    BS_current = BS_base;
    BS_current.optimal_rates = scenarios(i).f_vector;
    BS_current.idx_to_optimize = 1:16; 
    [~, Bout_current] = ode45(@(t,B)Myfunc_obj(t,B,BS_current,FR,0,0), tspan, B0, options);
    results.Bout{i} = Bout_current;
end
results.Tout = tspan;
fprintf('All scenario simulations completed.\n');

fprintf('--- 4. Calculate key indicators (Kd, Sd) for all scenarios ---\n');
results.Kd_ts = cell(1, num_scenarios);
results.Sd_ts = cell(1, num_scenarios);
C_secchi = BS_base.C_secchi;
for i = 1:num_scenarios
    Bout_i = results.Bout{i};
    Kd_timeseries = zeros(length(tspan), 1);
    for t_idx = 1:length(tspan)
        B_t = Bout_i(t_idx, :);
        Bphyto_t = B_t(BS_base.idxpro(1)); Bsub_t = B_t(BS_base.idxpro(2));
        Bdet_t = B_t(BS_base.idxdet); Bbenthivores_t = sum(B_t(BS_base.idxbenthivores));
        Kd_timeseries(t_idx) = BS_base.kw + BS_base.kc_pro(1) * Bphyto_t + BS_base.ke * Bdet_t + BS_base.ks * Bbenthivores_t + BS_base.kc_pro(2) * Bsub_t;
    end
    results.Kd_ts{i} = Kd_timeseries;
    results.Sd_ts{i} = C_secchi ./ Kd_timeseries;
end
disp('Key indicator calculation completed.');


fprintf('--- 5. Generate final visualization figures ---\n');

for i = 1:num_scenarios
    fig_ind = figure('Name', ['Biomass dynamics: ' scenarios(i).title_name], 'Position', [50, 50, 1200, 700], 'Visible', 'off');
    semilogy(results.Tout, results.Bout{i}, 'LineWidth', 1.5);
    grid on;
    xlabel('Time (days)', 'FontSize', 16);
    ylabel('Biomass (g ww m^{-2})', 'FontSize', 16);
    title(scenarios(i).title_name, 'FontSize', 16);
    xlim([0, results.Tout(end)]);
    ylim([1e-5, 1e3]);
    ax = gca; ax.FontSize = 16; box on;
    filename = fullfile(output_folder_individual, [scenarios(i).name, '_Biomass_Dynamics.png']);
    print(fig_ind, filename, '-dpng', '-r300');
    close(fig_ind);
end
fprintf('Saved all single-scenario biomass dynamics figures.\n');

fig1 = figure('Name', 'Core Ecological Responses', 'Position', [100 100 1000 900]);
sgtitle('Time-Series Dynamics of Core Ecological Indicators under Different Strategies', 'FontSize', 16);

subplot(3,1,1);
hold on;

for i = 1:num_scenarios
    plot(results.Tout, results.Sd_ts{i}, 'LineWidth', 2, 'Color', scenarios(i).color);
end

hold off; grid on;
set(gca, 'YScale', 'log');  % Y
ylabel('Water transparency (m)', 'FontSize', 16);
title('Macroscopic outcome: Secchi depth', 'FontSize', 16);
legend({scenarios.title_name}, 'Location', 'best', 'FontSize', 14);
ax = gca; ax.FontSize = 16; box on;

subplot(3,1,2);
hold on;
for i = 1:num_scenarios
    semilogy(results.Tout, results.Bout{i}(:, BS_base.idxpro(1)), 'LineWidth', 2, 'Color', scenarios(i).color);
end
hold off; grid on;
ylabel('Biomass (g ww m^{-2})', 'FontSize', 16);
title('Process: phytoplankton biomass', 'FontSize', 16);
ax = gca; ax.FontSize = 16; box on;

subplot(3,1,3);
hold on;
for i = 1:num_scenarios
    semilogy(results.Tout, results.Bout{i}(:, BS_base.idxpro(2)), 'LineWidth', 2, 'Color', scenarios(i).color);
end
hold off; grid on;
xlabel('Time (days)', 'FontSize', 16);
ylabel('Biomass (g ww m^{-2})', 'FontSize', 16);
title('Process: submerged macrophyte biomass', 'FontSize', 16);
ax = gca; ax.FontSize = 16; box on;
print(fig1, fullfile(output_folder, 'Fig1_Core_Ecological_Responses.png'), '-dpng', '-r300');


fig2 = figure('Name', 'Optimal Strategy Analysis', 'Position', [150 150 1200 600]);
sgtitle('Detailed Analysis of the Optimal Strategy (S5)', 'FontSize', 16);

subplot(1,3,1);
bar_data = [scenarios(2).f_vector, scenarios(6).f_vector];
b = bar(bar_data, 'grouped');
b(1).FaceColor = scenarios(2).color;
b(2).FaceColor = scenarios(6).color;
xlabel('Functional group (G1-G16)', 'FontSize', 16);
ylabel('Fishing mortality f', 'FontSize', 16);
title('Fishing Strategy Comparison', 'FontSize', 16);
legend('S1: Historical strategy', 'S5: Optimal strategy', 'Location', 'northeast');
grid on; xlim([0.5, 16.5]);
ax = gca; ax.FontSize = 16; box on;

subplot(1,3,2);
if exist('optimization_history', 'var') && ~isempty(optimization_history)
    plot(optimization_history(:, 1), optimization_history(:, 2), 'k-o', 'LineWidth', 1.5, 'MarkerSize', 4);
    xlabel('Iteration', 'FontSize', 16);
    ylabel('Objective value (Kd)', 'FontSize', 16);
    title('Optimization Convergence Curve', 'FontSize', 16);
    grid on;
else
    text(0.5, 0.5, {'No convergence history found'}, 'HorizontalAlignment', 'center', 'Color', 'r');
end
ax = gca; ax.FontSize = 16; box on;

ax3 = subplot(1,3,3);
group_defs = { ...
    'Piscivorous', 1:6, [0.8500 0.3250 0.0980]; ... 
    'Filter-feeding/herbivorous', 7:10, [0.4660 0.6740 0.1880]; ...
    'Omnivorous', 11:14, [0.4940 0.1840 0.5560]; ...
    'Detritivorous', 15:16, [0.5 0.5 0.5] ...      
};
f_star_s5 = scenarios(6).f_vector;
all_labels = {}; all_values = []; all_colors = []; group_indices = []; start_idx = 1;
for i = 1:size(group_defs, 1)
    indices = group_defs{i, 2}; group_values = f_star_s5(indices);
    group_labels = arrayfun(@(x) sprintf('G%d', x), indices, 'UniformOutput', false);
    [sorted_vals, sort_idx] = sort(group_values, 'descend');
    sorted_labels = group_labels(sort_idx);
    all_values = [all_values; sorted_vals]; all_labels = [all_labels; sorted_labels(:)];
    all_colors = [all_colors; repmat(group_defs{i, 3}, length(indices), 1)];
    end_idx = start_idx + length(indices) - 1; group_indices(i, :) = [start_idx, end_idx];
    start_idx = end_idx + 1;
end
b_h = barh(all_values, 'FaceColor', 'flat'); b_h.CData = all_colors;
set(gca, 'YDir', 'reverse', 'YTick', 1:16, 'YTickLabel', all_labels);
xlabel('Optimal fishing mortality f^*', 'FontSize', 16); ylabel('Functional group', 'FontSize', 16);
title('Fishing Pressure Distribution under the Optimal Strategy', 'FontSize', 16);
grid on; ylim([0.5, 16.5]);
for i = 1:size(group_indices, 1) - 1
    line(xlim, [group_indices(i, 2) + 0.5, group_indices(i, 2) + 0.5], 'Color', 'k', 'LineStyle', '--');
end
for i = 1:size(group_defs, 1)
    text(max(xlim)*1.05, mean(group_indices(i, :)), group_defs{i,1}, 'HorizontalAlignment', 'left', ...
         'VerticalAlignment', 'middle', 'Rotation', -90, 'Color', group_defs{i,3});
end
ax = gca; ax.FontSize = 16; box on;
print(fig2, fullfile(output_folder, 'Fig2_Optimal_Strategy_Analysis.png'), '-dpng', '-r300');

fig3 = figure('Name', 'Underwater Light-Field Dynamics', 'Position', [100 100 1600 800]);
sgtitle('Spatiotemporal Comparison of the Underwater Light Field under Different Strategies', 'FontSize', 16, 'FontWeight', 'bold');

z_grid = linspace(0, BS_base.z_ben, 100); 
time_grid = results.Tout;
plot_grid_rows = 2;
plot_grid_cols = 3;

for i = 1:num_scenarios
    light_field = zeros(length(z_grid), length(time_grid));
    for t_idx = 1:length(time_grid)
        light_field(:, t_idx) = BS_base.I0 * exp(-results.Kd_ts{i}(t_idx) * z_grid');
    end
    
    subplot(plot_grid_rows, plot_grid_cols, i);
    imagesc(time_grid, z_grid, light_field);
    hold on;
    plot([0, time_grid(end)], [BS_base.z_mix, BS_base.z_mix], 'w--', 'LineWidth', 2);
    hold off;
    
    set(gca, 'YDir', 'reverse');
    colormap('jet');
    
    xlabel('Time (days)', 'FontSize', 16);
    ylabel('Depth (m)', 'FontSize', 16);
    title(scenarios(i).title_name, 'FontSize', 16);
    
    if i == plot_grid_cols || i == num_scenarios
        c = colorbar;
        c.Label.String = 'Light intensity';
        c.FontSize = 16;
    end
    
    clim([0, BS_base.I0]);
    
    if i == 1
        legend('Mixed-layer depth', 'Location', 'southwest', 'TextColor', 'white');
    end
    
    ax = gca; ax.FontSize = 16; box on;
end

print(fig3, fullfile(output_folder, 'Fig3_Underwater_Light_Field_All_Scenarios.png'), '-dpng', '-r300');


fig4 = figure('Name', 'Tradeoff and Assessment', 'Position', [250 250 1200 600]);
sgtitle('Multidimensional Integrated Assessment', 'FontSize', 16);
evaluation_time_days = BS_base.fishing_periods.stage3_end;
[~, eval_idx] = min(abs(results.Tout - evaluation_time_days));
fprintf('Evaluation time: T = %d days (time-series index %d)\n', evaluation_time_days, eval_idx);
final_metrics = zeros(num_scenarios, 4);
for i = 1:num_scenarios
    final_metrics(i, 1) = results.Sd_ts{i}(eval_idx);
    final_metrics(i, 2) = results.Bout{i}(eval_idx, BS_base.idxpro(2));
    total_fish = sum(results.Bout{i}(eval_idx, 1:16));
    final_metrics(i, 3) = total_fish;
    final_metrics(i, 4) = sum(results.Bout{i}(eval_idx, 1:6)) / max(total_fish, 1e-6);
end
results.eval_idx = eval_idx;
results.evaluation_time_days = evaluation_time_days;

subplot(1,2,1); hold on;
color_matrix = vertcat(scenarios.color); 
scatter(final_metrics(:,1), final_metrics(:,3), 150, color_matrix, 'filled', 'MarkerEdgeColor', 'k');
h_legend = gobjects(num_scenarios, 1);
for i = 1:num_scenarios
    h_legend(i) = plot(NaN, NaN, 'o', 'MarkerFaceColor', scenarios(i).color, 'MarkerEdgeColor', 'k');
end
legend(h_legend, {scenarios.title_name}, 'Location', 'best', 'FontSize', 14);
hold off; grid on;
xlabel('Ecological benefit: Secchi depth (m)', 'FontSize', 16); ylabel('Fishery potential: total fish biomass', 'FontSize', 16);
title('Ecological-Economic Tradeoff', 'FontSize', 16);
ax = gca; ax.FontSize = 16; box on;

subplot(1,2,2);
labels_radar = {'Secchi depth', 'Submerged macrophytes', 'Total fish biomass', 'Structural health'};
data_radar_raw = final_metrics;
data_radar_normalized = zeros(size(data_radar_raw));
for i = 1:size(data_radar_raw, 2)
    min_val = min(data_radar_raw(:, i)); range_val = max(data_radar_raw(:, i)) - min_val;
    if range_val < 1e-9, data_radar_normalized(:, i) = 1; else, data_radar_normalized(:, i) = (data_radar_raw(:, i) - min_val) / range_val; end
end
plot_options = struct('AxesLabels', {labels_radar}, 'Color', color_matrix, 'LineWidth', 2.5, ...
    'MarkerSize', 8, 'FillOption', 'on', 'FillTransparency', 0.15, ...
    'Legend', {{scenarios.title_name}}, 'Title', 'Integrated Health Assessment Radar Plot', 'FontSize', 16, ...
    'AxesLimits', repmat([0, 1], length(labels_radar), 1), 'AxesInterval', 5);
beautiful_spider_plot(data_radar_normalized', plot_options);

print(fig4, fullfile(output_folder, 'Fig4_Tradeoff_and_Assessment_at_Eval_Time.png'), '-dpng', '-r300');

fprintf('--- Analysis completed. All figures saved to folder "%s" ---\n', output_folder);


fprintf('--- Saving complete results for post-processing ---\n');
save(fullfile(output_folder, 'All_Scenario_Results.mat'), 'results', 'scenarios', 'BS_base');
fprintf('Complete results saved.\n');

fprintf('\n--- 6. Run supplementary analysis module ---\n');

try
    load(fullfile(output_folder, 'All_Scenario_Results.mat'));
    fprintf('Loaded complete scenario results for post-processing.\n');
catch
    error('Error: All_Scenario_Results.mat was not found. Ensure that the main script completed and saved results.');
end

idx_S0 = 1;
idx_S5 = 6;
[~, eval_idx] = min(abs(results.Tout - BS_base.fishing_periods.stage3_end));
B_final_S0 = results.Bout{idx_S0}(eval_idx, :)';
B_final_S5 = results.Bout{idx_S5}(eval_idx, :)';

fig5 = figure('Name', 'Ecosystem Structure Comparison', 'Position', [100 100 1200 600]);
sgtitle('Final Ecosystem Structure Comparison: S0 (No Fishing) vs. S5 (Optimized Strategy)', 'FontSize', 16, 'FontWeight', 'bold');

subplot(1, 2, 1);
bar_data_struct = [B_final_S0(1:16), B_final_S5(1:16)];
b_struct = bar(log10(bar_data_struct), 'grouped');
b_struct(1).FaceColor = scenarios(idx_S0).color;
b_struct(2).FaceColor = scenarios(idx_S5).color;
grid on;
xlabel('Functional group (G1-G16)', 'FontSize', 16);
ylabel('log_{10}(biomass)', 'FontSize', 16);
title('Fish Functional-Group Biomass Distribution', 'FontSize', 16);
legend(scenarios(idx_S0).title_name, scenarios(idx_S5).title_name, 'Location', 'northwest');
xlim([0.5, 16.5]);
ax = gca; ax.FontSize = 16; box on;

subplot(1, 2, 2);
TSB_S0 = sum(B_final_S0);
TSB_S5 = sum(B_final_S5);
Piscivore_B_S0 = sum(B_final_S0(1:6));
Piscivore_B_S5 = sum(B_final_S5(1:6));
TotalFish_B_S0 = sum(B_final_S0(1:16));
TotalFish_B_S5 = sum(B_final_S5(1:16));
Health_S0 = Piscivore_B_S0 / TotalFish_B_S0;
Health_S5 = Piscivore_B_S5 / TotalFish_B_S5;
Filter_path_S0 = sum(B_final_S0(7:8));
Filter_path_S5 = sum(B_final_S5(7:8));
Detritus_path_S0 = sum(B_final_S0(15:16));
Detritus_path_S5 = sum(B_final_S5(15:16));
Path_ratio_S0 = Filter_path_S0 / Detritus_path_S0;
Path_ratio_S5 = Filter_path_S5 / Detritus_path_S5;
Maturity_S0 = B_final_S0(BS_base.idxpro(2)) / B_final_S0(BS_base.idxpro(1));
Maturity_S5 = B_final_S5(BS_base.idxpro(2)) / B_final_S5(BS_base.idxpro(1));

labels_ena = {'Total biomass', 'Structural health', 'Energy pathway ratio', 'System maturity'};
data_ena_raw = [TSB_S0, Health_S0, Path_ratio_S0, Maturity_S0; ...
                TSB_S5, Health_S5, Path_ratio_S5, Maturity_S5]';
data_ena_normalized = zeros(size(data_ena_raw));
for i = 1:size(data_ena_raw, 1)
    min_val = min(data_ena_raw(i, :));
    range_val = max(data_ena_raw(i, :)) - min_val;
    if range_val < 1e-9
        data_ena_normalized(i, :) = 1;
    else
        data_ena_normalized(i, :) = (data_ena_raw(i, :) - min_val) / range_val;
    end
end
plot_options_ena = struct('AxesLabels', {labels_ena}, ...
    'Color', [scenarios(idx_S0).color; scenarios(idx_S5).color], ...
    'LineWidth', 2.5, 'MarkerSize', 8, 'FillOption', 'on', 'FillTransparency', 0.2, ...
    'Legend', {{scenarios(idx_S0).title_name, scenarios(idx_S5).title_name}}, ...
    'Title', 'Comparison of Ecosystem Health Indicators', 'FontSize', 16, ...
    'AxesLimits', repmat([0, 1], length(labels_ena), 1));
beautiful_spider_plot(data_ena_normalized, plot_options_ena);

print(fig5, fullfile(output_folder, 'Fig5_System_Structure_Comparison.png'), '-dpng', '-r300');
fprintf('Generated and saved Fig. 5: ecosystem structure comparison.\n');

fig6 = figure('Name', 'Final Turbidity Contribution Analysis', 'Position', [150 150 1000 500]);

kd_positive_components = zeros(num_scenarios, 4);
kd_clarifying_effect = zeros(num_scenarios, 1);
for i = 1:num_scenarios
    B_final_i = results.Bout{i}(eval_idx, :);
    Bphyto = B_final_i(BS_base.idxpro(1));
    Bsub = B_final_i(BS_base.idxpro(2));
    Bdet = B_final_i(BS_base.idxdet);
    Bbenthivores = sum(B_final_i(BS_base.idxbenthivores));
    kd_positive_components(i, 1) = BS_base.kw;
    kd_positive_components(i, 2) = BS_base.kc_pro(1) * Bphyto;
    kd_positive_components(i, 3) = BS_base.ke * Bdet;
    kd_positive_components(i, 4) = BS_base.ks * Bbenthivores;
    kd_clarifying_effect(i) = -BS_base.kc_pro(2) * Bsub;
end
total_positive_kd = sum(kd_positive_components, 2);
total_net_kd = total_positive_kd - kd_clarifying_effect;
C_secchi = BS_base.C_secchi;
total_sd = C_secchi ./ total_net_kd;

yyaxis left;
ax_left = gca;
hold(ax_left, 'on');
bar_width = 0.7;
b_positive = bar(ax_left, kd_positive_components, 'stacked', 'BarWidth', bar_width);
color_water = [190, 220, 235] / 255;
color_phyto = [60, 120, 170] / 255;
color_detritus = [220, 100, 30] / 255;
color_benthivores = [250, 200, 80] / 255;
b_positive(1).FaceColor = color_water;
b_positive(2).FaceColor = color_phyto;
b_positive(3).FaceColor = color_detritus;
b_positive(4).FaceColor = color_benthivores;
for k = 1:length(b_positive)
    b_positive(k).EdgeColor = [0.3 0.3 0.3];
    b_positive(k).LineWidth = 1;
end

color_clarifying = [0, 158, 115] / 255;
x_locations = 1:num_scenarios;
for i = 1:num_scenarios
    if kd_clarifying_effect(i) > 0.001
        x_rect = [i - bar_width / 2, i + bar_width / 2, i + bar_width / 2, i - bar_width / 2];
        y_rect = [total_net_kd(i), total_net_kd(i), total_positive_kd(i), total_positive_kd(i)];
        patch(ax_left, x_rect, y_rect, color_clarifying, ...
            'FaceAlpha', 0.1, 'EdgeColor', color_clarifying, ...
            'LineStyle', '--', 'LineWidth', 1.5);
        num_hatch_lines = 5;
        for j = linspace(0, 1, num_hatch_lines)
            x_hatch = [x_rect(1), x_rect(2)];
            y_hatch = [total_net_kd(i) + j * kd_clarifying_effect(i), ...
                       total_positive_kd(i) - (1 - j) * kd_clarifying_effect(i)];
            plot(ax_left, x_hatch, y_hatch, 'Color', [color_clarifying, 0.6], 'LineWidth', 1);
        end
    end
    plot(ax_left, [i - bar_width / 2, i + bar_width / 2], [total_net_kd(i), total_net_kd(i)], 'Color', [0.3 0.3 0.3], 'LineWidth', 2);
    text(ax_left, i, total_net_kd(i) + 0.08, sprintf('Kd=%.2f', total_net_kd(i)), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', ...
        'FontSize', 16, 'FontWeight', 'normal');
end
ylabel(ax_left, 'Light attenuation coefficient Kd (m^{-1})', 'FontSize', 16, 'FontWeight', 'normal');
ax_left.YColor = 'k';
ylim_kd_max = max(total_positive_kd) * 1.15;
set(ax_left, 'YLim', [0, ylim_kd_max]);
hold(ax_left, 'off');

yyaxis right;
ax_right = gca;
sd_line_color = [0.2 0.2 0.2];
plot(ax_right, x_locations, total_sd, '-o', ...
    'LineWidth', 2, 'MarkerSize', 8, ...
    'Color', sd_line_color, 'MarkerFaceColor', sd_line_color, 'MarkerEdgeColor', 'k');
ylabel(ax_right, 'Corresponding Secchi depth Sd (m)', 'FontSize', 16, 'FontWeight', 'normal');
ax_right.YColor = sd_line_color;
set(ax_right, 'YLim', [0, 1.05], 'YTick', 0:0.1:1);
ax_right.XAxis.Visible = 'off';
ax_right.YGrid = 'off';

bar_labels = {scenarios.title_name};
ax_left.XAxis.Visible = 'on';
set(ax_left, 'XTick', x_locations, 'XTickLabel', bar_labels, 'XTickLabelRotation', 15);
grid(ax_left, 'on');
ax_left.GridColor = [0.8 0.8 0.8];
ax_left.GridAlpha = 0.6;
set(ax_left, 'FontSize', 16, 'FontWeight', 'normal');
set(ax_right, 'FontSize', 16, 'FontWeight', 'normal');
xlim(ax_left, [0.5, num_scenarios + 0.5]);
box(ax_left, 'on');

hold(ax_left, 'on');
h1 = bar(NaN, NaN, 'FaceColor', color_water, 'EdgeColor', [0.3 0.3 0.3]);
h2 = bar(NaN, NaN, 'FaceColor', color_phyto, 'EdgeColor', [0.3 0.3 0.3]);
h3 = bar(NaN, NaN, 'FaceColor', color_detritus, 'EdgeColor', [0.3 0.3 0.3]);
h4 = bar(NaN, NaN, 'FaceColor', color_benthivores, 'EdgeColor', [0.3 0.3 0.3]);
h5_bg = patch(NaN, NaN, color_clarifying, 'FaceAlpha', 0.1, 'EdgeColor', color_clarifying, 'LineStyle', '--');
h6 = plot(NaN, NaN, '-o', 'Color', sd_line_color, 'MarkerFaceColor', sd_line_color, 'MarkerEdgeColor', 'k');
hold(ax_left, 'off');

legend_handles = [h1, h2, h3, h4, h5_bg, h6];
legend_labels = {'Pure-water background', 'Phytoplankton', 'Detritus', 'Benthivorous fish disturbance', 'Submerged macrophyte clarification effect', 'Total Secchi depth (Sd)'};
lgd = legend(legend_handles, legend_labels, 'Location', 'northwest', 'FontSize', 14);
lgd.Box = 'on';

print(fig6, fullfile(output_folder, 'Fig6_Final_Fixed.png'), '-dpng', '-r600');
fprintf('Generated and saved Fig. 6: integrated Kd contribution plot.\n');

function beautiful_spider_plot(data, varargin)
% BEAUTIFUL_SPIDER_PLOT - Creates a visually appealing spider (radar) plot.
% This version uses inputParser for robust argument handling, suitable for
% all MATLAB environments including use as a local function.
% SYNTAX:
% INPUTS:
%   data    - A P-by-N matrix of data to plot, where P is the number of
%             axes (properties) and N is the number of data series.
%             Data should be normalized, typically between 0 and 1.
%   varargin- A set of name-value pairs or a single structure for customization.

p = inputParser;

% Define defaults based on the size of the input data
[num_axes_default, num_series_default] = size(data);

defaultAxesLabels = arrayfun(@(x) sprintf('Axis %d', x), 1:num_axes_default, 'UniformOutput', false);
defaultAxesLimits = [];
defaultAxesInterval = 5;
defaultColor = parula(num_series_default);
defaultLineWidth = 2.5;
defaultMarker = 'o';
defaultMarkerSize = 8;
defaultFillOption = 'on';
defaultFillTransparency = 0.2;
defaultLegend = {};
defaultTitle = '';
defaultFontName = 'Helvetica';
defaultFontSize = 12;
defaultAxesColor = [0.7 0.7 0.7];
defaultBackgroundColor = 'none';

% Add parameters to the parser
addRequired(p, 'data', @isnumeric);
addParameter(p, 'AxesLabels', defaultAxesLabels, @iscell);
addParameter(p, 'AxesLimits', defaultAxesLimits, @isnumeric);
addParameter(p, 'AxesInterval', defaultAxesInterval, @isnumeric);
addParameter(p, 'Color', defaultColor, @isnumeric);
addParameter(p, 'LineWidth', defaultLineWidth, @isnumeric);
addParameter(p, 'Marker', defaultMarker, @ischar);
addParameter(p, 'MarkerSize', defaultMarkerSize, @isnumeric);
addParameter(p, 'FillOption', defaultFillOption, @ischar);
addParameter(p, 'FillTransparency', defaultFillTransparency, @isnumeric);
addParameter(p, 'Legend', defaultLegend, @iscell);
addParameter(p, 'Title', defaultTitle, @ischar);
addParameter(p, 'FontName', defaultFontName, @ischar);
addParameter(p, 'FontSize', defaultFontSize, @isnumeric);
addParameter(p, 'AxesColor', defaultAxesColor, @isnumeric);
addParameter(p, 'BackgroundColor', defaultBackgroundColor);

% Handle the case where a structure is passed instead of name-value pairs
if nargin > 1 && isstruct(varargin{1})
    % Convert the structure to a name-value cell array
    options_struct = varargin{1};
    varargin = [fieldnames(options_struct), struct2cell(options_struct)]';
end

% Parse the inputs
parse(p, data, varargin{:});
options = p.Results; % All options are now in this structure

[num_axes, num_series] = size(data);

% Default axis limits if not provided (now uses parsed options)
if isempty(options.AxesLimits)
    min_val = min(data(:));
    max_val = max(data(:));
    options.AxesLimits = repmat([min_val, max_val], num_axes, 1);
else
    min_val = min(options.AxesLimits(:,1));
    max_val = max(options.AxesLimits(:,2));
end

hold on; axis square; axis off;
thetas = linspace(pi/2, 2.5*pi, num_axes + 1);
thetas = thetas(1:end-1);
max_radius = 1.0;

for i = 1:options.AxesInterval
    radius = max_radius * (i / options.AxesInterval);
    plot(radius * cos(thetas([1:end, 1])), radius * sin(thetas([1:end, 1])), ...
        '-', 'Color', options.AxesColor, 'LineWidth', 0.75);
end
for i = 1:num_axes
    plot([0, max_radius * cos(thetas(i))], [0, max_radius * sin(thetas(i))], ...
        '-', 'Color', options.AxesColor, 'LineWidth', 0.75);
end

for s = 1:num_series
    series_data = data(:, s);
    min_lims = options.AxesLimits(:, 1);
    range_lims = options.AxesLimits(:, 2) - min_lims;
    range_lims(range_lims == 0) = 1;
    
    radii = max_radius * (series_data - min_lims) ./ range_lims;
    radii_loop = [radii(:); radii(1)];
    thetas_loop = [thetas, thetas(1)]';
    
    X = radii_loop .* cos(thetas_loop);
    Y = radii_loop .* sin(thetas_loop);
    
    if strcmpi(options.FillOption, 'on')
        fill(X, Y, options.Color(s, :), 'FaceAlpha', options.FillTransparency, 'EdgeColor', 'none');
    end
    
    plot(X, Y, 'LineWidth', options.LineWidth, 'Color', options.Color(s, :), ...
        'Marker', options.Marker, 'MarkerSize', options.MarkerSize, 'MarkerFaceColor', options.Color(s, :));
end

for i = 1:num_axes
    label_radius = max_radius * 1.1;
    x_label = label_radius * cos(thetas(i));
    y_label = label_radius * sin(thetas(i));
    
    if abs(x_label) < 1e-6, ha = 'center'; elseif x_label > 0, ha = 'left'; else, ha = 'right'; end
    
    text(x_label, y_label, options.AxesLabels{i}, ...
        'HorizontalAlignment', ha, 'VerticalAlignment', 'middle', ...
        'FontName', options.FontName, 'FontSize', options.FontSize);
end

for i = 1:options.AxesInterval
    tick_val = min_val + (max_val - min_val) * (i / options.AxesInterval);
    tick_radius = max_radius * (i / options.AxesInterval);
    text(tick_radius * cos(thetas(1)) + 0.05, tick_radius * sin(thetas(1)), ...
         sprintf('%.1f', tick_val), 'FontSize', options.FontSize - 2, 'Color', [0.5 0.5 0.5]);
end

if ~isempty(options.Title)
    title(options.Title, 'FontName', options.FontName, 'FontSize', options.FontSize + 2);
end

if ~isempty(options.Legend)
    legend(options.Legend, 'Location', 'northeastoutside', 'FontName', options.FontName, 'FontSize', options.FontSize);
end

ax = gca;
ax.Color = options.BackgroundColor;
max_extent = max_radius * 1.25;
ylim([-max_extent, max_extent]);
xlim([-max_extent, max_extent]);
hold off;

end

function selected_file = resolve_first_existing_file(candidate_files)
for i = 1:numel(candidate_files)
    if isfile(candidate_files{i})
        selected_file = candidate_files{i};
        return;
    end
end

error('Error: no available input file found. Candidate paths:\n%s', strjoin(candidate_files, '\n'));
end

function f_cal = resolve_calibrated_fishing_vector(BS_base, loaded_bestfit, bestfit_file)
f_cal = BS_base.fish(1:16);

if ~isfield(loaded_bestfit, 'best_fit_index')
    return;
end

best_fit_index = loaded_bestfit.best_fit_index;
if ~isscalar(best_fit_index) || ~isfinite(best_fit_index)
    return;
end

params_candidates = {};
if isfield(loaded_bestfit, 'params_file')
    [bestfit_dir, ~, ~] = fileparts(bestfit_file);
    params_candidates = [params_candidates, ...
        {loaded_bestfit.params_file}, ...
        {fullfile(bestfit_dir, loaded_bestfit.params_file)}, ...
        {fullfile(fileparts(bestfit_dir), loaded_bestfit.params_file)}];
end
params_candidates = [params_candidates, ...
    {fullfile('..', '03_water_quality_optimization', 'Successful_Parameters_parallel5.mat')}, ...
    {fullfile('..', '01_initial_state_main3', 'Successful_Parameters_parallel5.mat')}, ...
    {'Successful_Parameters_parallel5.mat'}, ...
    {'Successful_Parameters.mat'}];

params_candidates = unique(params_candidates, 'stable');

try
    params_file = resolve_first_existing_file(params_candidates);
    param_data = load(params_file);
    if isfield(param_data, 'AllOptimalFish') && size(param_data.AllOptimalFish, 2) >= best_fit_index
        f_cal = param_data.AllOptimalFish(1:16, best_fit_index);
    end
catch
% BS_base.fish
end
end
