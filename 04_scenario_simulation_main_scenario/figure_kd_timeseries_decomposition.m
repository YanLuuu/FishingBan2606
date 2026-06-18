function figure_kd_timeseries_decomposition()
% figure_kd_timeseries_decomposition
% Generate stacked time-series Kd decomposition figures.

clc;
close all;

use_parallel_results = true;

output_dir = 'Mechanism_Chain_Analysis';
if ~exist(output_dir, 'dir')
    mkdir(output_dir);
end

scenario_result_file = resolve_first_existing_file({ ...
    fullfile('Scenario_Comparison_Figures_Final_Polished', 'All_Scenario_Results.mat'), ...
    fullfile('..', 'Scenario_Comparison_Figures_Final_Polished', 'All_Scenario_Results.mat')});
data = load(scenario_result_file);
results = data.results;
BS_base = data.BS_base;
scenarios = data.scenarios;
if use_parallel_results
    allbout_file = resolve_first_existing_file({ ...
        fullfile('..', '02_fishing_ban_main1', 'AllBout_parallel5.mat'), ...
        fullfile('..', '01_initial_state_main3', 'AllBout_parallel5.mat'), ...
        'AllBout_parallel5.mat', ...
        'AllBout.mat'});
    databs_file = resolve_first_existing_file({ ...
        fullfile('..', '02_fishing_ban_main1', 'dataBS_parallel5.mat'), ...
        fullfile('..', '01_initial_state_main3', 'dataBS_parallel5.mat'), ...
        'dataBS_parallel5.mat', ...
        'dataBS.mat'});
else
    allbout_file = resolve_first_existing_file({'AllBout.mat', fullfile('..', 'AllBout.mat')});
    databs_file = resolve_first_existing_file({'dataBS.mat', fullfile('..', 'dataBS.mat')});
end
ensemble_data = load(allbout_file);
ensemble_bs = load(databs_file);

time_series = results.Tout(:)';
num_scenarios = numel(results.Bout);
time_max_plot = min(4000, max(time_series));
plot_mask = time_series <= time_max_plot;
time_plot = time_series(plot_mask);

AllBout = ensemble_data.AllBout;
BS_figure1 = ensemble_bs.BS;
ensemble_time = 0:(size(AllBout, 3) - 1);
ensemble_mask = ensemble_time <= time_max_plot;
ensemble_time_plot = ensemble_time(ensemble_mask);

stage1_end = BS_base.fishing_periods.stage1_end;
stage2_end = BS_base.fishing_periods.stage2_end;
stage3_end = BS_base.fishing_periods.stage3_end;

FontSize_axis = 13;
FontSize_label = 14;
FontSize_title = 14;
FontSize_legend = 10;
FontName = 'Arial';

component_colors = struct();
component_colors.kw = [0.62, 0.80, 0.93];
component_colors.phyto = [0.24, 0.43, 0.64];
component_colors.detritus = [0.92, 0.56, 0.19];
component_colors.benth = [0.96, 0.79, 0.39];
component_colors.sub = [0.61, 0.84, 0.60];
component_colors.total = [0.18, 0.18, 0.18];

benth_colors = [
    0.86, 0.35, 0.22;
    0.95, 0.64, 0.28;
    0.34, 0.60, 0.80;
    0.12, 0.36, 0.62
];

benth_labels = {'G13 JBO', 'G14 ABO', 'G15 JDF', 'G16 ADF'};
benth_idx = [13, 14, 15, 16];

set(0, 'defaultfigurecolor', 'w');

kd_data = cell(1, num_scenarios);
for i = 1:num_scenarios
    kd_data{i} = compute_kd_components(results.Bout{i}, BS_base, benth_idx);
end

figure1_consistent = compute_ensemble_mean_kd_components(AllBout, BS_figure1, benth_idx);

%% Figure 0: figure1-consistent stacked time-series decomposition
fig0 = figure('Position', [80, 80, 1150, 720], 'Color', 'w');
ax0 = gca;
plot_stacked_kd_mean_timeseries(ax0, ensemble_time_plot, figure1_consistent, ensemble_mask, component_colors);
xline(ax0, 365, '--', 'Color', [0.55, 0.55, 0.55], 'LineWidth', 1.0);
xlabel('Time (day)', 'FontSize', FontSize_label, 'FontName', FontName);
ylabel('Light attenuation coefficient K_d (m^{-1})', 'FontSize', FontSize_label, 'FontName', FontName);
title('Figure1-consistent stacked decomposition of K_d (same data source as figure1R1)', ...
    'FontSize', FontSize_title, 'FontName', FontName, 'FontWeight', 'bold');
legend({'Background attenuation', 'Phytoplankton', 'Detritus', 'Benthic disturbance', ...
    'Submerged macrophytes', 'Mean K_d'}, ...
    'Location', 'northwest', 'FontSize', FontSize_legend, 'FontName', FontName, ...
    'NumColumns', 2, 'Box', 'on');
set(ax0, 'FontSize', FontSize_axis, 'FontName', FontName, 'XTick', 0:400:time_max_plot);
xlim(ax0, [0, time_max_plot]);
print(fig0, fullfile(output_dir, 'Fig_Kd_Components_Figure1Consistent_Stacked.png'), '-dpng', '-r300');
close(fig0);

%% Figure 1: S0 stacked time-series decomposition of five Kd components
fig1 = figure('Position', [80, 80, 1150, 720], 'Color', 'w');
ax1 = gca;
plot_stacked_kd_timeseries(ax1, time_plot, kd_data{1}, plot_mask, component_colors);
add_stage_lines(ax1, stage1_end, stage2_end, stage3_end);
xlabel('Time (day)', 'FontSize', FontSize_label, 'FontName', FontName);
ylabel('Light attenuation coefficient K_d (m^{-1})', 'FontSize', FontSize_label, 'FontName', FontName);
title('S0: stacked time-series decomposition of K_d', ...
    'FontSize', FontSize_title, 'FontName', FontName, 'FontWeight', 'bold');
legend({'Background attenuation', 'Phytoplankton', 'Detritus', 'Benthic disturbance', ...
    'Submerged macrophytes', 'Total K_d'}, ...
    'Location', 'northwest', 'FontSize', FontSize_legend, 'FontName', FontName, ...
    'NumColumns', 2, 'Box', 'on');
set(ax1, 'FontSize', FontSize_axis, 'FontName', FontName, 'XTick', 0:400:time_max_plot);
xlim(ax1, [0, time_max_plot]);
print(fig1, fullfile(output_dir, 'Fig_Kd_Components_S0_StackedTimeseries.png'), '-dpng', '-r300');
close(fig1);

%% Figure 2: six-scenario stacked time-series decomposition of five Kd components
fig2 = figure('Position', [60, 60, 1420, 920], 'Color', 'w');
for i = 1:num_scenarios
    ax = subplot(2, 3, i);
    plot_stacked_kd_timeseries(ax, time_plot, kd_data{i}, plot_mask, component_colors);
    add_stage_lines(ax, stage1_end, stage2_end, stage3_end);
    title(strrep(scenarios(i).title_name, '_', '\_'), ...
        'FontSize', 12, 'FontName', FontName, 'FontWeight', 'bold');
    set(ax, 'FontSize', 10, 'FontName', FontName, 'XTick', 0:800:time_max_plot);
    xlim(ax, [0, time_max_plot]);
    if i > 3
        xlabel(ax, 'Time (day)', 'FontSize', 11, 'FontName', FontName);
    end
    if mod(i - 1, 3) == 0
        ylabel(ax, 'K_d contribution (m^{-1})', 'FontSize', 11, 'FontName', FontName);
    end
end
legend({'Background attenuation', 'Phytoplankton', 'Detritus', 'Benthic disturbance', ...
    'Submerged macrophytes', 'Total K_d'}, ...
    'Position', [0.78, 0.40, 0.18, 0.18], 'FontSize', FontSize_legend, 'FontName', FontName, ...
    'NumColumns', 1, 'Box', 'on');
sgtitle('Stacked time-series decomposition of K_d across six scenarios', ...
    'FontSize', 15, 'FontName', FontName, 'FontWeight', 'bold');
print(fig2, fullfile(output_dir, 'Fig_Kd_Components_6Scenarios_StackedCombined.png'), '-dpng', '-r300');
close(fig2);

%% Figure 3: S0 stacked time-series decomposition of benthic disturbance detail
fig3 = figure('Position', [100, 100, 1150, 720], 'Color', 'w');
ax3 = gca;
plot_stacked_benthic_timeseries(ax3, time_plot, kd_data{1}, plot_mask, benth_colors, component_colors);
add_stage_lines(ax3, stage1_end, stage2_end, stage3_end);
xlabel('Time (day)', 'FontSize', FontSize_label, 'FontName', FontName);
ylabel('Contribution to K_d (m^{-1})', 'FontSize', FontSize_label, 'FontName', FontName);
title('S0: stacked time-series decomposition of benthic disturbance', ...
    'FontSize', FontSize_title, 'FontName', FontName, 'FontWeight', 'bold');
legend([benth_labels, {'Total benthic disturbance', 'Total K_d'}], ...
    'Location', 'northwest', 'FontSize', FontSize_legend, 'FontName', FontName, ...
    'NumColumns', 2, 'Box', 'on');
set(ax3, 'FontSize', FontSize_axis, 'FontName', FontName, 'XTick', 0:400:time_max_plot);
xlim(ax3, [0, time_max_plot]);
print(fig3, fullfile(output_dir, 'Fig_Kd_BenthicDetail_S0_StackedTimeseries.png'), '-dpng', '-r300');
close(fig3);

%% Figure 4: six-scenario stacked time-series decomposition of benthic detail
fig4 = figure('Position', [60, 60, 1420, 920], 'Color', 'w');
for i = 1:num_scenarios
    ax = subplot(2, 3, i);
    plot_stacked_benthic_timeseries(ax, time_plot, kd_data{i}, plot_mask, benth_colors, component_colors);
    add_stage_lines(ax, stage1_end, stage2_end, stage3_end);
    title(strrep(scenarios(i).title_name, '_', '\_'), ...
        'FontSize', 12, 'FontName', FontName, 'FontWeight', 'bold');
    set(ax, 'FontSize', 10, 'FontName', FontName, 'XTick', 0:800:time_max_plot);
    xlim(ax, [0, time_max_plot]);
    if i > 3
        xlabel(ax, 'Time (day)', 'FontSize', 11, 'FontName', FontName);
    end
    if mod(i - 1, 3) == 0
        ylabel(ax, 'K_d contribution (m^{-1})', 'FontSize', 11, 'FontName', FontName);
    end
end
legend([benth_labels, {'Total benthic disturbance', 'Total K_d'}], ...
    'Position', [0.79, 0.40, 0.17, 0.18], 'FontSize', FontSize_legend, 'FontName', FontName, ...
    'NumColumns', 1, 'Box', 'on');
sgtitle('Stacked time-series decomposition of benthic disturbance across six scenarios', ...
    'FontSize', 15, 'FontName', FontName, 'FontWeight', 'bold');
print(fig4, fullfile(output_dir, 'Fig_Kd_BenthicDetail_6Scenarios_StackedCombined.png'), '-dpng', '-r300');
close(fig4);

fprintf('Saved stacked Kd component figures to %s\n', output_dir);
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

function out = compute_kd_components(Bout, BS_base, benth_idx)
time_steps = size(Bout, 1);

out.kw = BS_base.kw * ones(time_steps, 1);
out.phyto = BS_base.kc_pro(1) * Bout(:, BS_base.idxpro(1));
out.detritus = BS_base.ke * Bout(:, BS_base.idxdet);
out.sub = BS_base.kc_pro(2) * Bout(:, BS_base.idxpro(2));
out.benth_detail = BS_base.ks * Bout(:, benth_idx);
out.benth_total = sum(out.benth_detail, 2);
out.kd_total = out.kw + out.phyto + out.detritus + out.benth_total + out.sub;
end

function plot_stacked_kd_timeseries(ax, time_plot, kd_struct, plot_mask, component_colors)
hold(ax, 'on');

kw = kd_struct.kw(plot_mask)';
phyto = kd_struct.phyto(plot_mask)';
detritus = kd_struct.detritus(plot_mask)';
benth = kd_struct.benth_total(plot_mask)';
sub = kd_struct.sub(plot_mask)';
kd_total = kd_struct.kd_total(plot_mask)';

h_pos = area(ax, time_plot, [kw; phyto; detritus; benth]', 'LineStyle', 'none');
h_pos(1).FaceColor = component_colors.kw;
h_pos(2).FaceColor = component_colors.phyto;
h_pos(3).FaceColor = component_colors.detritus;
h_pos(4).FaceColor = component_colors.benth;
for i = 1:numel(h_pos)
    h_pos(i).FaceAlpha = 0.92;
end

h_neg = area(ax, time_plot, sub, 'LineStyle', 'none');
h_neg.FaceColor = component_colors.sub;
h_neg.FaceAlpha = 0.88;

plot(ax, time_plot, kd_total, 'Color', component_colors.total, 'LineWidth', 2.1);
plot(ax, [time_plot(1), time_plot(end)], [0, 0], '--', 'Color', [0.45, 0.45, 0.45], 'LineWidth', 1.0);
box(ax, 'on');
grid(ax, 'off');
end

function plot_stacked_benthic_timeseries(ax, time_plot, kd_struct, plot_mask, benth_colors, component_colors)
hold(ax, 'on');

benth_detail = kd_struct.benth_detail(plot_mask, :);
benth_total = kd_struct.benth_total(plot_mask)';
kd_total = kd_struct.kd_total(plot_mask)';

h_pos = area(ax, time_plot, benth_detail, 'LineStyle', 'none');
for i = 1:numel(h_pos)
    h_pos(i).FaceColor = benth_colors(i, :);
    h_pos(i).FaceAlpha = 0.92;
end

plot(ax, time_plot, benth_total, 'Color', component_colors.benth, 'LineWidth', 2.1);
plot(ax, time_plot, kd_total, 'Color', component_colors.total, 'LineWidth', 2.1);
plot(ax, [time_plot(1), time_plot(end)], [0, 0], '--', 'Color', [0.45, 0.45, 0.45], 'LineWidth', 1.0);
box(ax, 'on');
grid(ax, 'off');
end

function add_stage_lines(ax, stage1_end, stage2_end, stage3_end)
xline(ax, stage1_end, '--', 'Color', [0.55, 0.55, 0.55], 'LineWidth', 1.0);
xline(ax, stage2_end, ':', 'Color', [0.55, 0.55, 0.55], 'LineWidth', 1.0);
xline(ax, stage3_end, '-.', 'Color', [0.55, 0.55, 0.55], 'LineWidth', 1.0);
end

function out = compute_ensemble_mean_kd_components(AllBout, BS, benth_idx)
num_simulations = size(AllBout, 1);
time_steps = size(AllBout, 3);

all_kw = zeros(num_simulations, time_steps);
all_phyto = zeros(num_simulations, time_steps);
all_detritus = zeros(num_simulations, time_steps);
all_sub = zeros(num_simulations, time_steps);
all_benth = zeros(num_simulations, time_steps);
all_kd = zeros(num_simulations, time_steps);

for i = 1:num_simulations
    B_timeseries = squeeze(AllBout(i, :, :));
    B_phyto = B_timeseries(BS.idxpro(1), :);
    B_sub = B_timeseries(BS.idxpro(2), :);
    B_detritus = B_timeseries(BS.idxdet, :);
    B_benth = sum(B_timeseries(benth_idx, :), 1);

    all_kw(i, :) = BS.kw;
    all_phyto(i, :) = BS.kc_pro(1) * B_phyto;
    all_detritus(i, :) = BS.ke * B_detritus;
    all_sub(i, :) = BS.kc_pro(2) * B_sub;
    all_benth(i, :) = BS.ks * B_benth;
    all_kd(i, :) = all_kw(i, :) + all_phyto(i, :) + all_detritus(i, :) + all_benth(i, :) + all_sub(i, :);
end

out.kw = mean(all_kw, 1)';
out.phyto = mean(all_phyto, 1)';
out.detritus = mean(all_detritus, 1)';
out.sub = mean(all_sub, 1)';
out.benth_total = mean(all_benth, 1)';
out.kd_total = mean(all_kd, 1)';
end

function plot_stacked_kd_mean_timeseries(ax, time_plot, kd_struct, plot_mask, component_colors)
hold(ax, 'on');

kw = kd_struct.kw(plot_mask)';
phyto = kd_struct.phyto(plot_mask)';
detritus = kd_struct.detritus(plot_mask)';
benth = kd_struct.benth_total(plot_mask)';
sub = kd_struct.sub(plot_mask)';
kd_total = kd_struct.kd_total(plot_mask)';

h_pos = area(ax, time_plot, [kw; phyto; detritus; benth]', 'LineStyle', 'none');
h_pos(1).FaceColor = component_colors.kw;
h_pos(2).FaceColor = component_colors.phyto;
h_pos(3).FaceColor = component_colors.detritus;
h_pos(4).FaceColor = component_colors.benth;
for i = 1:numel(h_pos)
    h_pos(i).FaceAlpha = 0.92;
end

h_neg = area(ax, time_plot, sub, 'LineStyle', 'none');
h_neg.FaceColor = component_colors.sub;
h_neg.FaceAlpha = 0.88;

plot(ax, time_plot, kd_total, 'Color', component_colors.total, 'LineWidth', 2.2);
plot(ax, [time_plot(1), time_plot(end)], [0, 0], '--', 'Color', [0.45, 0.45, 0.45], 'LineWidth', 1.0);
box(ax, 'on');
grid(ax, 'off');
end
