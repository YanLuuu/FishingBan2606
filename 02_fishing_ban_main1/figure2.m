clc
clear
close all

% recalculate_recovery_time_by_min_valid_reference.m
% Recalculate recovery time using the functional group with the minimum
% number of valid runs as the reference sample. The script writes English
% CSV summaries and an English Figure 2 panel.

%% 1. Configuration
use_parallel_results = true;
use_abbreviated_labels = true;
equilibrium_search_start_day = 366;
windowSize = 5;
threshold = 1e-4;
idxconF = 1:21;

if use_parallel_results
    allbout_file = 'AllBout_parallel5.mat';
    ttl_file = 'dataTTL_parallel5.mat';
    output_suffix = '_parallel5';
else
    allbout_file = 'AllBout.mat';
    ttl_file = 'dataTTL.mat';
    output_suffix = '';
end

if ~isfile(allbout_file) || ~isfile(ttl_file)
    error('Missing `%s` or `%s`. Run the formal fishing-ban simulation first.', allbout_file, ttl_file);
end

abbr_labels = {'JTP','ATP','JPM','APM', ...
    'JBM','ABM','JFF','AFF', ...
    'JHF','AHF','JPO','APO', ...
    'JBO','ABO','JDF','ADF', ...
    'BI','ZP','PP','SM','DE'};

full_labels = {'JTP (Juvenile top piscivores)', 'ATP (Adult top piscivores)', ...
    'JPM (Juvenile pelagic mesopredators)', 'APM (Adult pelagic mesopredators)', ...
    'JBM (Juvenile benthic mesopredators)', 'ABM (Adult benthic mesopredators)', ...
    'JFF (Juvenile filter-feeding fish)', 'AFF (Adult filter-feeding fish)', ...
    'JHF (Juvenile herbivorous fish)', 'AHF (Adult herbivorous fish)', ...
    'JPO (Juvenile pelagic omnivorous fish)', 'APO (Adult pelagic omnivorous fish)', ...
    'JBO (Juvenile benthic omnivorous fish)', 'ABO (Adult benthic omnivorous fish)', ...
    'JDF (Juvenile detritivorous fish)', 'ADF (Adult detritivorous fish)', ...
    'BI (Benthic invertebrates)', 'ZP (Zooplankton)', ...
    'PP (Phytoplankton)', 'SM (Submerged macrophytes)', 'DE (Detritus)'};

%% 2. Load simulation outputs
S = load(allbout_file);
S2 = load(ttl_file);
AllBout = S.AllBout;
TTL = S2.TTL;
W_raw = readmatrix('biomass_weight_fishing_mortality.xlsx', 'Range', 'F2:F19');

balance = NaN(size(AllBout, 1), size(AllBout, 2));
search_start_idx = max(1, equilibrium_search_start_day);

for i = 1:size(AllBout, 1)
    currentBout = squeeze(AllBout(i, :, :))';
    currentBoutSafe = max(currentBout, 1e-12);
    currentratio = diff(currentBoutSafe) ./ currentBoutSafe(1:end-1, :);

    if size(currentratio, 1) < search_start_idx
        continue;
    end

    for L = 1:size(currentratio, 2)
        ratios = currentratio(search_start_idx:end, L);
        found = false;
        for idx = 1:(length(ratios) - windowSize + 1)
            if all(abs(ratios(idx:idx + windowSize - 1)) < threshold)
                stable_idx = idx + search_start_idx - 1;
                balance(i, L) = stable_idx - search_start_idx;
                found = true;
                break;
            end
        end
        if ~found
            balance(i, L) = NaN;
        end
    end
end

balanceout = squeeze(balance);
target_balance = balanceout(:, idxconF);

%% 3. Select the reference run set
n_valid_all = sum(~isnan(target_balance), 1);
min_valid = min(n_valid_all);
min_valid_group_idx = find(n_valid_all == min_valid);
reference_group_col = min_valid_group_idx(1);
reference_runs = find(~isnan(target_balance(:, reference_group_col)));

if isempty(reference_runs)
    error('Reference functional group `%s` has no valid simulations.', ...
        abbr_labels{reference_group_col});
end

reference_balance = target_balance(reference_runs, :);

%% 4. Recalculate recovery-time summaries
n_valid_in_reference_runs = sum(~isnan(reference_balance), 1);
recovery_mean_reference_runs = mean(reference_balance, 1, 'omitnan');
recovery_std_reference_runs = std(reference_balance, 0, 1, 'omitnan');
valid_rate_in_reference_runs = n_valid_in_reference_runs ./ numel(reference_runs);

summary = table(abbr_labels(:), full_labels(:), ...
    n_valid_all(:), n_valid_in_reference_runs(:), ...
    repmat(numel(reference_runs), numel(idxconF), 1), valid_rate_in_reference_runs(:), ...
    recovery_mean_reference_runs(:), recovery_std_reference_runs(:), ...
    'VariableNames', {'Abbreviation', 'FullLabel', ...
    'ValidRuns_AllSimulations', 'ValidRuns_InReferenceRuns', ...
    'ReferenceRunCount', 'ValidRate_InReferenceRuns', ...
    'RecoveryTimeMean_ReferenceRuns_day', 'RecoveryTimeStd_ReferenceRuns_day'});

reference_info = table( ...
    abbr_labels(reference_group_col)', full_labels(reference_group_col)', ...
    min_valid, numel(reference_runs), ...
    {strjoin(abbr_labels(min_valid_group_idx), ';')}, ...
    'VariableNames', {'ReferenceAbbreviation', 'ReferenceFullLabel', ...
    'MinValidRuns_AllSimulations', ...
    'ReferenceRunCount', 'AllTiedMinValidGroups'});

run_table = table(reference_runs, 'VariableNames', {'ReferenceRunIndex'});

summary_file = ['RecoveryTime_MinValidReference_Summary', output_suffix, '.csv'];
reference_file = ['RecoveryTime_MinValidReference_Info', output_suffix, '.csv'];
run_file = ['RecoveryTime_MinValidReference_RunIndices', output_suffix, '.csv'];
matrix_file = ['RecoveryTime_MinValidReference_Matrix', output_suffix, '.csv'];

writetable(summary, summary_file);
writetable(reference_info, reference_file);
writetable(run_table, run_file);
writematrix(reference_balance, matrix_file);

disp('Reference group selected from the functional group(s) with the minimum valid simulations:');
disp(reference_info);
disp('Recovery time summary recalculated using the reference group run indices:');
disp(summary);
disp(['Summary saved: ', summary_file]);
disp(['Reference info saved: ', reference_file]);
disp(['Reference run indices saved: ', run_file]);
disp(['Reference recovery-time matrix saved: ', matrix_file]);

%% 5. Figure2
if use_abbreviated_labels
    yticklabels_custom = abbr_labels;
    fig_width = 1150;
    pos1 = [0.16, 0.13, 0.34, 0.82];
    pos2 = [0.57, 0.58, 0.20, 0.35];
    pos3 = [0.57, 0.13, 0.20, 0.30];
    colorbar_x = 0.79;
    output_name = ['Figure2_MinValidReference_EN_Abbr', output_suffix];
else
    yticklabels_custom = full_labels;
    fig_width = 1400;
    pos1 = [0.18, 0.13, 0.32, 0.82];
    pos2 = [0.56, 0.58, 0.18, 0.35];
    pos3 = [0.56, 0.13, 0.18, 0.30];
    colorbar_x = 0.80;
    output_name = ['Figure2_MinValidReference_EN_Full', output_suffix];
end

Mean_TTL_reference_runs = mean(TTL(reference_runs, idxconF), 1, 'omitnan');
Mean_TTL_reference_runs(19:21) = 1;

[RecoveryTime_Sorted, sort_idx] = sort(recovery_mean_reference_runs, 'descend');
RecoveryTime_Std_Sorted = recovery_std_reference_runs(sort_idx);
yticklabels_sorted = yticklabels_custom(sort_idx);

RecoveryTime_Mean_16 = recovery_mean_reference_runs(1:16);
trophic_levels_16 = Mean_TTL_reference_runs(1:16)';
W_16 = W_raw(1:16);
W_16([1,3,5,7,9,11,13,15]) = W_16([1,3,5,7,9,11,13,15]) * 0.5;
W_16([2,4,6,8,10,12,14,16]) = W_16([2,4,6,8,10,12,14,16]) * 1.5;

idx_juv = 1:2:16;
idx_adu = 2:2:16;

RecoveryTime_Mean_Juv = RecoveryTime_Mean_16(idx_juv);
trophic_levels_Juv = trophic_levels_16(idx_juv);
W_Juv = W_16(idx_juv);

RecoveryTime_Mean_Adu = RecoveryTime_Mean_16(idx_adu);
trophic_levels_Adu = trophic_levels_16(idx_adu);
W_Adu = W_16(idx_adu);

figure('Position', [100, 80, fig_width, 650], 'Color', 'w');

axis_label_font_size = 16;
tick_font_size = 14;
panel_label_font_size = 18;
title_font_size = 16;

n_bars = length(idxconF);
color_high = [0.12, 0.47, 0.71];
color_low = [0.69, 0.93, 0.93];

gradient_colors = zeros(n_bars, 3);
finite_recovery_time = RecoveryTime_Sorted(~isnan(RecoveryTime_Sorted));
if isempty(finite_recovery_time)
    max_val = 1;
    min_val = 0;
else
    max_val = max(finite_recovery_time);
    min_val = min(finite_recovery_time);
end
for i = 1:n_bars
    if isnan(RecoveryTime_Sorted(i))
        gradient_colors(i, :) = [0.8, 0.8, 0.8];
    elseif max_val > min_val
        t = (RecoveryTime_Sorted(i) - min_val) / (max_val - min_val);
        gradient_colors(i, :) = color_low * (1 - t) + color_high * t;
    else
        gradient_colors(i, :) = color_low * 0.5 + color_high * 0.5;
    end
end

ax1 = subplot('Position', pos1);
hold(ax1, 'on');
box(ax1, 'on');

y_positions = 1:n_bars;
RecoveryTime_Plot = flip(RecoveryTime_Sorted);
RecoveryTime_Std_Plot = flip(RecoveryTime_Std_Sorted);
gradient_colors_plot = flipud(gradient_colors);
yticklabels_plot = flip(yticklabels_sorted);

for i = 1:n_bars
    bar_value = RecoveryTime_Plot(i);
    if isnan(bar_value)
        bar_value = 0;
    end
    barh(ax1, y_positions(i), bar_value, 0.7, ...
        'FaceColor', gradient_colors_plot(i, :), ...
        'EdgeColor', 'none', ...
        'FaceAlpha', 0.92);
end

errorbar(ax1, RecoveryTime_Plot, y_positions, ...
    RecoveryTime_Std_Plot, 'horizontal', ...
    'Color', [0.3 0.3 0.3], ...
    'LineWidth', 0.8, ...
    'LineStyle', 'none', ...
    'CapSize', 3);

hold(ax1, 'off');

xlabel(ax1, 'Recovery time after the fishing ban (days)', 'FontSize', axis_label_font_size);
xmax_values = RecoveryTime_Sorted + RecoveryTime_Std_Sorted;
xmax_values = xmax_values(~isnan(xmax_values));
if isempty(xmax_values)
    xmax = 1;
else
    xmax = max(xmax_values);
end
if xmax <= 0
    xmax = 1;
end
xlim(ax1, [0, xmax * 1.12]);
ylim(ax1, [0.3, n_bars + 0.7]);
set(ax1, 'YTick', y_positions, 'YTickLabel', yticklabels_plot, 'FontSize', tick_font_size);
set(ax1, 'TickDir', 'in', 'LineWidth', 1.2);
text(ax1, -0.12, 1.01, '(a)', 'Units', 'normalized', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', ...
    'FontSize', panel_label_font_size, 'FontWeight', 'normal', 'Clipping', 'off');

ax2 = subplot('Position', pos2);
plot_scatter_style_v2(ax2, trophic_levels_Juv, W_Juv, RecoveryTime_Mean_Juv);
title('Juvenile', 'FontSize', title_font_size, 'FontWeight', 'normal');
ylabel(ax2, 'Weight (g)', 'FontSize', axis_label_font_size);
xlabel(ax2, 'Trophic Level', 'FontSize', axis_label_font_size, 'FontWeight', 'normal');
text(ax2, -0.12, 1.01, '(b)', 'Units', 'normalized', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', ...
    'FontSize', panel_label_font_size, 'FontWeight', 'normal', 'Clipping', 'off');

ax3 = subplot('Position', pos3);
plot_scatter_style_v2(ax3, trophic_levels_Adu, W_Adu, RecoveryTime_Mean_Adu);
title('Adult', 'FontSize', title_font_size, 'FontWeight', 'normal');
ylabel(ax3, 'Weight (g)', 'FontSize', axis_label_font_size);
xlabel(ax3, 'Trophic Level', 'FontSize', axis_label_font_size, 'FontWeight', 'normal');
text(ax3, -0.12, 1.01, '(c)', 'Units', 'normalized', ...
    'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', ...
    'FontSize', panel_label_font_size, 'FontWeight', 'normal', 'Clipping', 'off');
set([ax1, ax2, ax3], 'FontSize', tick_font_size, 'TickDir', 'in');

caxis(ax2, [0, 3000]);
caxis(ax3, [0, 3000]);
colormap(ax2, parula);
colormap(ax3, parula);

cb = colorbar(ax3);
cb.Position = [colorbar_x, 0.13, 0.015, 0.80];
cb.Label.String = 'Recovery Time (day)';
cb.Label.FontSize = 18;
cb.FontSize = 14;
cb.LineWidth = 1;
cb.TickDirection = 'in';

set(findall(gcf, '-property', 'FontWeight'), 'FontWeight', 'normal');
print(gcf, output_name, '-dpng', '-r300');
disp(['Figure saved: ', output_name, '.png']);

function plot_scatter_style_v2(ax, trophic_levels, W, RecoveryTime)
    hold(ax, 'on');
    box(ax, 'on');


    colormap(ax, parula);
    scatter(ax, trophic_levels, W, 100, RecoveryTime, 'filled');

    x_start = 2.38;
    y_start = 50;
    x_end = 2.8;
    y_end = 400;
    arrow_val_start = 600;
    arrow_val_end = 1300;
    arrow_head_len = 0.11;
    arrow_head_width = 0.075;
    n_segments = 100;
    cmap = colormap(ax);
    c_limits = caxis(ax);
    n_colors = size(cmap, 1);

    arrow_vec = [x_end - x_start, log10(y_end) - log10(y_start)];
    arrow_vec = arrow_vec / norm(arrow_vec);
    arrow_perp = [-arrow_vec(2), arrow_vec(1)];
    x_base = x_end - arrow_head_len * arrow_vec(1);
    y_base_log = log10(y_end) - arrow_head_len * arrow_vec(2);

    x_pts = linspace(x_start, x_base, n_segments + 1);
    y_pts = 10 .^ linspace(log10(y_start), y_base_log, n_segments + 1);
    color_vals = linspace(arrow_val_start, arrow_val_end, n_segments);

    for i = 1:n_segments
        color_idx = round(1 + (n_colors - 1) * ...
            (color_vals(i) - c_limits(1)) / (c_limits(2) - c_limits(1)));
        color_idx = max(1, min(n_colors, color_idx));
        plot(ax, x_pts(i:i + 1), y_pts(i:i + 1), ...
            'LineWidth', 3.4, 'Color', cmap(color_idx, :));
    end

    color_idx_head = round(1 + (n_colors - 1) * ...
        (arrow_val_end - c_limits(1)) / (c_limits(2) - c_limits(1)));
    head_color = cmap(max(1, min(n_colors, color_idx_head)), :);
    head_x = [x_end, ...
        x_base + 0.5 * arrow_head_width * arrow_perp(1), ...
        x_base - 0.5 * arrow_head_width * arrow_perp(1)];
    head_y_log = [log10(y_end), ...
        y_base_log + 0.5 * arrow_head_width * arrow_perp(2), ...
        y_base_log - 0.5 * arrow_head_width * arrow_perp(2)];
    patch(ax, head_x, 10 .^ head_y_log, head_color, 'EdgeColor', 'none');

    set(ax, 'YScale', 'log');
    xlim(ax, [1.7, 3.8]);
    ylim(ax, [8, 2000]);
    xlabel(ax, 'Trophic Level', 'FontSize', 14);
    set(ax, 'FontSize', 12, 'LineWidth', 1);
    set(ax, 'XTick', 1.8:0.4:3.6);
    set(ax, 'YTick', [10, 100, 1000], 'YTickLabel', {'10^1', '10^2', '10^3'});
    set(ax, 'TickDir', 'in');
end
