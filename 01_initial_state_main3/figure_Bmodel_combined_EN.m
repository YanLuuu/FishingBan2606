clc
clear
close all

% Data source switch
% Set use_parallel_results = true to read the outputs from main3_parallel5.m
% Set use_parallel_results = false to read the outputs from main3.m

use_parallel_results = true;

if use_parallel_results
    allbout_file = 'AllBout_parallel5.mat';
    params_file = 'Successful_Parameters_parallel5.mat';
    output_png_en = 'Observed_vs_Modelled_Biomass_Combined_EN_parallel5.png';
    bestfit_mat = 'BestFitParams_parallel5.mat';
else
    allbout_file = 'AllBout.mat';
    params_file = 'Successful_Parameters.mat';
    output_png_en = 'Observed_vs_Modelled_Biomass_Combined_EN.png';
    bestfit_mat = 'BestFitParams.mat';
end

fprintf('Loading model output and parameter data...\n');
try
    load(allbout_file);
    load(params_file);
catch
    error(['Please make sure the selected result files are in the current working directory.\n' ...
           'Expected files: ', allbout_file, ' and ', params_file, '.']);
end

% Observed biomass used as calibration target
B_observed = xlsread('biomass_weight_fishing_mortality.xlsx', 'E2:E23');
B_observed([1,3,5,7,9,11,13,15]) = B_observed([1,3,5,7,9,11,13,15]) / 2;
B_observed([2,4,6,8,10,12,14,16]) = B_observed([2,4,6,8,10,12,14,16]) / 2;
B_observed(20) = 20;
B_observed(21) = 12;

% Biomass at day 365
B_predicted_all_sims = squeeze(AllBout(:, :, 365));
[num_simulations, num_species] = size(B_predicted_all_sims);

expected_species = 21;
if num_species ~= expected_species
    warning('The number of functional groups in model output (%d) does not match expected (%d).', ...
        num_species, expected_species);
end

species_names_en = {
    'G1: Juvenile top piscivores (JTP)', ...
    'G2: Adult top piscivores (ATP)', ...
    'G3: Juvenile pelagic mesopredators (JPM)', ...
    'G4: Adult pelagic mesopredators (APM)', ...
    'G5: Juvenile benthic mesopredators (JBM)', ...
    'G6: Adult benthic mesopredators (ABM)', ...
    'G7: Juvenile filter-feeding fish (JFF)', ...
    'G8: Adult filter-feeding fish (AFF)', ...
    'G9: Juvenile herbivorous fish (JHF)', ...
    'G10: Adult herbivorous fish (AHF)', ...
    'G11: Juvenile pelagic omnivorous fish (JUO)', ...
    'G12: Adult pelagic omnivorous fish (AUO)', ...
    'G13: Juvenile benthic omnivorous fish (JBO)', ...
    'G14: Adult benthic omnivorous fish (ABO)', ...
    'G15: Juvenile detritivorous fish (JDF)', ...
    'G16: Adult detritivorous fish (ADF)', ...
    'G17: Benthic invertebrates (BI)', ...
    'G18: Zooplankton (ZP)', ...
    'G19: Phytoplankton (PP)', ...
    'G20: Submerged macrophytes (SM)', ...
    'G21: Detritus (DE)'};

colors = hsv(num_species);

% Best-fit simulation determined from SSLE
ssle_scores = zeros(num_simulations, 1);
epsilon = 1e-6;
for i = 1:num_simulations
    b_pred_i = B_predicted_all_sims(i, :);
    log_errors_sq = (log10(b_pred_i + epsilon) - log10(B_observed' + epsilon)).^2;
    ssle_scores(i) = sum(log_errors_sq);
end
[min_ssle, best_fit_index] = min(ssle_scores);
B_predicted_best = B_predicted_all_sims(best_fit_index, :);

save(bestfit_mat, 'best_fit_index', 'min_ssle');

fprintf('--> Best-fit simulation: %d\n', best_fit_index);

output_specs = {'EN', species_names_en, output_png_en};

for lang_idx = 1:size(output_specs, 1)
    language = output_specs{lang_idx, 1};
    species_names = output_specs{lang_idx, 2};
    output_png = output_specs{lang_idx, 3};

    fig = figure('Color', 'w', 'Position', [80, 80, 1000, 380]);
    tlo = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

    ax1 = nexttile(tlo, 1);
    hold(ax1, 'on');
    plot_reference_lines(ax1);

    for i = 1:num_species
        predicted_vals = B_predicted_all_sims(:, i);
        observed_val = B_observed(i);
        observed_vals = repmat(observed_val, num_simulations, 1);

        loglog(ax1, observed_vals, predicted_vals, 'o', ...
            'MarkerSize', 6.5, ...
            'MarkerFaceColor', colors(i, :), ...
            'MarkerEdgeColor', 'k', ...
            'LineWidth', 0.45);
    end

    format_axes(ax1, language, '');

    B_predicted_flat = B_predicted_all_sims(:);
    B_observed_replicated = repmat(B_observed(1:num_species)', num_simulations, 1);
    B_observed_flat = B_observed_replicated(:);
    [r_all, p_all] = corr(log10(B_observed_flat), log10(B_predicted_flat));
    R2_all = r_all^2;
    add_stats_box(ax1, sprintf('R^2 = %.3f', R2_all), p_all);
    box on;

    ax2 = nexttile(tlo, 2);
    hold(ax2, 'on');
    plot_reference_lines(ax2);

    for i = 1:num_species
        predicted_vals = B_predicted_all_sims(:, i);
        observed_val = B_observed(i);
        observed_vals = repmat(observed_val, num_simulations, 1);

        loglog(ax2, observed_vals, predicted_vals, 'o', ...
            'MarkerSize', 5, ...
            'MarkerFaceColor', [0.82 0.82 0.82], ...
            'MarkerEdgeColor', [0.64 0.64 0.64]);
    end

    legend_handles = gobjects(num_species, 1);
    for i = 1:num_species
        h = loglog(ax2, B_observed(i), B_predicted_best(i), 'o', ...
            'MarkerSize', 9.5, ...
            'MarkerFaceColor', colors(i, :), ...
            'MarkerEdgeColor', 'k', ...
            'LineWidth', 1.2);
        legend_handles(i) = h;
    end

    format_axes(ax2, language, '');

    [r_best, p_best] = corr(log10(B_observed(1:num_species)), log10(B_predicted_best(:)));
    R2_best = r_best^2;
    add_stats_box(ax2, sprintf('Best-fit R^2 = %.3f', R2_best), p_best);
    box on;

    lgd = legend(ax2, legend_handles, species_names, ...
        'Location', 'eastoutside', 'FontSize', 12, 'Box', 'off');
    lgd.Layout.Tile = 'east';

    fprintf('Saving %s combined figure...\n', language);
    print(fig, output_png, '-dpng', '-r300');
    close(fig);
end

fprintf('Done!\n');


function plot_reference_lines(ax)
    loglog(ax, [1e-3 1e3], [1e-3 1e3], '-', 'LineWidth', 2.3, 'Color', [0.3 0.3 0.3]);
    loglog(ax, [1e-3 1e3], [1e-3 * 1.5, 1e3 * 1.5], '--', 'LineWidth', 1.3, 'Color', [0.6 0.6 0.6]);
    loglog(ax, [1e-3 1e3], [1e-3 * 0.67, 1e3 * 0.67], '--', 'LineWidth', 1.3, 'Color', [0.6 0.6 0.6]);
end

function format_axes(ax, ~, panel_title)
    xlabel_text = 'Observed Biomass (g ww m^{-2})';
    ylabel_text = 'Modelled Biomass (g ww m^{-2})';
    font_name = 'Arial';

    xlabel(ax, xlabel_text, 'FontSize', 14, 'FontName', font_name);
    ylabel(ax, ylabel_text, 'FontSize', 14, 'FontName', font_name);
    axis(ax, [1e-3 1e3 1e-3 1e3]);
    set(ax, 'XScale', 'log', 'YScale', 'log');
    set(ax, 'XTick', [1e-3, 1e-2, 1e-1, 1e0, 1e1, 1e2, 1e3]);
    set(ax, 'YTick', [1e-3, 1e-2, 1e-1, 1e0, 1e1, 1e2, 1e3]);
    grid(ax, 'on');
    ax.GridColor = [0.90 0.90 0.90];
    ax.GridAlpha = 0.55;
    ax.MinorGridColor = [0.96 0.96 0.96];
    ax.MinorGridAlpha = 0.35;
    set(ax, 'FontSize', 13, 'FontName', font_name, 'LineWidth', 1.1);
    if ~isempty(panel_title)
        title(ax, panel_title, 'FontSize', 15, 'FontWeight', 'normal');
    end
end

function add_stats_box(ax, r2_text, p_value)
    if p_value < 0.001
        p_text = 'p < 0.001';
    else
        p_text = sprintf('p = %.3f', p_value);
    end

    box_text = {r2_text, p_text};

    text(ax, 10^-2.55, 10^2.45, box_text, ...
        'FontSize', 11, ...
        'FontWeight', 'normal', ...
        'BackgroundColor', 'w', ...
        'EdgeColor', 'k', ...
        'Margin', 5);
end
