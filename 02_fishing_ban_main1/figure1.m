% figure1_structure_function_state_2x3_fishratio.m
% Variant of the 2x3 summary figure:
% Top row : total biomass, fish share of community biomass, juvenile/adult
%           share within fish biomass.
% Bottom  : diversity/evenness, primary production, water transparency.

clc;
clearvars -except render_languages;
close all;

script_dir = fileparts(mfilename('fullpath'));
old_dir = pwd;
cd(script_dir);
cleanup_obj = onCleanup(@() cd(old_dir));

output_suffix = '_parallel5';
load(['tvectorout', output_suffix, '.mat'], 'tvectorout');
load(['AllBout', output_suffix, '.mat'], 'AllBout');
load(['EF_metrics_timeseries', output_suffix, '.mat'], 'EF');
BS = GetBS();

event_day = 365;
max_day = event_day + 365 * 10;
time_days = tvectorout(1, :);
time_rel_year = (time_days - event_day) / 365;
plot_mask = isfinite(time_rel_year) & time_rel_year >= -1 & time_rel_year <= 10;
time_plot = time_rel_year(plot_mask);
event_x = 0;
[~, event_idx] = min(abs(time_days - event_day));

idx_juvenile = BS.idxconJ;
idx_adult = BS.idxconA;
idx_living = BS.idxliving;
idx_producer = BS.idxpro;

total_biomass = squeeze(sum(AllBout(:, idx_living, :), 2));
juvenile_biomass = squeeze(sum(AllBout(:, idx_juvenile, :), 2));
adult_biomass = squeeze(sum(AllBout(:, idx_adult, :), 2));
fish_biomass = juvenile_biomass + adult_biomass;

[total_mean, total_ci95, total_ci50] = mean_ci(total_biomass);
[secchi_mean, secchi_ci95, secchi_ci50] = mean_ci(EF.Secchi);

[fish_comm_time, juvenile_comm_pct, adult_comm_pct] = fish_ratio_windows( ...
    time_days, juvenile_biomass, adult_biomass, total_biomass, 20, event_day, max_day);
[fish_age_time, juvenile_fish_pct, adult_fish_pct] = fish_ratio_windows( ...
    time_days, juvenile_biomass, adult_biomass, fish_biomass, 20, event_day, max_day);
[pp_comp_time, pp_phyto_window, pp_macro_window] = component_windows( ...
    time_days, EF.PP_phyto, EF.PP_macro, 20, event_day, max_day);

[dominance_mean, simpson_evenness_mean, species_evenness_mean] = biodiversity_indices(AllBout, idx_living);
dominance_rel = normalize_to_event(dominance_mean, event_idx);
simpson_evenness_rel = normalize_to_event(simpson_evenness_mean, event_idx);
species_evenness_rel = normalize_to_event(species_evenness_mean, event_idx);

style = struct();
style.FontSize_axis = 14;
style.FontSize_label = 16;
style.FontSize_legend = 14;
style.FontSize_panel = 18;
style.color_mean = [0.12, 0.46, 0.70];
style.color_ci95 = [0.80, 0.90, 1.00];
style.color_ci50 = [0.60, 0.80, 1.00];
style.color_sd_mean = [0.00, 0.50, 0.00];
style.color_sd_ci95 = [0.80, 1.00, 0.80];
style.color_sd_ci50 = [0.60, 0.90, 0.60];
style.color_juvenile = [78, 158, 168] / 255;
style.color_adult = [253, 207, 158] / 255;
style.color_phyto = [77, 187, 213] / 255;
style.color_macro = [126, 159, 69] / 255;
style.color_dom = [0.12, 0.46, 0.70];
style.color_simp = [1.00, 0.49, 0.05];
style.color_even = [0.17, 0.62, 0.17];

if ~exist('render_languages', 'var') || isempty(render_languages)
    render_languages = {'EN'};
end

for i_lang = 1:numel(render_languages)
    render_figure(render_languages{i_lang}, style, output_suffix, time_plot, plot_mask, event_x, ...
        total_mean, total_ci95, total_ci50, ...
        fish_comm_time, juvenile_comm_pct, adult_comm_pct, ...
        fish_age_time, juvenile_fish_pct, adult_fish_pct, ...
        dominance_rel, simpson_evenness_rel, species_evenness_rel, ...
        pp_comp_time, pp_phyto_window, pp_macro_window, ...
        secchi_mean, secchi_ci95, secchi_ci50);
end

fprintf('Saved figures:\n');
fprintf('  Fig_Structure_Function_State_2x3_FishRatio%s.png\n', output_suffix);

function render_figure(language, style, output_suffix, time_plot, plot_mask, event_x, ...
    total_mean, total_ci95, total_ci50, ...
    fish_comm_time, juvenile_comm_pct, adult_comm_pct, ...
    fish_age_time, juvenile_fish_pct, adult_fish_pct, ...
    dominance_rel, simpson_evenness_rel, species_evenness_rel, ...
    pp_comp_time, pp_phyto_window, pp_macro_window, ...
    secchi_mean, secchi_ci95, secchi_ci50)

cfg = language_config(language);
output_name = ['Fig_Structure_Function_State_2x3_FishRatio', output_suffix, '.png'];

fig = figure('Position', [50, 50, 1500, 760], 'Color', 'w');
panel_pos = [
    0.065, 0.585, 0.265, 0.340;
    0.385, 0.585, 0.265, 0.340;
    0.705, 0.585, 0.265, 0.340;
    0.065, 0.130, 0.265, 0.340;
    0.385, 0.130, 0.265, 0.340;
    0.705, 0.130, 0.265, 0.340];
panel_labels = {'(a)', '(b)', '(c)', '(d)', '(e)', '(f)'};

ax = subplot('Position', panel_pos(1, :));
plot_ci_panel(ax, time_plot, total_mean(plot_mask), total_ci95(plot_mask), total_ci50(plot_mask), ...
    event_x, style, cfg.ylabel_total, cfg.legend_ci, ...
    style.color_ci95, style.color_ci50, style.color_mean);
add_panel_label(ax, panel_labels{1}, style, -0.012);

ax = subplot('Position', panel_pos(2, :));
plot_ratio_panel(ax, fish_comm_time, juvenile_comm_pct, adult_comm_pct, event_x, style, ...
    cfg.ylabel_fish_comm, cfg.legend_fish, cfg.legend_loc_top);
add_panel_label(ax, panel_labels{2}, style, -0.012);

ax = subplot('Position', panel_pos(3, :));
plot_ratio_panel(ax, fish_age_time, juvenile_fish_pct, adult_fish_pct, event_x, style, ...
    cfg.ylabel_fish_age, cfg.legend_fish, cfg.legend_loc_top);
add_panel_label(ax, panel_labels{3}, style);

ax = subplot('Position', panel_pos(4, :));
hold(ax, 'on');
plot(ax, time_plot, dominance_rel(plot_mask), 'Color', style.color_dom, 'LineWidth', 1.5);
plot(ax, time_plot, simpson_evenness_rel(plot_mask), 'Color', style.color_simp, 'LineWidth', 1.5);
plot(ax, time_plot, species_evenness_rel(plot_mask), 'Color', style.color_even, 'LineWidth', 1.5);
plot(ax, [min(time_plot), max(time_plot)], [1, 1], '--', 'Color', [0.5, 0.5, 0.5], 'LineWidth', 1);
add_event_line(ax, event_x);
format_axis(ax, style);
ylabel(ax, cfg.ylabel_diversity, 'FontSize', style.FontSize_label, 'FontWeight', 'normal');
lgd = legend(ax, cfg.legend_diversity, 'Location', 'southeast', ...
    'FontSize', style.FontSize_legend);
lgd.Box = 'on';
ylim(ax, [-2, 5]);
box(ax, 'on');
hold(ax, 'off');
add_panel_label(ax, panel_labels{4}, style);

ax = subplot('Position', panel_pos(5, :));
plot_pp_component_panel(ax, pp_comp_time, pp_phyto_window, pp_macro_window, event_x, ...
    style, cfg.ylabel_pp, cfg.legend_producer);
add_panel_label(ax, panel_labels{5}, style);

ax = subplot('Position', panel_pos(6, :));
plot_ci_panel(ax, time_plot, secchi_mean(plot_mask), secchi_ci95(plot_mask), secchi_ci50(plot_mask), ...
    event_x, style, cfg.ylabel_secchi, cfg.legend_ci, ...
    style.color_sd_ci95, style.color_sd_ci50, style.color_sd_mean);
add_panel_label(ax, panel_labels{6}, style);

for ax = findall(fig, 'Type', 'axes')'
    xlabel(ax, cfg.xlabel_time, 'FontSize', style.FontSize_label, 'FontWeight', 'normal');
end
set(findall(fig, '-property', 'FontWeight'), 'FontWeight', 'normal');

print(fig, output_name, '-dpng', '-r600');
close(fig);
end

function plot_ratio_panel(ax, x_pos, juvenile_pct, adult_pct, event_x, style, ylabel_text, legend_labels, legend_loc)
hold(ax, 'on');
h_adult = bar(ax, x_pos, juvenile_pct + adult_pct, ...
    'BarWidth', 0.9, 'FaceColor', style.color_adult, 'EdgeColor', 'none');
h_juvenile = bar(ax, x_pos, juvenile_pct, ...
    'BarWidth', 0.9, 'FaceColor', style.color_juvenile, 'EdgeColor', 'none');
add_event_line(ax, event_x);
format_axis(ax, style);
ylabel(ax, ylabel_text, 'FontSize', style.FontSize_label, 'FontWeight', 'normal');
ylim(ax, [0, 100]);
set(ax, 'YTick', 0:20:100);
lgd = legend(ax, [h_adult, h_juvenile], legend_labels, 'Location', legend_loc, ...
    'FontSize', style.FontSize_legend);
lgd.Box = 'on';
box(ax, 'on');
hold(ax, 'off');
end

function plot_ci_panel(ax, time_plot, mean_y, ci95_y, ci50_y, event_x, style, ylabel_text, legend_labels, color_ci95, color_ci50, color_mean, initial_label)
if nargin < 13
    initial_label = '';
end
hold(ax, 'on');
x_fill = [time_plot, fliplr(time_plot)];
upper95 = mean_y + ci95_y;
lower95 = mean_y - ci95_y;
upper50 = mean_y + ci50_y;
lower50 = mean_y - ci50_y;
h95 = fill(ax, x_fill, [upper95, fliplr(lower95)], color_ci95, 'EdgeColor', 'none');
h50 = fill(ax, x_fill, [upper50, fliplr(lower50)], color_ci50, 'EdgeColor', 'none');
h_mean = plot(ax, time_plot, mean_y, 'Color', color_mean, 'LineWidth', 1.5);
add_event_line(ax, event_x);
format_axis(ax, style);
legend_handles = [h95, h50, h_mean];
legend_text = legend_labels;
if ~isempty(initial_label)
    [~, event_idx_local] = min(abs(time_plot - event_x));
    initial_y = mean_y(event_idx_local);
    yline(ax, initial_y, '--', 'Color', [0.85, 0.20, 0.20], ...
        'LineWidth', 1, 'HandleVisibility', 'off');
end
ylabel(ax, ylabel_text, 'FontSize', style.FontSize_label, 'FontWeight', 'normal');
lgd = legend(ax, legend_handles, legend_text, 'Location', 'best', ...
    'FontSize', style.FontSize_legend);
lgd.Box = 'on';
box(ax, 'on');
hold(ax, 'off');
end

function plot_pp_component_panel(ax, x_pos, phyto_y, macro_y, event_x, style, ylabel_text, legend_labels)
hold(ax, 'on');
h_macro = bar(ax, x_pos, phyto_y + macro_y, 'BarWidth', 0.9, 'FaceColor', style.color_macro, 'EdgeColor', 'none');
h_phyto = bar(ax, x_pos, phyto_y, 'BarWidth', 0.9, 'FaceColor', style.color_phyto, 'EdgeColor', 'none');
add_event_line(ax, event_x);
format_axis(ax, style);
ylabel(ax, ylabel_text, 'FontSize', style.FontSize_label, 'FontWeight', 'normal');
lgd = legend(ax, [h_phyto, h_macro], legend_labels, 'Location', 'northeast', ...
    'FontSize', style.FontSize_legend);
lgd.Box = 'on';
box(ax, 'on');
hold(ax, 'off');
end

function add_event_line(ax, event_x)
xline(ax, event_x, '--', 'Color', [0.5, 0.5, 0.5], 'LineWidth', 1, 'HandleVisibility', 'off');
end

function add_panel_label(ax, label_text, style, x_pos)
if nargin < 4
    x_pos = 0.000;
end
text(ax, x_pos, 1.075, label_text, 'Units', 'normalized', ...
    'FontSize', style.FontSize_panel, 'FontWeight', 'normal', 'Clipping', 'off');
end

function format_axis(ax, style)
xlim(ax, [-1, 10]);
set(ax, 'XTick', -1:10, 'FontSize', style.FontSize_axis, ...
    'LineWidth', 1.0, 'TickDir', 'in');
grid(ax, 'off');
end

function [mean_y, ci95_y, ci50_y] = mean_ci(data)
mean_y = mean(data, 1, 'omitnan');
n = sum(isfinite(data), 1);
sd_y = std(data, 0, 1, 'omitnan');
se_y = sd_y ./ sqrt(max(n, 1));
ci95_y = 1.96 * se_y;
ci50_y = 0.674 * se_y;
ci95_y(~isfinite(ci95_y)) = 0;
ci50_y(~isfinite(ci50_y)) = 0;
end

function [window_time, juvenile_pct, adult_pct] = fish_ratio_windows(time_days, juvenile_biomass, adult_biomass, denominator_biomass, window_days, event_day, max_day)
window_edges = window_days:window_days:max_day;
juvenile_pct = nan(size(window_edges));
adult_pct = nan(size(window_edges));

for j = 1:numel(window_edges)
    in_window = time_days > window_edges(j) - window_days & time_days <= window_edges(j);
    if ~any(in_window)
        continue;
    end
    juvenile_window = mean(juvenile_biomass(:, in_window), 2, 'omitnan');
    adult_window = mean(adult_biomass(:, in_window), 2, 'omitnan');
    denominator_window = mean(denominator_biomass(:, in_window), 2, 'omitnan');
    juvenile_mean = mean(juvenile_window, 'omitnan');
    adult_mean = mean(adult_window, 'omitnan');
    denominator_mean = mean(denominator_window, 'omitnan');
    if isfinite(denominator_mean) && denominator_mean > 0
        juvenile_pct(j) = 100 * juvenile_mean / denominator_mean;
        adult_pct(j) = 100 * adult_mean / denominator_mean;
    end
end

valid = isfinite(juvenile_pct) & isfinite(adult_pct);
window_time = (window_edges(valid) - event_day) / 365;
juvenile_pct = juvenile_pct(valid);
adult_pct = adult_pct(valid);
end

function [window_time, comp1_mean, comp2_mean] = component_windows(time_days, comp1, comp2, window_days, event_day, max_day)
window_edges = window_days:window_days:max_day;
comp1_mean = nan(size(window_edges));
comp2_mean = nan(size(window_edges));

for j = 1:numel(window_edges)
    in_window = time_days > window_edges(j) - window_days & time_days <= window_edges(j);
    if ~any(in_window)
        continue;
    end
    comp1_window = mean(comp1(:, in_window), 2, 'omitnan');
    comp2_window = mean(comp2(:, in_window), 2, 'omitnan');
    comp1_mean(j) = mean(comp1_window, 'omitnan');
    comp2_mean(j) = mean(comp2_window, 'omitnan');
end

valid = isfinite(comp1_mean) & isfinite(comp2_mean);
window_time = (window_edges(valid) - event_day) / 365;
comp1_mean = comp1_mean(valid);
comp2_mean = comp2_mean(valid);
end

function [dominance_mean, simpson_evenness_mean, species_evenness_mean] = biodiversity_indices(AllBout, idx_living)
[Nsim, ~, Ntime] = size(AllBout);
dominance = nan(Nsim, Ntime);
simpson_evenness = nan(Nsim, Ntime);
species_evenness = nan(Nsim, Ntime);

for s = 1:Nsim
    for tt = 1:Ntime
        B = squeeze(AllBout(s, :, tt))';
        B = max(B, 0);
        alive = idx_living(B(idx_living) >= 1e-5);
        S = numel(alive);
        total_alive = sum(B(alive));
        if S < 2 || total_alive <= 0
            continue;
        end
        P = B(alive) / total_alive;
        dominance(s, tt) = max(P);
        H = -sum(P .* log(P));
        species_evenness(s, tt) = H / log(S);
        simpson_evenness(s, tt) = 1 / (S * sum(P .^ 2));
    end
end

dominance_mean = mean(dominance, 1, 'omitnan');
simpson_evenness_mean = mean(simpson_evenness, 1, 'omitnan');
species_evenness_mean = mean(species_evenness, 1, 'omitnan');
end

function y = normalize_to_event(x, event_idx)
baseline = x(event_idx);
if ~isfinite(baseline) || abs(baseline) < eps
    baseline = 1;
end
y = x / baseline;
end

function cfg = language_config(language)
switch language
    case 'EN'
        cfg.ylabel_total = 'Total biomass (g m^{-2})';
        cfg.ylabel_fish_comm = 'Proportion of community biomass (%)';
        cfg.ylabel_fish_age = 'Proportion of fish biomass (%)';
        cfg.ylabel_diversity = 'Relative index';
        cfg.ylabel_pp = 'Primary production (g m^{-2} d^{-1})';
        cfg.ylabel_secchi = 'Secchi transparency Sd (m)';
        cfg.xlabel_time = 'Time after fishing ban (yr)';
        cfg.legend_ci = {'95% CI', '50% CI', 'Mean'};
        cfg.legend_initial = 'Initial level';
        cfg.legend_fish = {'Adult fish', 'Juvenile fish'};
        cfg.legend_diversity = {'Biomass dominance', 'Simpson evenness', 'Species evenness'};
        cfg.legend_producer = {'Phytoplankton', 'Submerged macrophytes'};
        cfg.legend_loc_top = 'northwest';
    otherwise
        error('Unsupported language: %s', language);
end
end
