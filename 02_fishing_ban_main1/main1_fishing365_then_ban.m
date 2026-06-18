% main1_fishing365_then_ban.m
% Formal fishing-ban simulation using the screened parameter pool from
% stage 1. Each retained q/a parameter set uses its calibrated fishing
% mortality vector for the first 365 days, followed by a full fishing ban.
% Set use_parallel_results to select serial or parallel stage-1 outputs.
% Set max_groups_to_run to run a subset for testing.
clc
clear

%% 1. Configuration
use_parallel_results = true;
source_runpack_dir = fullfile('..', '01_initial_state_main3');
simulation_years = 11;
progress_print_every = 5;
max_groups_to_run = 420;

if use_parallel_results
    source_param_file = fullfile(source_runpack_dir, 'Successful_Parameters_parallel5.mat');
    output_suffix = '_parallel5';
else
    source_param_file = fullfile(source_runpack_dir, 'Successful_Parameters.mat');
    output_suffix = '';
end

if ~isfile(source_param_file)
    error('Parameter pool file not found: %s', source_param_file);
end

%% 2. Load model parameters and screened parameter pool
BS = GetBS;
S = load(source_param_file);

required_vars = {'a_matrix', 'q_matrix', 'AllOptimalFish'};
for k = 1:numel(required_vars)
    if ~isfield(S, required_vars{k})
        error('Parameter pool is missing variable `%s`: %s', required_vars{k}, source_param_file);
    end
end

a_matrix = S.a_matrix;
q_matrix = S.q_matrix;
AllOptimalFish = S.AllOptimalFish;
Npool = size(a_matrix, 2);
Nmax = min(Npool, max_groups_to_run);

living_group_labels = {'G1_JTP','G2_ATP','G3_JPM','G4_APM','G5_JBM','G6_ABM', ...
    'G7_JFF','G8_AFF','G9_JHF','G10_AHF','G11_JUO','G12_AUO', ...
    'G13_JBO','G14_ABO','G15_JDF','G16_ADF','G17_BI','G18_ZP','G19_PP','G20_SM'};

%% 3. Initial condition and time grid
B0 = BS.B;
B0([1,3,5,7,9,11,13,15]) = B0([1,3,5,7,9,11,13,15]) / 2;
B0([2,4,6,8,10,12,14,16]) = B0([2,4,6,8,10,12,14,16]) / 2;

TimeLength = 365 * simulation_years;
tspan = 0:1:TimeLength;

%% 4. Preallocate outputs
BIO = zeros(Nmax, BS.N);
BIOnd = zeros(Nmax, BS.N);
TTL = zeros(Nmax, BS.N);
TOP = zeros(Nmax, 16);
AllBout = zeros(Nmax, BS.N, TimeLength + 1);
tvectorout = zeros(Nmax, TimeLength + 1);
LongRunSurvivorCount = nan(1, Nmax);
LongRunMissingGroupCount = nan(1, Nmax);
LongRunMissingGroupNames = strings(1, Nmax);
InitialFishBiomass = nan(1, Nmax);
FinalFishBiomass = nan(1, Nmax);
FinalFishBiomassRatio = nan(1, Nmax);

%% 5. 365
for j = 1:Nmax
    tic

    BS1 = BS;
    BS1.q = q_matrix(:, j);
    BS1.a = a_matrix(:, j);
    BS1.fish = AllOptimalFish(:, j);  % 365 Myfunc

    FR = Myfunctionalform(BS1);
    B1 = B0;
    B2 = [];
    tvector = [];
    timeend = 0;

    options = odeset('Events', @(t, B) odeEventFun(t, B, TimeLength, timeend), ...
                     'NonNegative', 1:BS1.N);
    [tout, Bout] = ode45(@(t, B) Myfunc(t, B, BS1, FR, timeend, 0), ...
                         tspan, B1, options);

    semilogy(tout, Bout, 'LineWidth', 1.5);
    xlabel('Time(day)', 'FontSize', 15, 'FontName', 'Times New Roman');
    ylabel('Biomass', 'FontSize', 15, 'FontName', 'Times New Roman');
    set(gca, 'FontSize', 12, 'FontName', 'Times New Roman');
    drawnow;

    treal = tout;
    tvector = treal;
    timeend = tvector(end);

    Bend = Bout(end, :)';
    idxdeath = find(abs(Bend) < 1e-5);
    B2 = Bend;
    B2(idxdeath) = 0;

    if sum(B2(BS1.idxpro)) < 1e-2
        fprintf('Warning: parameter set %d caused producer extinction during the no-fishing simulation and will be removed.\n', j);
    else
        [Bendend, BSend, FRend] = Get_Update(B2, B0, BS1, FR);
        OP = Get_MyIndex(Bendend, BSend, FRend);

        top = [OP.S, OP.D1, OP.D2, OP.H, OP.J, OP.MTL, OP.C, OP.Cw, ...
               OP.B, OP.M, OP.SP, OP.GS, OP.D, OP.PP, OP.Q1, OP.Q2];
        TOP(j, :) = top;

        bioend = zeros(1, BS.N);
        bioend(1:length(Bendend)) = Bendend;
        BIO(j, :) = bioend;
        BIOnd(j, :) = B2';

        ttl = zeros(1, BS.N);
        ttl(1:length(OP.TL)) = OP.TL;
        TTL(j, :) = ttl;

        tvectorout(j, 1:length(tvector)) = tvector';
        AllBout(j, 1:size(Bout', 1), 1:size(Bout', 2)) = Bout';
    end

    missing_idx = find(B2(BS1.idxliving) < 1e-5);
    LongRunSurvivorCount(j) = numel(BS1.idxliving) - numel(missing_idx);
    LongRunMissingGroupCount(j) = numel(missing_idx);
    if isempty(missing_idx)
        LongRunMissingGroupNames(j) = "None";
    else
        LongRunMissingGroupNames(j) = strjoin(living_group_labels(missing_idx), ', ');
    end

    InitialFishBiomass(j) = sum(B0(1:16));
    FinalFishBiomass(j) = sum(B2(1:16));
    if InitialFishBiomass(j) > 0
        FinalFishBiomassRatio(j) = FinalFishBiomass(j) / InitialFishBiomass(j);
    end

    if mod(j, progress_print_every) == 0 || j == 1 || j == Nmax
        fprintf(['--> Progress %d/%d | survivors=%d | missing=%s | ' ...
                 'final fish ratio=%.4f\n'], ...
                j, Nmax, round(LongRunSurvivorCount(j)), ...
                LongRunMissingGroupNames(j), FinalFishBiomassRatio(j));
    end

    toc
end

idx_invalid = [];
expected_tlen = size(AllBout, 3);
for jj = 1:size(AllBout, 1)
    tlen = find(tvectorout(jj, :) > 0, 1, 'last');
    if isempty(tlen)
        idx_invalid = [idx_invalid, jj];
        continue;
    end
    if tlen < expected_tlen
        idx_invalid = [idx_invalid, jj];
        continue;
    end
    data = AllBout(jj, :, 1:tlen);
    if any(data(:) <= 1e-5) || any(data(:) > 500) || any(isnan(data(:)))
        idx_invalid = [idx_invalid, jj];
    end
end

if ~isempty(idx_invalid)
    fprintf('Removing %d invalid or abnormal simulations.\n', numel(idx_invalid));
    BIO(idx_invalid, :) = [];
    BIOnd(idx_invalid, :) = [];
    TTL(idx_invalid, :) = [];
    TOP(idx_invalid, :) = [];
    AllBout(idx_invalid, :, :) = [];
    tvectorout(idx_invalid, :) = [];
    LongRunSurvivorCount(idx_invalid) = [];
    LongRunMissingGroupCount(idx_invalid) = [];
    LongRunMissingGroupNames(idx_invalid) = [];
    InitialFishBiomass(idx_invalid) = [];
    FinalFishBiomass(idx_invalid) = [];
    FinalFishBiomassRatio(idx_invalid) = [];
    a_matrix(:, idx_invalid) = [];
    q_matrix(:, idx_invalid) = [];
end

fprintf('Retained %d valid fishing-ban simulation results.\n', size(AllBout, 1));

save(['AllBout', output_suffix, '.mat'], 'AllBout', '-v7.3');
save(['tvectorout', output_suffix, '.mat'], 'tvectorout');
save(['dataTTL', output_suffix, '.mat'], 'TTL');
save(['dataBS', output_suffix, '.mat'], 'BS');
save(['dataBIO', output_suffix, '.mat'], 'BIO');
save(['dataTOP', output_suffix, '.mat'], 'TOP');
save(['NoFishing_Metadata', output_suffix, '.mat'], ...
    'a_matrix', 'q_matrix', 'AllOptimalFish', 'source_param_file', 'simulation_years', ...
    'LongRunSurvivorCount', 'LongRunMissingGroupCount', ...
    'LongRunMissingGroupNames', 'InitialFishBiomass', ...
    'FinalFishBiomass', 'FinalFishBiomassRatio');

disp('Formal long-term simulation results saved (fishing during the first 365 days, followed by fishing ban).');
