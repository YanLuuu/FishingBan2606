% main3.m
% Serial version of the initial parameter-pool construction workflow.
% For each random q/a parameter set, the script optimizes a fishing
% mortality vector that closes the one-year calibration period, then runs a
% long-term simulation and keeps numerically feasible parameter sets.
% Fishing mortality is applied during the first 365 days. Fishing is stopped
% after day 365 for the long-term recovery simulation.
clc
clear 

%% 1. Load base model parameters
BS = GetBS;

%% 2. Configure simulation and storage
B0 = BS.B;  
B0([1,3,5,7,9,11,13,15]) = B0([1,3,5,7,9,11,13,15])/2;
B0([2,4,6,8,10,12,14,16]) = B0([2,4,6,8,10,12,14,16])/2;

Nmax = 5; 
pmax = 1;  
TimeLength = 365 * 21; 
progress_print_every = 5;
living_group_labels = {'G1_JTP','G2_ATP','G3_JPM','G4_APM','G5_JBM','G6_ABM', ...
    'G7_JFF','G8_AFF','G9_JHF','G10_AHF','G11_JUO','G12_AUO', ...
    'G13_JBO','G14_ABO','G15_JDF','G16_ADF','G17_BI','G18_ZP','G19_PP','G20_SM'};

BIO = zeros(Nmax, BS.N);   
BIOnd = zeros(Nmax, BS.N); 
TTL = zeros(Nmax,BS.N);    
RN = zeros(Nmax, 4+BS.N);  
TOP = zeros(Nmax,16); 
AllBout = zeros(Nmax,BS.N,TimeLength+1);
tvectorout = zeros(Nmax,TimeLength+1);
OptimizationFval = nan(1, Nmax);
ClosureLogSSE = nan(1, Nmax);
ClosureLogRMSE = nan(1, Nmax);
ClosureMaxAbsLogDiff = nan(1, Nmax);
OptimizationExitflag = nan(1, Nmax);
OptimizationIterations = nan(1, Nmax);
OptimizationFuncCount = nan(1, Nmax);
OptimizationFirstOrderOpt = nan(1, Nmax);
LongRunSurvivorCount = nan(1, Nmax);
LongRunMissingGroupCount = nan(1, Nmax);
LongRunMissingGroupNames = strings(1, Nmax);

AllOptimalFish = zeros(length(BS.fish), Nmax); 
[q_matrix, a_matrix] = Get_q_and_a4(BS, Nmax);

for j=1:Nmax  
    
    tic 

    BS1 = BS;
    BS1.q = q_matrix(:,j);
    BS1.a = a_matrix(:,j); 
    
    FR =  Myfunctionalform(BS1);

    disp(['--> Optimizing fishing coefficients for simulation ' num2str(j) '/' num2str(Nmax) '...']);
    
    fish_initial_guess = BS1.fish; 
    lb = zeros(size(fish_initial_guess)); 
    ub = ones(size(fish_initial_guess)) * 0.5; 

    options_fmincon = optimoptions('fmincon', ...
                                   'Display', 'off', ... 
                                   'Algorithm', 'sqp', ...    
                                   'MaxIterations', 100, ...        
                                   'FunctionTolerance', 1e-2);

    objective = @(fish_guess) objective_fish(fish_guess, BS1, FR, B0);
    [optimal_fish, fval, exitflag, output] = fmincon(objective, fish_initial_guess, [], [], [], [], lb, ub, [], options_fmincon);
    
    BS1.fish = optimal_fish;
    AllOptimalFish(:, j) = optimal_fish;
    OptimizationFval(j) = fval;
    OptimizationExitflag(j) = exitflag;
    if isfield(output, 'iterations')
        OptimizationIterations(j) = output.iterations;
    end
    if isfield(output, 'funcCount')
        OptimizationFuncCount(j) = output.funcCount;
    end
    if isfield(output, 'firstorderopt')
        OptimizationFirstOrderOpt(j) = output.firstorderopt;
    end

    try
        options_check = odeset('Events', @(t,B) odeEventFun(t, B, 365, 0), ...
                               'NonNegative', 1:BS1.N);
        [tout_opt_check, Bout_opt_check] = ode45(@(t,B)Myfunc(t,B,BS1,FR,0,0), ...
                                                 [0 365], B0, options_check);
        if tout_opt_check(end) < 365
            ClosureLogSSE(j) = inf;
            ClosureLogRMSE(j) = inf;
            ClosureMaxAbsLogDiff(j) = inf;
        else
            B_start_check = max(Bout_opt_check(1, 1:21), 0);
            B_end_check = max(Bout_opt_check(end, 1:21), 0);
            epsilon = 1e-6;
            log_diff = log(B_end_check + epsilon) - log(B_start_check + epsilon);
            ClosureLogSSE(j) = sum(log_diff.^2);
            ClosureLogRMSE(j) = sqrt(mean(log_diff.^2));
            ClosureMaxAbsLogDiff(j) = max(abs(log_diff));
        end
    catch
        ClosureLogSSE(j) = nan;
        ClosureLogRMSE(j) = nan;
        ClosureMaxAbsLogDiff(j) = nan;
    end
    

%% 4. ( BS1)
    disp(['--> Running long-term simulation with optimized fishing coefficients for ' num2str(TimeLength/365) ' years...']);
    tspan = [0:1:TimeLength]; 
    B1 = B0;              
    B2 = [];              
    Bend=[];
    tvector = [];
    timeend = 0;
    
    for pp=1:pmax
        options = odeset('Events',@(t,B)odeEventFun(t,B,TimeLength,timeend), ...
                        'NonNegative', 1:BS1.N);
        [tout, Bout] = ode45(@(t,B)Myfunc(t,B,BS1,FR,timeend,j),tspan, B1 ,options);                            
        
        if timeend==0
            idxbefore=find((timeend+tout)>364&(timeend+tout)<=365);
            Bbefore=Bout(idxbefore,:);
        end
        
        if pp==1
            treal = tout;
        else
            treal = tout + tvector(end);
        end
        
        tvector = [tvector; treal];
        clear treal
        timeend = tvector(end);
        
        Bend = Bout(end,:)';
        idxdeath = find(abs(Bend)<1e-5);
        
        semilogy(tout,Bout,'LineWidth',1.5)
        xlabel('Time(day)'); ylabel('Biomass');
        pause(0.1)
        
        B2 = Bend;
        B2(idxdeath)=0;
        
        idx2 = find(B2>0);
        idx1 = find(B1>0);
        idx = intersect(idx2,idx1);
        
        if length(idx)==0
            break
        end
        
        if timeend >= TimeLength
            break
        else
            B1=B2;
        end
    end    
    
    if sum(B2(BS1.idxpro))<1e-2 
        disp(['Warning: simulation ' num2str(j) ' had all producers extinct; skipping this group.']);
    else
        [Bendend, BSend, FRend] = Get_Update(B2, B0, BS1, FR);
        OP = Get_MyIndex(Bendend, BSend, FRend);
        
        top = [OP.S,OP.D1,OP.D2,OP.H,OP.J,OP.MTL,OP.C,OP.Cw,OP.B,OP.M,OP.SP,OP.GS,OP.D,OP.PP,OP.Q1,OP.Q2];
        TOP(j,:) = top;
        bioend = zeros(1,BS.N); bioend(1:length(Bendend)) = Bendend;
        ttl = zeros(1,BS.N); ttl(1:length(OP.TL)) = OP.TL;
        BIO(j,:)=bioend;
        BIOnd(j,:)=B2';
        TTL(j,:)=ttl;  
        
        tvectorout(j,1:length(tvector)) = tvector';
        AllBout(j,1:size(Bout', 1),1:size(Bout', 2)) = Bout';
    end

    if ~isempty(B2)
        missing_idx = find(B2(BS1.idxliving) < 1e-5);
        LongRunSurvivorCount(j) = numel(BS1.idxliving) - numel(missing_idx);
        LongRunMissingGroupCount(j) = numel(missing_idx);
        if isempty(missing_idx)
            LongRunMissingGroupNames(j) = "None";
        else
            LongRunMissingGroupNames(j) = strjoin(living_group_labels(missing_idx), ', ');
        end
    end

    if mod(j, progress_print_every) == 0 || j == 1 || j == Nmax
        fprintf(['--> Progress %d/%d | fval=%.4f | exitflag=%d | closureSSE=%.4f | ' ...
                 'closureRMSE=%.4f | maxAbsLogDiff=%.4f | survivors=%d | missing=%s\n'], ...
                 j, Nmax, OptimizationFval(j), OptimizationExitflag(j), ...
                 ClosureLogSSE(j), ClosureLogRMSE(j), ClosureMaxAbsLogDiff(j), ...
                 round(LongRunSurvivorCount(j)), LongRunMissingGroupNames(j));
    end
     
    toc 
end

idx = [];
expected_tlen = size(AllBout, 3);
for jj = 1:size(AllBout, 1)
    tlen = find(tvectorout(jj,:) > 0, 1, 'last');
    if isempty(tlen)
        idx = [idx, jj];
        continue;
    end
    if tlen < expected_tlen
        idx = [idx, jj];
        continue;
    end
    data = AllBout(jj, :, 1:tlen);
    if any(data(:) <= 1e-5) || any(data(:) > 1e4) || any(isnan(data(:)))
        idx = [idx, jj];
    end
end

if ~isempty(idx)
    disp(['Removing ' num2str(length(idx)) ' invalid or unreasonable simulations...']);
    BIO(idx,:)=[];
    TTL(idx,:)=[];
    TOP(idx,:)=[];
    BIOnd(idx,:)=[];
    tvectorout(idx,:)=[];
    AllBout(idx,:,:)=[];
    OptimizationFval(idx) = [];
    ClosureLogSSE(idx) = [];
    ClosureLogRMSE(idx) = [];
    ClosureMaxAbsLogDiff(idx) = [];
    OptimizationExitflag(idx) = [];
    OptimizationIterations(idx) = [];
    OptimizationFuncCount(idx) = [];
    OptimizationFirstOrderOpt(idx) = [];
    LongRunSurvivorCount(idx) = [];
    LongRunMissingGroupCount(idx) = [];
    LongRunMissingGroupNames(idx) = [];
    
    AllOptimalFish(:, idx) = [];
    a_matrix(:, idx) = [];
    q_matrix(:, idx) = [];
    disp('Parameter sets synchronized.');
end

disp(['Retained ' num2str(size(BIO,1)) ' valid simulation results.']);

% Bout/tout
save('tvectorout.mat', 'tvectorout');
save('AllBout.mat', 'AllBout', '-v7.3');
save('dataTTL.mat', 'TTL');
save('dataBS.mat', 'BS');
save('dataBIO.mat', 'BIO');
save('dataTOP.mat', 'TOP');

save('Successful_Parameters.mat', ...
    'a_matrix', 'q_matrix', 'AllOptimalFish', ...
    'OptimizationFval', 'ClosureLogSSE', 'ClosureLogRMSE', 'ClosureMaxAbsLogDiff', ...
    'OptimizationExitflag', 'OptimizationIterations', 'OptimizationFuncCount', ...
    'OptimizationFirstOrderOpt', 'LongRunSurvivorCount', ...
    'LongRunMissingGroupCount', 'LongRunMissingGroupNames');

disp('All data and successful parameter sets saved.');
