function BS = GetBS()
    biomass_file = 'biomass_weight_fishing_mortality.xlsx';
    diet_file = 'diet_composition_12.xlsx';
    
    B = xlsread(biomass_file, 'E2:E22');
    B(20) = 20;
    B(21) = 12;
    %% Diet matrix: rows are prey and columns are predators
    Omega = xlsread(diet_file, 'C4:T24');  
    for j = 1:size(Omega,2)
        sumj = sum(Omega(:, j));
        if sumj > 0
            Omega(:, j) = Omega(:, j) / sumj;
        end
    end 
    
    W = xlsread(biomass_file, 'F2:F19'); 
    W([1,3,5,7,9,11,13,15]) = W([1,3,5,7,9,11,13,15]) .* 0.5;
    W([2,4,6,8,10,12,14,16]) = W([2,4,6,8,10,12,14,16]) .* 1.5;

    
    fish = xlsread(biomass_file, 'G2:G19');
    fish ([1,3,5,7,9,11,13,15]) = fish ([2,4,6,8,10,12,14,16]) * 0.5;

    fish = fish ./ 30;   % convert monthly fishing mortality to daily rate

    %% Juvenile-to-adult transition and assimilation parameters
    z = ones(16, 1) * 0.02;
    epsilon = [0.506626926;0.46;0.299932618;0.483856179;0.566147859;0.341514191;0.478272828;0.277024432];
    idxcon = 1:18;                 % consumer and decomposer taxa
    idxconJ = 1:2:16;              % juvenile fish groups
    idxconA = 2:2:16;              % adult fish groups
    idxconY = 1:1:16;
    idxconW = 17:18;               % invertebrate and zooplankton groups
    idxpro = 19:20;                % producer taxa
    idxdet = 21;                   % detritus group
    idxliving = 1:21;              % index for living taxa
    
    % Fraction of adult net production retained as growth
    kappa = zeros(length(idxconY),1);
    kappa(idxconJ) = 1; 
    kappa(idxconA) = 0.5; 


    %% Assign model state and parameters
    BS.B = B;                      % initial biomass
    BS.N = length(B);              % number of groups
    BS.Omega = Omega;              % diet preference matrix
    BS.W = W;                      % weight
    BS.idxpro = idxpro;
    BS.idxcon = idxcon;
    BS.idxconJ = idxconJ;
    BS.idxconA = idxconA;
    BS.idxconW = idxconW;
    BS.idxdet = idxdet;
    BS.idxliving = idxliving;
    BS.z = z;
    BS.epsilon = epsilon;
    BS.fish = fish;
    BS.kappa = kappa;
    

    % Natural specific death rate of producers
     BS.d = [0.0559;0.0215]/10;
    
    
    % Detritus dynamics
   BS.rstar = 0.1/2.7;
   BS.Kstar = 93.8/2;
    
    
    k0 = 2;        % producer carrying-capacity exponent
    BS.k0 = k0;
    
    % Carrying capacity
    BS.K = 10^(k0)*sum(B(idxpro));
    BS.h = 2;    % Holling exponent
    BS.b = 1;    % half-saturation exponent
    BS.aF = 0.012/10;  % carbon-flux coefficient

    i0 = zeros(length(idxcon), 1); 
    i0([1:16]) = 20.83;
    i0([17:18]) = 19.75;
    k = 1.380649e-23;
    T = 28.22 + 273.15;
    ev = 1.6021766208e-19;
    E = 0.69 * ev;
    

    BS.ax = exp(i0 - E / (k * T)) .* ((BS.W).^(-0.25)) .* 86400 ./ 45700; % constant coefficient of respiration rate

    % Derived parameters
    Bh = BS.B.^(BS.h);
    BS.F = BS.Omega .* (Bh * ones(1, length(idxcon))) .* BS.aF;
    % Gross primary production
    NPP = zeros(size(BS.B));


    NPP(BS.idxpro) = [0.556; 3.144989306];

    BS.NPP = NPP;
    BS.r = zeros(size(BS.B));
    BS.r(idxpro) = NPP(idxpro) ./ (BS.B(idxpro) * (1 - 10^(-k0))); % maximum specific or intrinsic growth
    % respiration rate
    BS.x = BS.ax; % only consumer and decomposer taxa are needed


    BS.I0 = 300;  % (μmol·m⁻²·s⁻¹)
    BS.z_mix = 0.8;  % (m)
    BS.z_ben = 1.9;  % (m)

    % Producer half-saturation irradiance (umol m^-2 s^-1)
    BS.H_pro = [80; 40];  % [H_phyto; H_sub]
    
    BS.kw      = 0.5;  % 0.35; % (m⁻¹)
    BS.kc_pro  = [0.15; -0.010];  % [kc_phyto; kc_sub] (m²·g⁻¹)
    BS.ke      = 0;  % 0.05; % (m²·g⁻¹)
    BS.ks      = 0.05;  % (m²·g⁻¹)


    % Benthivorous fish groups
    BS.idxbenthivores = [13,14,15,16]; 

    BS.C_secchi = 1.4;


end


