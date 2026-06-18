function  dBdt = Myfunc_obj(t, B, BS, FR, timeend, ~)

N = BS.N;
Omega = BS.Omega;
kappa = BS.kappa;


%% Group indices
idxpro = BS.idxpro;
idxcon = BS.idxcon;
idxconJ = BS.idxconJ;
idxconA = BS.idxconA;
idxconW = BS.idxconW;
idxdet = BS.idxdet;


    current_time = timeend + t;
    
% BS
    fp = BS.fishing_periods;
    
    fishing_mortality = zeros(length(BS.fish), 1);

    if current_time <= fp.stage1_end
        fishing_mortality = BS.fish;
    
    elseif current_time > fp.stage1_end && current_time <= fp.stage2_end
        fishing_mortality = zeros(length(BS.fish), 1);
        
    elseif current_time > fp.stage3_start && current_time <= fp.stage3_end
        if isfield(BS, 'optimal_rates')
            fishing_mortality(BS.idx_to_optimize) = BS.optimal_rates;
        end
        
    else % current_time > fp.stage3_end
        fishing_mortality = zeros(length(BS.fish), 1);
    end
    
    fish1 = fishing_mortality;
    

%% Functional response Phi_ij, where consumer j feeds on resource i
B = max(B,0);
Bh = B.^(BS.h);
up = (ones(N,1) * FR.y').* Omega;
up = up .* (Bh * ones(1,length(idxcon)));
down = FR.Hh + (BS.q(idxcon) .* B(idxcon)) .* FR.Hh + Omega' * Bh;

Phi = up./(ones(N,1)*down');
if (~isreal(down))||(~isreal(Phi))||(~isreal(Bh))
    check
end


%% Initialize derivatives
dBdt = zeros(N,1);

%% Producer dynamics

B_phyto = B(idxpro(1));
B_sub   = B(idxpro(2));
Bdet   = B(idxdet);
B_benthivores = sum(B(BS.idxbenthivores));

% Light attenuation coefficient (Eq. 2.10)
Kd = BS.kw + BS.kc_pro(1) * B_phyto + BS.kc_pro(2) * B_sub + BS.ke * Bdet + BS.ks * B_benthivores;
Kd = max(Kd, 1e-6);  % avoid zero or negative attenuation


I0 = BS.I0;
r_pro = BS.r(idxpro);
H_pro = BS.H_pro;
growth_term = zeros(2,1);

% Phytoplankton light-limited growth (Eq. 2.11)
z_mix = BS.z_mix;
if z_mix > 0
    I_z_mix = I0 * exp(-Kd * z_mix);
    log_arg_phyto = (I0 + H_pro(1)) / (I_z_mix + H_pro(1));
    if log_arg_phyto > 0
        growth_term(1) = (r_pro(1) / (Kd * z_mix)) * log(log_arg_phyto);
    end
end

% Submerged macrophyte light-limited growth (Eq. 2.12)
z_ben = BS.z_ben;
delta_z_sub = z_ben - z_mix;
if delta_z_sub > 0
    I_z_mix = I0 * exp(-Kd * z_mix);
    I_z_ben = I0 * exp(-Kd * z_ben);
    log_arg_sub = (I_z_mix + H_pro(2)) / (I_z_ben + H_pro(2));
    if log_arg_sub > 0
        growth_term(2) = (r_pro(2) / (Kd * delta_z_sub)) * log(log_arg_sub);
    end
end
growth_term = max(0, growth_term);

% Producer biomass derivatives
G = 1 - sum(B(idxpro)) / BS.K;
Bpro = B(idxpro);
dBdt(idxpro) = growth_term .* Bpro * G ...
             - Phi(idxpro,:) * B(idxcon) ...
             - BS.d .* Bpro;


%% Consumer and decomposer dynamics
BconJ = B(idxconJ);
BconA = B(idxconA);
BconW = B(idxconW);
Bcon = B(idxcon);


%% Juvenile-to-adult transition and adult reproduction losses

tol = 1e-6;
idx_gamma = unique([idxconJ; idxconA]);

B_gamma_safe = max(B(idx_gamma), 1e-12);
mu_pred = Phi(idx_gamma, idxcon) * Bcon ./ B_gamma_safe;
mu_toti = mu_pred + fish1(idx_gamma);
vi = BS.a(idx_gamma) .* sum(Phi(:,idx_gamma), 1)' - BS.x(idx_gamma);
vi = max(0,vi);


epsv = 1e-12;
no_net_prod = (vi <= 0);
near_limit  = abs(kappa .* vi - mu_toti) < tol;


% Transition formula denominator
expo   = 1 - mu_toti ./ max(kappa .* vi, epsv);
powval = (BS.z(idx_gamma)).^ expo;
down   = 1 - powval;

gamma = zeros(size(vi));

% Limit case when the denominator approaches zero
use_limit = ~no_net_prod & near_limit;
gamma(use_limit) = - mu_toti(use_limit) ./ log(BS.z(idx_gamma(use_limit)));

% Standard transition case
use_normal = ~no_net_prod & ~near_limit & isfinite(down);
gamma(use_normal) = (kappa(use_normal) .* vi(use_normal) - mu_toti(use_normal)) ./ down(use_normal);

% Overflow guard
use_overflow = ~no_net_prod & ~near_limit & ~isfinite(down);
gamma(use_overflow) = 0;
% No net production
gamma(no_net_prod) = 0;


vi_A = vi(idxconA);
rho = (1 - kappa(idxconA)) .* vi_A;
rho = max(0,rho);


dBdt(idxconJ) = BS.a(idxconJ) .* (sum(Phi(:,idxconJ),1))'.*BconJ...
               + BS.epsilon .* rho .* BconA...
               - gamma(idxconJ) .* BconJ...
               - Phi(idxconJ,idxcon)* Bcon...
               - BS.x(idxconJ) .* BconJ...
               - fish1(idxconJ) .* BconJ;                    


dBdt(idxconA) = BS.a(idxconA) .*(sum(Phi(:,idxconA),1))'.*BconA...
              + gamma(idxconJ) .* BconJ...
              - rho .* BconA ...
              - Phi(idxconA,idxcon)* Bcon...
              - BS.x(idxconA) .* BconA...
              - fish1(idxconA) .* BconA;
                         

dBdt(idxconW) = BS.a(idxconW).*(sum(Phi(:,idxconW),1))'.*BconW...
              - Phi(idxconW,idxcon) * Bcon...
              - BS.x(idxconW).* BconW...
              - fish1(idxconW).* BconW;
                        


%% Detritus dynamics
dBdt(idxdet) = BS.rstar.*(BS.Kstar - Bdet) - Phi(idxdet,idxcon) * Bcon ;


end
