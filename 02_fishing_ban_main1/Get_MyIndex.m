function  OP = Get_MyIndex(Bendend, BSend, FRend)
%% check if there are any species are dead
idxpro =BSend.idxpro; % producer index
idxcon =BSend.idxcon;  % consumer(decomposer) index
idxdet =BSend.idxdet; % detritus index
idxliving =BSend.idxliving;  % living species
Bpro = Bendend(idxpro);  % new
Bcon = Bendend(idxcon); % biomass of each consumer
Bliving = Bendend(idxliving); % biomass of each consumer

N = length(Bendend); % total number of taxa including detritus

%% Biodiversity
% species richness
S = length(Bliving);
% Biomass Dominance
D1 = max(Bliving/sum(Bliving));
% Shannon's diversity index
P = Bliving/sum(Bliving);
H = -P'*log(P);
% species evenness
J = H/log(S);
% Simpson's dominance index
D2 = 1/(S*P'*P) ;  

OP.S = S;
OP.D1 = D1;
OP.D2 = D2;
OP.H = H;
OP.J= J;

%%  Network structure  
% Trophic level: producers and detritus are assumed to be at Trophic level 1
% We consider trophic level only for consumers and decomposers


Bh = Bendend.^(BSend.h);


up = (ones(N,1)*FRend.y') .* FRend.Omega;
up = up.*(Bh*ones(1,length(idxcon)));

down = FRend.Hh+(BSend.q(idxcon).*Bendend(idxcon)).*FRend.Hh+FRend.Omega'*Bh;

Phi = up./(ones(N,1)*down');
SUM1 = ones(N,1)*(sum(Phi,1));
PRE = Phi./SUM1;


ei2 = eye(length(idxcon),length(idxcon));
y2 = zeros(length(idxcon),1);
ben = inv(ei2-(PRE(idxcon, idxcon))') * y2;

OP.ben = ben;


% Food from resource for consumer species
ER = sum(Phi([idxpro,idxdet],  idxcon)); 
% Food from other consumer species, excluding producers and detritus
EC = Phi(idxcon, idxcon);

TE = sum([ER;EC],1); % total food for each consumers(decomposers)
EQ = EC;
for i = 1:length(idxcon)
    EQ(:,i) = EQ(:,i)/TE(i);
end
ei = eye(size(EQ));
y = ones(length(idxcon),1);
TL = 1+inv(ei-EQ')*y;
MTL = 1/sum(Bcon)*(TL'*Bcon);

% Connectance
C = sum(sum(sign(BSend.F)))/BSend.N^2;
% weighted connectance
Cw = sum(sum(Phi))/BSend.N^2;

OP.TL = TL;
OP.MTL = MTL;
OP.C = C;
OP.Cw = Cw;

% generallist index
% OP.GS = gs;


CF =BSend.F; 
LS =  sum(sum(sign(CF)))/N;
gs0 = sum(sign(CF(1:N,idxcon)))/LS;
gs = sum((gs0>1))/(length(idxcon));
OP.GS = gs;


%% Network functions
% Total consumers biomass
OP.B = sum(Bliving);
% Total expiration
OP.M = BSend.x(idxcon)'*Bcon;
% Second Production: the amount of resource (producers & detritus) which comes in the food web
OP.SP = sum(Phi(idxpro,idxcon)*(BSend.a.*Bcon));

%Primary Production
BSend.K = 10^(BSend.k0)*sum(Bpro);
G=1-sum(Bpro)/BSend.K;  % new
OP.PP = sum(BSend.r(idxpro).*Bpro*G);  % new
% OP.PP = sum(BSend.r(idxpro).*BSend.B(idxpro)*G);

% Decomposition: the amount of resource (producers & detritus) which comes in the food web
OP.D = sum(Phi(idxdet,idxcon)*(BSend.a.*Bcon));


% Productivity1: defined by the speed at which the resource comes in the food web 
OP.Q1 = OP.PP/OP.B;
% Productivity2: defined by the speed at which the producers' biomass comes in the food web 
OP.Q2 = OP.SP/OP.B;
% % Productivity: defined by the speed at which the resource comes in teh food web 
% OP.Q = OP.SP/OP.B;
end