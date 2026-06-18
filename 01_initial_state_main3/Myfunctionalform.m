function FR =  Myfunctionalform(BS)
%% we only consider Holling type II and III.  Type I should be added later

%% Preference and carbon flux from prey i to predator j
B = BS.B;
N = BS.N;
Bh = B.^(BS.h);
Omega = BS.Omega;
F = BS.F;
idxcon = BS.idxcon;

%% Half-saturation density
H = 10.^(BS.b)*(sum(B)/BS.N);
Hh = H.^(BS.h);

%% maximum consumption rate of taxon j
Temp = sum(Omega.*(Bh*ones(1,length(idxcon))),1);
yp = (Hh + (BS.q(idxcon).*B(idxcon)).*Hh + Temp' )./B(idxcon);
y = yp.*BS.aF;
%% output data
FR.Omega = Omega;
FR.Hh = Hh;
FR.y = y;
