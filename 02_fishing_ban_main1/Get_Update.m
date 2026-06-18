function [Bendend, BSend, FRend] = Get_Update(B2, B0, BS, FR)

Bend = B2;
Bm = min(B0);

idxdeath = find(Bend(BS.idxliving) < (Bm * 1e-3));
n = length(idxdeath);
Bendend = Bend;

if n == 0
    BSend = BS;
    FRend = FR;
    return;
end

Bendend(idxdeath) = [];
BSend = BS;
BSend.B(idxdeath) = [];
BSend.N = BS.N - n;
BSend.F(idxdeath, :) = [];

if any(idxdeath >= 1 & idxdeath <= 18)
    idx_to_delete = idxdeath(idxdeath >= 1 & idxdeath <= 18);
    BSend.F(:, idx_to_delete) = [];
    BSend.x(idx_to_delete) = [];
end

BSend.a = zeros(length(BS.idxliving), 1);
BSend.a(BS.idxcon) = BS.a;
BSend.a(idxdeath) = [];
BSend.a(BSend.a == 0) = [];
BSend.e = 1 - BSend.a;

if any(idxdeath >= 1 & idxdeath <= 18)
    idx_to_delete = idxdeath(idxdeath >= 1 & idxdeath <= 18);
    BSend.q(idx_to_delete) = [];
end

BSend.r(idxdeath) = [];
if length(BSend.h) > 1
    BSend.h(idxdeath) = [];
end

FRend = FR;
FRend.Omega(idxdeath, :) = [];
if any(idxdeath >= 1 & idxdeath <= 18)
    idx_to_delete = idxdeath(idxdeath >= 1 & idxdeath <= 18);
    FRend.Omega(:, idx_to_delete) = [];
    FRend.y(idx_to_delete) = [];
end
if length(BSend.h) > 1
    FRend.Hh(idxdeath) = [];
end

producer_deaths = 0;
for i = length(BS.idxcon) + 1:length(BS.idxcon) + length(BS.idxpro)
    if any(idxdeath == i)
        producer_deaths = producer_deaths + 1;
    end
end

if producer_deaths == 0
    BSend.idxcon = 1:(BSend.N - length(BS.idxdet) - length(BS.idxpro));
else
    BSend.idxcon = 1:(BSend.N - length(BS.idxdet) - length(BS.idxpro) + producer_deaths);
end

BSend.idxdet = BS.idxdet - n;
BSend.idxpro = (length(BSend.idxcon) + 1):(BSend.N - length(BS.idxdet));
BSend.idxliving = 1:(BSend.N - length(BS.idxdet));

end
    
