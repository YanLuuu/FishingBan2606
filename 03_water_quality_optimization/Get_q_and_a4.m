function [q_matrix,a_matrix] = Get_q_and_a4(BS,Nmax)

rng(1);

q_matrix = zeros(length(BS.idxcon), Nmax);

for j = 1:Nmax
    
    q = zeros(18, 1);
    q(1:1:18) = unifrnd(0,10,1,numel(1:1:18));
    q(1:2:16) = 0.5 * q(2:2:16) ;
    q_matrix(:, j) = q;
    
end

a_matrix = zeros(length(BS.idxcon), Nmax);  % 18 consumer and decomposer groups

% Nmax
for j = 1:Nmax
% a
    a = zeros(18, 1);
    a(1)  = unifrnd(0.40, 0.45, 1);  % G1 JTP
    a(2)  = unifrnd(0.50, 0.55, 1);  % G2 ATP
    a(3)  = unifrnd(0.35, 0.40, 1);  % G3 JPM
    a(4)  = unifrnd(0.40, 0.50, 1);  % G4 APM
    a(5)  = unifrnd(0.35, 0.40, 1);  % G5 JBM
    a(6)  = unifrnd(0.40, 0.50, 1);  % G6 ABM
    a(7)  = unifrnd(0.25, 0.35, 1);  % G7 JFF
    a(8)  = unifrnd(0.30, 0.40, 1);  % G8 AFF
    a(9)  = unifrnd(0.10, 0.15, 1);  % G9 JHF
    a(10) = unifrnd(0.15, 0.20, 1);  % G10 AHF
    a(11) = unifrnd(0.30, 0.35, 1);  % G11 JUO
    a(12) = unifrnd(0.35, 0.40, 1);  % G12 AUO
    a(13) = unifrnd(0.30, 0.35, 1);  % G13 JBO
    a(14) = unifrnd(0.35, 0.40, 1);  % G14 ABO
    a(15) = unifrnd(0.10, 0.15, 1);  % G15 JDF
    a(16) = unifrnd(0.15, 0.20, 1);  % G16 ADF
    a(17) = unifrnd(0.30, 0.40, 1);  % G17 BI
    a(18) = unifrnd(0.30, 0.40, 1);  % G18 ZP
    a_matrix(:, j) = a;
end


end
