% objective_SD.m
% Objective function for minimizing Kd at the selected evaluation time.
function cost = objective_SD(fish_guess, BS_temp, FR_temp, B_initial, T_measure)

    BS_temp.optimal_rates = fish_guess(:);

    tspan_opt = [0 T_measure];
    B_min = 1e-5;
    living_idx = setdiff(1:BS_temp.N, BS_temp.idxdet);

    try
        options_opt = odeset('NonNegative', 1:BS_temp.N, ...
                             'Events', @(t,B)extinctionEvent(t, B, B_min, living_idx));

        [~, Bout_opt, te, Be, ie] = ode45(@(t,B)Myfunc_obj(t,B,BS_temp,FR_temp,0,0), tspan_opt, B_initial, options_opt);

        if ~isempty(te)
            triggered_values = Be(end, ie);
            cost = 1e12 + sum(max(B_min - triggered_values, 0));
            return;
        end

        if size(Bout_opt, 1) < 2 || any(Bout_opt(end, living_idx) < B_min)
             cost = 1e12;
             return;
        end

        B_end = Bout_opt(end, :);
        Bphyto_end = B_end(BS_temp.idxpro(1));
        Bsub_end = B_end(BS_temp.idxpro(2));
        Bdet_end = B_end(BS_temp.idxdet);
        Bbenthivores_end = sum(B_end(BS_temp.idxbenthivores));

        Kd_end = BS_temp.kw + ...
                 BS_temp.kc_pro(1) * Bphyto_end + ...
                 BS_temp.ke * Bdet_end + ...
                 BS_temp.ks * Bbenthivores_end + ...
                 BS_temp.kc_pro(2) * Bsub_end;

        cost = Kd_end;

        if ~isreal(cost) || cost < 0
            cost = 1e12;
        end

    catch
        cost = 1e12;
    end
end

function [value, isterminal, direction] = extinctionEvent(~, B, B_min, living_idx)
    value = B(living_idx) - B_min;
    isterminal = ones(size(value));
    direction = -1 * ones(size(value));
end
