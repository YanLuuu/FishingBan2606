% objective_fish.m
% Objective function used to calibrate fishing mortality against one-year biomass closure.
function cost = objective_fish(fish_guess, BS_temp, FR_temp, B_initial)

    BS_temp.fish = fish_guess(:);

    tspan_opt = [0 365];
    options_opt = odeset('Events', @(t,B) odeEventFun(t, B, 365, 0), ...
                         'NonNegative', 1:BS_temp.N);

    try
        [tout_opt, Bout_opt] = ode45(@(t,B)Myfunc(t,B,BS_temp,FR_temp,0,0), ...
                                     tspan_opt, B_initial, options_opt);

        if tout_opt(end) < 365
            cost = 1e10;
            return
        end

        B_start = Bout_opt(1, :);
        B_end = Bout_opt(end, :);
        epsilon = 1e-6;

        B_start_consumers = max(B_start(1:21), 0);
        B_end_consumers = max(B_end(1:21), 0);

        log_diff_sq = (log(B_end_consumers + epsilon) - log(B_start_consumers + epsilon)).^2;
        cost = sum(log_diff_sq);

        if any(B_end(1:BS_temp.N) < 1e-3)
            cost = cost + 1e9;
        end

    catch
        cost = 1e12;
    end
end
