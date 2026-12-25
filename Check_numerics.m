%% Check_numerics.m
% Numerical checks reported in Section 2.4: the fixed-step Runge-Kutta
% scheme against MATLAB's ode45 and ode15s over the final year, and the
% effect of extending the burn-in from 300 to 500 years.
close all;
addpath('functions');
for nm = {'Bag_low', 'Bag_high', 'Sen'}
    p = scenario_params(nm{1});
    [d, xe0] = simulate(p, 299);                      % state at the start of year 300
    d = simulate(p, 1, xe0);
    [Pm, Ps, Pc] = prevalence(d);
    o = odeset('RelTol', 1e-8, 'AbsTol', 1e-6, 'MaxStep', 5);
    [~, Y45] = ode45(@(t, x) model_rhs_ode(t, x, p), 0:364, xe0, o);
    [~, Y15] = ode15s(@(t, x) model_rhs_ode(t, x, p), 0:364, xe0, o);
    [Pm45, Ps45, Pc45] = prevalence(Y45); [Pm15, Ps15, Pc15] = prevalence(Y15);
    dif = max(abs([mean(Pm) - [mean(Pm45) mean(Pm15)], mean(Ps) - [mean(Ps45) mean(Ps15)], mean(Pc) - [mean(Pc45) mean(Pc15)]]));
    [~, a] = max(Pc); [~, b] = max(Pc45); [~, c] = max(Pc15);
    d5 = simulate(p, 500); [Pm5, Ps5, Pc5] = prevalence(d5);
    [~, a5] = max(Pc5);
    fprintf('%-9s RK4 vs ode45/ode15s: max difference in mean prevalence %.4f pp; co-infection peak days %d %d %d\n', nm{1}, dif, a-1, b-1, c-1);
    fprintf('          500 vs 300 years: hookworm %.3f pp, malaria %.3f pp, co-infection %.3f pp, peak day change %d\n', ...
        abs(mean(Ps5) - mean(Ps)), abs(mean(Pm5) - mean(Pm)), abs(mean(Pc5) - mean(Pc)), abs(a5 - a));
end
