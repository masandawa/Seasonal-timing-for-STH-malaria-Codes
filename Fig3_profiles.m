%% Fig3_profiles.m
% Seasonal profiles of malaria, co-infection and hookworm prevalence in the
% reference scenarios, each scaled to its own annual range (Fig. 3).
close all;
addpath('functions');
sc = {'Bag_high', 'Sen'}; ttl = {'(a) Bagamoyo (upper hookworm target)', '(b) Sengerema'};
cM = [0.15 0.49 0.88]; cC = [0 0.72 0.58]; cS = [0.96 0.45 0.19];
mon = [0 31 59 90 120 151 181 212 243 273 304 334];
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 7.5]);
for j = 1:2
    p = scenario_params(sc{j}); d = simulate(p, 300); S = seasonal_summary(d);
    subplot(1, 2, j); hold on; t = 0:364;
    if j == 2, patch([59 150 150 59], [-0.02 -0.02 1.12 1.12], [0.9 0.9 0.9], 'EdgeColor', 'none'); end
    patch([S.window(1) S.window(2) S.window(2) S.window(1)], [-0.02 -0.02 0.03 0.03], cC, 'EdgeColor', 'none');
    Y = {S.Pm, S.Pc, S.Ps}; col = {cM, cC, cS}; h = zeros(1, 3);
    for k = 1:3
        y = Y{k}; z = (y - min(y))/(max(y) - min(y)); h(k) = plot(t, z, 'Color', col{k}, 'LineWidth', 2);
        [~, im] = max(y); plot(im - 1, 1, 'o', 'MarkerFaceColor', col{k}, 'MarkerEdgeColor', 'w', 'MarkerSize', 7);
    end
    plot(S.tm, (S.Pm(S.tm+1) - min(S.Pm))/(max(S.Pm) - min(S.Pm)), 's', 'MarkerEdgeColor', cM, 'MarkerSize', 7);
    xlim([0 364]); ylim([-0.02 1.12]); set(gca, 'XTick', mon, 'XTickLabel', {'J','F','M','A','M','J','J','A','S','O','N','D'});
    title(ttl{j}, 'FontWeight', 'normal'); box off;
    if j == 1, ylabel('Normalised prevalence'); legend(h, {'Malaria', 'Co-infection', 'Hookworm'}, 'Location', 'southwest', 'Box', 'off'); end
end
save_figure(fig, 'fig_profiles');
