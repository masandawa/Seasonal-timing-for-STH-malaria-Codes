%% Fig2_climate.m
% Fits three harmonics to the monthly climate normals (Table 1) and draws
% Fig. 2. Mid-month times are month start + half the month length.
close all;
addpath('functions');
D = csvread(fullfile('data', 'climate_normals.csv'), 1, 0);
L = D(:,2)'; t0 = [0 cumsum(L(1:end-1))]; tm = t0 + L/2;
A = ones(12, 7);
for k = 1:3
    A(:, 2*k) = cos(2*pi*k*tm'/365); A(:, 2*k+1) = sin(2*pi*k*tm'/365);
end
names = {'Bagamoyo T', 'Bagamoyo R', 'Sengerema (Mwanza) T', 'Sengerema (Mwanza) R'};
cols = [3 4 5 6]; C = zeros(4, 7); R2 = zeros(4, 1);
fprintf('Table 1. Harmonic coefficients c0 c1 s1 c2 s2 c3 s3 and R^2\n');
for j = 1:4
    y = D(:, cols(j)); c = A\y; C(j, :) = c';
    R2(j) = 1 - sum((y - A*c).^2)/sum((y - mean(y)).^2);
    fprintf('%-22s', names{j}); fprintf(' %8.3f', c); fprintf('   R2 = %.3f\n', R2(j));
end
if ~exist('output', 'dir'), mkdir('output'); end
fid = fopen(fullfile('output', 'table1_harmonics.csv'), 'w');
fprintf(fid, 'series,c0,c1,s1,c2,s2,c3,s3,R2\n');
for j = 1:4, fprintf(fid, '%s,', names{j}); fprintf(fid, '%.4f,', C(j, :)); fprintf(fid, '%.4f\n', R2(j)); end
fclose(fid);
t = 0:364; mon = [0 31 59 90 120 151 181 212 243 273 304 334];
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 10.5]);
ttl = {'(a) Bagamoyo (CRU TS 3.10)', '(b) Sengerema (Mwanza, WMO 63756)'};
for s = 1:2
    subplot(2, 2, s);
    bar(tm, D(:, 2*s+2), 0.8, 'FaceColor', [0.74 0.83 0.95], 'EdgeColor', 'none'); hold on;
    plot(t, max(0, harm3(C(2*s, :), t)), 'Color', [0.15 0.49 0.88], 'LineWidth', 2);
    xlim([0 364]); ylim([0 260]); set(gca, 'XTick', mon, 'XTickLabel', {'J','F','M','A','M','J','J','A','S','O','N','D'});
    title(ttl{s}, 'FontWeight', 'normal', 'HorizontalAlignment', 'left'); if s == 1, ylabel('Rainfall (mm/month)'); end
    box off;
    subplot(2, 2, s + 2);
    plot(tm, D(:, 2*s+1), 'o', 'MarkerFaceColor', [0.96 0.45 0.19], 'MarkerEdgeColor', 'w'); hold on;
    plot(t, harm3(C(2*s-1, :), t), 'Color', [0.96 0.45 0.19], 'LineWidth', 2);
    plot([0 364], [27.5 27.5], ':', 'Color', [0.5 0.5 0.5]);
    xlim([0 364]); ylim([21.5 29]); set(gca, 'XTick', mon, 'XTickLabel', {'J','F','M','A','M','J','J','A','S','O','N','D'});
    if s == 1, ylabel(['Temperature (' char(176) 'C)']); end
    box off;
end
save_figure(fig, 'fig_climate3');
