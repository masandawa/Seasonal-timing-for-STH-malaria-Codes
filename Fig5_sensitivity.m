%% Fig5_sensitivity.m
% Global sensitivity analysis around the Sengerema calibration (Section
% 2.7, Section 3.6, Fig. 5). The 200 Latin hypercube parameter sets are read
% from data/lhs_sample.csv so that the published results can be reproduced
% exactly; set REGENERATE = true to draw a new sample with lhsdesign
% (Statistics and Machine Learning Toolbox).
% Approximate run time in MATLAB: 2-3 hours (use parfor to speed up).
close all;
addpath('functions');
REGENERATE = false;
names = {'a0','am','sig','bsw','als','pha0','km','ks','em','epm','asm','tha','thR','zR','zT','tauR','taus','dm','Topt'};
labels = {'a_0','\alpha_m','\sigma_m','\beta_{sw}','\alpha_s','\phi_a^0','\kappa_m','\kappa_s','\eta_m', ...
          '\epsilon_m','\alpha_{sm}','\theta_a','\theta_R','\zeta_R','\zeta_T','\tau_R','\tau_s','d_m','T_{opt}'};
p0 = scenario_params('Sen');
if REGENERATE
    rng(2026); U = lhsdesign(200, 19);
    lo = zeros(1, 19); hi = zeros(1, 19);
    for j = 1:11, v = p0.(names{j}); lo(j) = 0.7*v; hi(j) = 1.3*v; end
    hi(10) = 1;                                                    % epsilon_m <= 1
    lo(12:19) = [1 0.5 0.5 0.5 0 0 log10(1.5e-5) 25]; hi(12:19) = [3 1.5 1.5 1.5 56 56 log10(1.53e-3) 30];
    S = bsxfun(@plus, lo, bsxfun(@times, U, hi - lo));
else
    S = csvread(fullfile('data', 'lhs_sample.csv'), 1, 0);      % column 18 holds log10(d_m)
end
n = size(S, 1); OUT = nan(n, 12);
for r = 1:n
    p = p0;
    for j = 1:19, p.(names{j}) = S(r, j); end
    p.dm = 10^S(r, 18);
    Sx = seasonal_summary(simulate(p, 300));
    q = p; q.fS = 0; PmTR = prevalence(simulate(q, 300));
    q = p; q.fT = 0; q.fR = 0; PmS = prevalence(simulate(q, 300));
    tm = Sx.tm; c14 = NaN; if ~isnan(tm), c14 = Sx.Pc(mod(tm + 14, 365) + 1) - Sx.Pc(tm + 1); end
    OUT(r, :) = [mean(Sx.Ps) Sx.cmean Sx.cmax tm Sx.tc Sx.ts Sx.G Sx.B Sx.Gh Sx.Bh c14 (max(PmS) - min(PmS))/(max(PmTR) - min(PmTR))];
    if mod(r, 10) == 0, fprintf('%d of %d sets done\n', r, n); end
end
if ~exist('output', 'dir'), mkdir('output'); end
dlmwrite(fullfile('output', 'lhs_results.csv'), OUT, 'precision', '%.6g');
keep = OUT(:,1) > 0.5; K = OUT(keep, :); nk = sum(keep);
fprintf('Retained %d of %d sets (mean hookworm prevalence > 0.5%%)\n', nk, n);
fprintf('D median %.3f, max %.3f\n', median(K(:,12)), max(K(:,12)));
fprintf('Peak order malaria < co-infection < hookworm in %d; co-infection before hookworm in %d\n', ...
    sum(K(:,4) < K(:,5) & K(:,5) < K(:,6)), sum(K(:,5) < K(:,6)));
fprintf('Malaria-peak value above mean and closer to max in %d; 14-day delay lower in %d\n', sum(K(:,8) > 0 & K(:,7) < K(:,8)), sum(K(:,11) < 0));
q = @(v) quartiles(v);
fprintf('G median %.3f (IQR %.3f-%.3f); B median %.3f (IQR %.3f-%.3f)\n', q(K(:,7)), q(K(:,8)));
fprintf('Gh median %.3f (IQR %.3f-%.3f); Bh median %.3f (IQR %.3f-%.3f)\n', q(K(:,9)), q(K(:,10)));
fprintf('Hookworm-peak value closer to max than mean in %d; closer to max than malaria-peak value in %d\n', sum(K(:,9) < K(:,10)), sum(K(:,9) < K(:,7)));
rel = K(:,3)./K(:,2) - 1; Y = {K(:,2), rel}; ttl = {'(a) Mean co-infection', '(b) Relative peak height'};
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 15 10]);
for a = 1:2
    subplot(1, 2, a); hold on;
    for j = 1:19
        [rho, pv] = spearman_rho(S(keep, j), Y{a});
        if pv < 0.05, c = [0.15 0.49 0.88]; else, c = [0.74 0.83 0.95]; end
        barh(j, rho, 0.7, 'FaceColor', c, 'EdgeColor', 'none');
        if a == 1, fprintf('%-6s rho(mean) = %+.2f', names{j}, rho); else, fprintf('   rho(rel) = %+.2f\n', rho); end
    end
    if a == 1, fprintf('\n'); end
    plot([0 0], [0.5 19.5], 'Color', [0.4 0.4 0.4]); xlim([-0.65 0.65]); ylim([0.5 19.5]);
    set(gca, 'YDir', 'reverse', 'YTick', 1:19, 'YTickLabel', labels); xlabel('Spearman \rho');
    title(ttl{a}, 'FontWeight', 'normal'); box off;
end
save_figure(fig, 'fig_spearman3');
