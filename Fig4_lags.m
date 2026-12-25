%% Fig4_lags.m
% Refits the full and neutral models for 25 rainfall-lag pairs at Bagamoyo
% (upper target) and Sengerema, computes the statistics of Table 4 and
% draws Fig. 4. Results are saved to output/lagfits.csv.
% Approximate run time in MATLAB: 2-3 hours (use parfor to speed up).
close all;
addpath('functions');
if ~exist('output', 'dir'), mkdir('output'); end
lags = [0 14 28 42 56]; sites = {'Bag_high', 'Sen'};
ref = struct('Bag_high', 181, 'Sen', 155);                % 1 July, 5 June (day numbers)
R = [];
for s = 1:2
    nm = sites{s};
    for tR = lags
        for tS = lags
            pf = scenario_params(nm); pf.tauR = tR; pf.taus = tS; pf = fit_scenario(pf, nm);
            pn = scenario_params(nm, true); pn.tauR = tR; pn.taus = tS; pn = fit_scenario(pn, nm);
            S = seasonal_summary(simulate(pf, 300)); N = seasonal_summary(simulate(pn, 300));
            tm = S.tm; if isnan(tm), tm = -1; end
            c14 = NaN; if tm >= 0, c14 = S.Pc(mod(tm + 14, 365) + 1) - S.Pc(tm + 1); end
            shift = min(abs(S.tc - N.tc), 365 - abs(S.tc - N.tc));
            closerMax_full = abs(S.G) < abs(S.B); closerMax_neu = abs(N.G) < abs(N.B);
            hkCloser = S.Gh < S.G; hkMax = abs(S.Gh) < abs(S.Bh);
            R = [R; s tR tS tm S.tc S.ts N.tc S.G S.B S.Gh S.Bh c14 S.K_rising ...
                 S.dec_malaria S.dec_carriage shift S.cmax - S.Pc(N.tc+1) S.cmax - S.Pc(ref.(nm)+1) ...
                 closerMax_full closerMax_neu hkCloser hkMax]; %#ok<AGROW>
            fprintf('%s tauR=%2d taus=%2d: malaria %3d coinf %3d hookworm %3d (neutral %3d) G=%.3f B=%.3f\n', nm, tR, tS, tm, S.tc, S.ts, N.tc, S.G, S.B);
        end
    end
end
hdr = 'site,tauR,taus,t_malaria,t_coinf,t_hookworm,t_coinf_neutral,G,B,Gh,Bh,change14,K_rising,dec_malaria,dec_carriage,shift,short_neutral_date,short_ref_date,closerMax_full,closerMax_neutral,hookworm_closer,hk_closer_to_max';
fid = fopen(fullfile('output', 'lagfits.csv'), 'w'); fprintf(fid, '%s\n', hdr); fclose(fid);
dlmwrite(fullfile('output', 'lagfits.csv'), R, '-append', 'precision', '%.6g');
% Table 4 summaries
for s = 1:2
    X = R(R(:,1) == s, :); tm = X(:,4); tc = X(:,5); ts = X(:,6);
    order = sum(tm < tc & tc < ts); before = sum(tc < tm);
    fprintf('\n%s: peak order %d/25, co-infection before malaria %d/25\n', sites{s}, order, before);
    fprintf('  interval malaria->co-infection median %d (range %d to %d)\n', median(tc - tm), min(tc - tm), max(tc - tm));
    fprintf('  shortfall at malaria peak median %.3f (max %.3f); at hookworm peak median %.3f (max %.3f)\n', median(X(:,8)), max(X(:,8)), median(X(:,10)), max(X(:,10)));
    fprintf('  change after 14 days median %+.3f (range %+.3f to %+.3f)\n', median(X(:,12)), min(X(:,12)), max(X(:,12)));
    fprintf('  K rising %d/25; decomposition terms of opposite sign %d/25\n', sum(X(:,13)), sum(sign(X(:,14)) ~= sign(X(:,15))));
    fprintf('  B median %.3f (range %.3f to %.3f)\n', median(X(:,9)), min(X(:,9)), max(X(:,9)));
    fprintf('  closer to max than mean: full %d, neutral %d; hookworm peak closer %d; hookworm value closer to max %d\n', sum(X(:,19)), sum(X(:,20)), sum(X(:,21)), sum(X(:,22)));
    fprintf('  full vs neutral peak shift median %d (max %d), >7 days %d\n', median(X(:,16)), max(X(:,16)), sum(X(:,16) > 7));
    fprintf('  shortfall at neutral date median %.3f (max %.3f); at fixed date median %.3f (max %.3f)\n', median(X(:,17)), max(X(:,17)), median(X(:,18)), max(X(:,18)));
    r = spearman_rho(abs(tc - tm), X(:,8)); fprintf('  Spearman rho (interval, G) = %.2f\n', r);
end
% Fig. 4
cM = [0.15 0.49 0.88]; cC = [0 0.72 0.58]; cN = [0.48 0.48 0.48]; cS = [0.96 0.45 0.19];
mon = [0 31 59 90 120 151 181 212 243]; mn = {'Jan','Feb','Mar','Apr','May','Jun','Jul','Aug','Sep'};
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 7.5]);
ttl = {'(a) Bagamoyo', '(b) Sengerema'}; rng(3);
for s = 1:2
    subplot(1, 2, s); hold on; X = R(R(:,1) == s, :);
    cols = {X(:,4), X(:,5), X(:,7), X(:,6)}; cc = {cM, cC, cN, cS};
    for k = 1:4
        y = cols{k}; x = k + 0.32*(rand(size(y)) - 0.5);
        plot(x, y, 'o', 'MarkerFaceColor', cc{k}, 'MarkerEdgeColor', 'w', 'MarkerSize', 6);
        plot([k-0.27 k+0.27], median(y)*[1 1], 'k', 'LineWidth', 1.5);
    end
    set(gca, 'XTick', 1:4, 'XTickLabel', {'Malaria', 'Co-inf. (full)', 'Co-inf. (neutral)', 'Hookworm'}, ...
        'YTick', mon, 'YTickLabel', mn); ylim([0 250]); xlim([0.5 4.5]); title(ttl{s}, 'FontWeight', 'normal'); box off;
    if s == 1, ylabel('Peak date'); end
end
save_figure(fig, 'fig_lags');
