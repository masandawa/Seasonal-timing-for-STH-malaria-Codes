%% Fig6_identifiability.m
% Synthetic parameter-recovery experiment (Section 2.8): least-squares
% warm start, approximate information matrix and profile likelihoods
% (Fig. 6 and the warm-start and RSE columns of Table 7). The PINN
% refinement in Table 7 was run with the authors' separate MATLAB deep
% learning code and is not repeated here.
% Approximate run time in MATLAB: 1-2 hours.
close all;
addpath('functions');
rng(2026);
p = params_base('Bagamoyo'); p.sig = 8.93e-4; p.bsw = 7.678e-9;
pn = {'pmh', 'phm', 'bsw', 'pha0', 'thR', 'zT'}; lab = {'p_{mh}', 'p_{hm}', '\beta_{sw}', '\phi_a^0', '\theta_R', '\zeta_T'};
th0 = cellfun(@(f) p.(f), pn);
[~, xeq] = simulate(p, 300);
streams = struct('idx', {[2 5], [4 5 6], 8, [7 8], 9, 10}, 'every', {1, 60, 14, 14, 30, 30}, 'sd', {0.05, 0.08, 0.05, 0.05, 0.05, 0.05});
model = @(th) observe(setp(p, pn, th), xeq, streams);
Ytrue = model(th0);
Yobs = cell(size(Ytrue));
for j = 1:numel(Ytrue), Yobs{j} = Ytrue{j}.*(1 + streams(j).sd*randn(size(Ytrue{j}))); end
J = @(th) objective(model(th), Yobs);
% warm start: eight bounded starting points (log-scale perturbations), Nelder-Mead
best = Inf; opts = optimset('Display', 'off', 'MaxFunEvals', 600, 'TolX', 1e-6, 'TolFun', 1e-10);
for s = 1:8
    z0 = log(th0.*exp(0.3*(2*rand(1, 6) - 1)));
    [z, f] = fminsearch(@(z) J(exp(z)), z0, opts);
    if f < best, best = f; zbest = z; end
end
thhat = exp(zbest);
err = 100*abs(thhat - th0)./th0;
fprintf('Warm-start recovery error (%%):\n'); for k = 1:6, fprintf('  %-5s %6.2f\n', pn{k}, err(k)); end
% approximate information matrix on log parameters
G = cell(1, 6);
for k = 1:6
    dz = 1e-3; tp = th0; tm = th0; tp(k) = tp(k)*exp(dz); tm(k) = tm(k)*exp(-dz);
    Yp = model(tp); Ym = model(tm);
    G{k} = cellfun(@(a, b) (a - b)/(2*dz), Yp, Ym, 'UniformOutput', false);
end
I = zeros(6);
for j = 1:numel(Ytrue)
    w = 1./(streams(j).sd*Yobs{j}).^2;
    for a = 1:6, for b = 1:6, I(a, b) = I(a, b) + sum(w.*G{a}{j}.*G{b}{j}); end, end
end
C = inv(I); rse = 100*sqrt(diag(C)); Rho = C./sqrt(diag(C)*diag(C)');
fprintf('Approximate RSE (%%):\n'); for k = 1:6, fprintf('  %-5s %6.2f\n', pn{k}, rse(k)); end
% profile likelihoods: Gaussian negative log-likelihood with sd proportional to the observation
grid = linspace(-0.4, 0.4, 9); PL = zeros(6, numel(grid));
for k = 1:6
    for g = 1:numel(grid)
        fixed = th0(k)*exp(grid(g)); free = setdiff(1:6, k);
        f = @(z) nll(model(insert(exp(z), free, k, fixed)), Yobs, streams);
        [~, PL(k, g)] = fminsearch(f, log(thhat(free)), opts);
    end
    PL(k, :) = PL(k, :) - min(PL(k, :));
end
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 17 7.5]);
subplot(1, 2, 1); imagesc(Rho, [-1 1]); colormap(gca, redblue()); colorbar; axis square;
set(gca, 'XTick', 1:6, 'XTickLabel', lab, 'YTick', 1:6, 'YTickLabel', lab); title('(a) Parameter correlations', 'FontWeight', 'normal');
subplot(1, 2, 2); hold on; cols = lines(6);
for k = 1:6, plot(th0(k)*exp(grid)/th0(k), PL(k, :), '-o', 'Color', cols(k, :), 'MarkerSize', 4); end
plot([0.6 1.5], [1.92 1.92], 'k--'); xlabel('Parameter / true value'); ylabel('\Delta negative log-likelihood');
legend(lab, 'Location', 'north', 'Box', 'off'); title('(b) Profile likelihoods', 'FontWeight', 'normal'); box off;
save_figure(fig, 'fig_identifiability');

function q = setp(p, pn, th)
for k = 1:numel(pn), q.(pn{k}) = th(k); end
f = fieldnames(p);
for k = 1:numel(f), if ~isfield(q, f{k}), q.(f{k}) = p.(f{k}); end, end
end

function Y = observe(p, x0, streams)
D = simulate(p, 5, x0, struct('record', 'all'));
D = reshape(permute(D(:,:,2:5), [1 3 2]), [], 11);     % four years after a one-year burn-in
Y = cell(1, numel(streams));
for j = 1:numel(streams)
    t = 1:streams(j).every:size(D, 1); Y{j} = sum(D(t, streams(j).idx), 2);
end
end

function v = objective(Y, Yobs)
v = 0;
for j = 1:numel(Y)
    s = sqrt(mean(Yobs{j}.^2)); v = v + mean(((Y{j} - Yobs{j})/s).^2);
end
end

function v = nll(Y, Yobs, streams)
v = 0;
for j = 1:numel(Y), v = v + 0.5*sum(((Y{j} - Yobs{j})./(streams(j).sd*Yobs{j})).^2); end
end

function th = insert(free, idx, k, val)
th = zeros(1, numel(free) + 1); th(k) = val; th(setdiff(1:numel(th), k)) = free;
end

function c = redblue()
m = 64; r = [linspace(0.2, 1, m/2) ones(1, m/2)]'; b = [ones(1, m/2) linspace(1, 0.2, m/2)]'; g = [linspace(0.3, 1, m/2) linspace(1, 0.3, m/2)]';
c = [r g b];
end
