%% Fig1_model_schematic.m
% Draws the model structure (Fig. 1): six human classes (hookworm status x
% malaria status), mosquitoes and the soil reservoir of eggs and larvae.
% Standalone: no simulation is needed.
close all;
addpath('functions');
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 18 11]);
ax = axes('Position', [0 0 1 1]); axis off; hold on; xlim([0 18]); ylim([0 11]);
drawbox = @(x, y, w, h, txt, col) [rectangle('Position', [x y w h], 'Curvature', 0.15, ...
    'FaceColor', col, 'EdgeColor', [0.3 0.3 0.3], 'LineWidth', 1), ...
    text(x + w/2, y + h/2, txt, 'HorizontalAlignment', 'center', 'FontSize', 10, 'Interpreter', 'tex')];
arr = @(x1, y1, x2, y2, col, ls) plot([x1 x2], [y1 y2], ls, 'Color', col, 'LineWidth', 1.3);
head = @(x2, y2, ang, col) fill(x2 + 0.25*[0 -cos(ang-0.4) -cos(ang+0.4)], ...
    y2 + 0.25*[0 -sin(ang-0.4) -sin(ang+0.4)], col, 'EdgeColor', col);
cH = [0.88 0.93 1.00]; cM = [1.00 0.90 0.90]; cS = [0.95 0.90 0.82];
% human classes: rows = hookworm status, columns = malaria status
xs = [4.0 7.5 11.0]; yr = [6.6 3.2]; w = 2.4; h = 1.3;
lab = {'X_{ss}', 'X_{si}', 'X_{sr}'; 'X_{is}', 'X_{ii}', 'X_{ir}'};
for r = 1:2
    for c = 1:3
        drawbox(xs(c), yr(r), w, h, lab{r, c}, cH);
    end
end
text(xs(1) - 0.3, yr(1) + h/2, {'hookworm', 'susceptible'}, 'HorizontalAlignment', 'right', 'FontSize', 8);
text(xs(1) - 0.3, yr(2) + h/2, {'hookworm', 'infected'}, 'HorizontalAlignment', 'right', 'FontSize', 8);
mal = {'malaria susceptible', 'malaria infected', 'recovered (immune)'};
for c = 1:3, text(xs(c) + w/2, yr(1) + h + 0.35, mal{c}, 'HorizontalAlignment', 'center', 'FontSize', 8); end
% transitions within rows and columns (solid)
for r = 1:2
    arr(xs(1)+w, yr(r)+h*0.65, xs(2), yr(r)+h*0.65, 'k', '-'); head(xs(2), yr(r)+h*0.65, 0, 'k');
    arr(xs(2)+w, yr(r)+h*0.65, xs(3), yr(r)+h*0.65, 'k', '-'); head(xs(3), yr(r)+h*0.65, 0, 'k');
end
for c = 1:3
    arr(xs(c)+w*0.35, yr(1), xs(c)+w*0.35, yr(2)+h, 'k', '-'); head(xs(c)+w*0.35, yr(2)+h, -pi/2, 'k');
    arr(xs(c)+w*0.65, yr(2)+h, xs(c)+w*0.65, yr(1), 'k', '-'); head(xs(c)+w*0.65, yr(1), pi/2, 'k');
end
% mosquitoes and soil
drawbox(15.0, 7.4, 2.4, 1.4, {'S_v, I_v', 'mosquitoes'}, cM);
drawbox(15.0, 1.6, 2.4, 1.4, {'F_w \rightarrow A_w', 'eggs, larvae'}, cS);
arr(15.0, 8.1, xs(2)+w, yr(1)+h*0.3, [0.8 0 0], '--'); head(xs(2)+w, yr(1)+h*0.3, pi+0.2, [0.8 0 0]);
arr(xs(2)+w, yr(2)+h*0.3, 15.0, 2.3, [0.55 0.35 0.1], '--'); head(15.0, 2.3, -0.35, [0.55 0.35 0.1]);
arr(15.0, 2.0, xs(1)+w*0.35, yr(2)-0.1, [0.55 0.35 0.1], '--');
% climate drivers
text(16.2, 10.2, 'T(t), R(t-\tau_R)', 'Color', [0.9 0.5 0], 'HorizontalAlignment', 'center', 'FontSize', 9);
arr(16.2, 9.9, 16.2, 8.8, [0.9 0.5 0], '--'); head(16.2, 8.8, -pi/2, [0.9 0.5 0]);
text(16.2, 0.4, 'T(t), R(t-\tau_s)', 'Color', [0.9 0.5 0], 'HorizontalAlignment', 'center', 'FontSize', 9);
arr(16.2, 0.7, 16.2, 1.6, [0.9 0.5 0], '--'); head(16.2, 1.6, pi/2, [0.9 0.5 0]);
text(9, 10.4, 'Solid: transitions;  red dashed: malaria infection;  brown dashed: shedding and hookworm infection;  orange: climate', ...
    'HorizontalAlignment', 'center', 'FontSize', 8, 'Color', [0.3 0.3 0.3]);
save_figure(fig, 'fig_schematic');
