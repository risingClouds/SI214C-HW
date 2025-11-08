% -----------------------------------------------------------------------------
% Problem 1 (ADI) — 2D heat equation in a unit square with a circular hole
% Peaceman–Rachford ADI; visualization saved as PNG.
% Author: Tao Luo
% -----------------------------------------------------------------------------

%% 1. Initialization
clear;
clc;
close all;

%% 2. Parameters Setup
dx = 0.02;
dy = 0.02;
dt = 1e-4;
t_end = 0.05;
plot_times = [0, 0.005, 0.02, 0.05];

%% 3. Grid and Masks Setup
x = (0:dx:1)';
y = (0:dy:1)';
Nx = length(x);
Ny = length(y);
[X, Y] = meshgrid(x, y);

a = 1 / (0.08^2);
x1 = 0.14;
y1 = 0.14;
x2 = 0.86;
y2 = 0.86;
u0_func = @(X,Y) max( ...
    max(0, 1 - a*((X-x1).^2 + (Y-y1).^2)), ...
    max(0, 1 - a*((X-x2).^2 + (Y-y2).^2)) ...
);

is_in_hole = @(X,Y) sqrt((X - 0.5).^2 + (Y - 0.5).^2) < 0.33;
is_dirichlet_zone = @(X,Y) (X + Y) > 1;

U = u0_func(X, Y);
hole_mask = is_in_hole(X, Y);
domain_mask = ~hole_mask;
dirichlet_zone_mask = is_dirichlet_zone(X, Y);
dirichlet_hole_mask = hole_mask & dirichlet_zone_mask;

%% 4. Pre-computation and Initialization for Simulation
U_plots = cell(length(plot_times), 1);
U_plot_t0 = U;
U_plot_t0(hole_mask) = NaN;
U_plots{1} = U_plot_t0;

U_comp = U;
U_comp(hole_mask) = 0;
r = (dt / 2) / (dx^2);

%% 5. Main ADI Simulation Loop
n_steps = round(t_end / dt);
plot_counter = 2;
for n = 1:n_steps
    t = n * dt;
    
    % Peaceman-Rachford ADI: two half-steps
    % First half-step: implicit in x-direction
    U_half = solve_adi_half_step( ...
        U_comp, r, Nx, Ny, hole_mask, dirichlet_hole_mask, domain_mask, 'x' ...
    );
    
    % Second half-step: implicit in y-direction
    U_final = solve_adi_half_step( ...
        U_half, r, Nx, Ny, hole_mask, dirichlet_hole_mask, domain_mask, 'y' ...
    );
    
    U_comp = U_final;
    
    % --- Store data for plotting ---
    if plot_counter <= length(plot_times) && ...
       abs(t - plot_times(plot_counter)) < (dt/2)
        U_plot = U_comp;
        U_plot(hole_mask) = NaN;
        U_plots{plot_counter} = U_plot;
        plot_counter = plot_counter + 1;
    end
end

%% 6. Visualization and Plotting
f = figure('Name', 'Problem 1: ADI Solution', 'NumberTitle', 'off', ...
    'Color', 'w', 'Position', [100 100 1200 700]);
tl = tiledlayout(2, 2, 'Padding', 'compact', 'TileSpacing', 'compact');
title(tl, 'Problem 1: ADI on Domain with Hole');

try
    cmap = turbo;
catch
    cmap = parula;
end

for k = 1:length(plot_times)
    ax = nexttile(k);
    Ucur = U_plots{k};
    surf(ax, X, Y, Ucur, 'EdgeColor', 'none');
    colormap(ax, cmap);
    shading(ax, 'interp');
    view(ax, 45, 30);
    axis(ax, 'tight');
    axis(ax, [0 1 0 1]);
    set(ax, 'YDir', 'reverse', 'FontName', 'Arial', ...
        'FontSize', 11, 'Box', 'on');
    
    vals = Ucur(~isnan(Ucur));
    if ~isempty(vals)
        umin = min(vals);
        umax = max(vals);
        if umax == umin
            e = 1e-12;
            umin = umin - e;
            umax = umax + e;
        end
        caxis(ax, [umin umax]);
    end
    colorbar(ax, 'eastoutside', 'Box', 'off');
    
    if ~isempty(vals)
        umaxv = max(vals);
        fprintf('t = %.4f, max(U) = %.6f\n', plot_times(k), umaxv);
        ttl = sprintf('t = %.4f s, max U = %.4g', plot_times(k), umaxv);
    else
        ttl = sprintf('t = %.4f s', plot_times(k));
    end
    title(ax, ttl);
    xlabel(ax, 'x');
    ylabel(ax, 'y');
    zlabel(ax, 'u(x,y,t)');
    camlight(ax, 'headlight');
    lighting(ax, 'gouraud');
    material(ax, 'dull');
    
    th = linspace(0, 2*pi, 200);
    hold(ax, 'on');
    plot3(ax, 0.5+0.33*cos(th), 0.5+0.33*sin(th), zeros(size(th)), ...
        '-', 'LineWidth', 1.0, 'Color', [0 0 0 0.25]);
    plot3(ax, [0 1], [1 0], [0 0], ...
        '-', 'LineWidth', 0.8, 'Color', [0 0 0 0.25]);
    hold(ax, 'off');
end

set(f, 'InvertHardcopy', 'off');
print(f, 'problem1_adi.png', '-dpng', '-r300');

%% 7. Helper Functions
function U_out = solve_adi_half_step(U_in, r, Nx, Ny, hole_mask, dirichlet_hole_mask, domain_mask, direction)
    U_out = zeros(size(U_in));
    
    if strcmp(direction, 'x')
        % Loop over rows (j)
        for j = 1:Ny
            % Get neighboring rows for RHS
            if j == 1
                U_jm = U_in(2, :);
            else
                U_jm = U_in(j-1, :);
            end
            if j == Ny
                U_jp = zeros(1, Nx);
            else
                U_jp = U_in(j+1, :);
            end
            
            % Apply boundary conditions for hole neighbors
            idx = 1:Nx;
            if j > 1
                below_hole = hole_mask(j-1, idx);
            else
                below_hole = false(1, Nx);
            end
            if any(below_hole)
                dir_below = below_hole & dirichlet_hole_mask(j-1, idx);
                U_jm(dir_below) = 0;
                neu_below = below_hole & ~dir_below;
                U_jm(neu_below) = U_in(j, neu_below);
            end
            if j < Ny
                above_hole = hole_mask(j+1, idx);
            else
                above_hole = false(1, Nx);
            end
            if any(above_hole)
                dir_above = above_hole & dirichlet_hole_mask(j+1, idx);
                U_jp(dir_above) = 0;
                neu_above = above_hole & ~dir_above;
                U_jp(neu_above) = U_in(j, neu_above);
            end
            
            RHS_full = (1-2*r)*U_in(j, :) + r*(U_jm + U_jp);
            segs = find_segments(domain_mask(j, :));
            
            for s = 1:size(segs,1)
                i1 = segs(s,1);
                i2 = segs(s,2);
                m = i2 - i1 + 1;
                if m <= 0
                    continue;
                end
                
                d = (1+2*r) * ones(m,1);
                a_sub = -r * ones(m-1,1);
                c_sup = -r * ones(m-1,1);
                rhs = RHS_full(i1:i2)';
                
                % Boundary conditions at segment ends
                if i1 == 1
                    d(1) = 1 + r;
                    c_sup(1) = -r;
                elseif hole_mask(j, i1-1)
                    if dirichlet_hole_mask(j, i1-1)
                        d(1) = 1;
                        if m>1, c_sup(1)=0; end
                        rhs(1) = 0;
                    else
                        d(1) = 1 + r;
                        if m>1, c_sup(1) = -r; end
                    end
                end
                
                if i2 == Nx
                    d(end) = 1;
                    if m>1, a_sub(end) = 0; end
                    rhs(end) = 0;
                elseif hole_mask(j, i2+1)
                    if dirichlet_hole_mask(j, i2+1)
                        d(end) = 1;
                        if m>1, a_sub(end)=0; end
                        rhs(end) = 0;
                    else
                        d(end) = 1 + r;
                        if m>1, a_sub(end) = -r; end
                    end
                end
                U_out(j, i1:i2) = tridiag_solve(a_sub, d, c_sup, rhs)';
            end
        end
        % Apply domain boundary conditions
        U_out(Ny, :) = 0;
        U_out(1, :) = U_out(2, :);
        
    elseif strcmp(direction, 'y')
        % Loop over columns (i)
        for i = 1:Nx
            % Get neighboring columns for RHS
            if i == 1
                U_im = U_in(:, 2);
            else
                U_im = U_in(:, i-1);
            end
            if i == Nx
                U_ip = zeros(Ny, 1);
            else
                U_ip = U_in(:, i+1);
            end
            
            % Apply boundary conditions for hole neighbors
            idx = (1:Ny)';
            if i > 1
                left_hole = hole_mask(idx, i-1);
            else
                left_hole = false(Ny,1);
            end
            if any(left_hole)
                dir_left = left_hole & dirichlet_hole_mask(idx, i-1);
                U_im(dir_left) = 0;
                neu_left = left_hole & ~dir_left;
                U_im(neu_left) = U_in(neu_left, i);
            end
            if i < Nx
                right_hole = hole_mask(idx, i+1);
            else
                right_hole = false(Ny,1);
            end
            if any(right_hole)
                dir_right = right_hole & dirichlet_hole_mask(idx, i+1);
                U_ip(dir_right) = 0;
                neu_right = right_hole & ~dir_right;
                U_ip(neu_right) = U_in(neu_right, i);
            end
            
            RHS_full = (1-2*r)*U_in(:, i) + r*(U_im + U_ip);
            segs = find_segments(domain_mask(:, i)');
            
            for s = 1:size(segs,1)
                j1 = segs(s,1);
                j2 = segs(s,2);
                m = j2 - j1 + 1;
                if m <= 0
                    continue;
                end
                
                d = (1+2*r) * ones(m,1);
                a_sub = -r * ones(m-1,1);
                c_sup = -r * ones(m-1,1);
                rhs = RHS_full(j1:j2);
                
                % Boundary conditions at segment ends
                if j1 == 1
                    d(1) = 1 + r;
                    c_sup(1) = -r;
                elseif hole_mask(j1-1, i)
                    if dirichlet_hole_mask(j1-1, i)
                        d(1) = 1;
                        if m>1, c_sup(1)=0; end
                        rhs(1) = 0;
                    else
                        d(1) = 1 + r;
                        if m>1, c_sup(1) = -r; end
                    end
                end
                
                if j2 == Ny
                    d(end) = 1;
                    if m>1, a_sub(end) = 0; end
                    rhs(end) = 0;
                elseif hole_mask(j2+1, i)
                    if dirichlet_hole_mask(j2+1, i)
                        d(end) = 1;
                        if m>1, a_sub(end)=0; end
                        rhs(end) = 0;
                    else
                        d(end) = 1 + r;
                        if m>1, a_sub(end) = -r; end
                    end
                end
                U_out(j1:j2, i) = tridiag_solve(a_sub, d, c_sup, rhs);
            end
        end
        % Apply domain boundary conditions
        U_out(:, Nx) = 0;
        U_out(:, 1) = U_out(:, 2);
    end
    
    % Enforce hole condition
    U_out(hole_mask) = 0;
end

function segs = find_segments(mask_row)
    mask = logical(mask_row);
    if isempty(mask)
        segs = zeros(0,2);
        return;
    end
    dm = diff([false, mask, false]);
    starts = find(dm == 1);
    ends = find(dm == -1) - 1;
    segs = [starts(:), ends(:)];
end

function x = tridiag_solve(a, d, c, b)
    n = numel(d);
    if n == 1
        x = b ./ d;
        return;
    end
    cp = zeros(n-1,1);
    dp = zeros(n,1);
    bp = zeros(n,1);
    
    dp(1) = d(1);
    cp(1) = c(1) / dp(1);
    bp(1) = b(1) / dp(1);
    
    for i = 2:n-1
        denom = d(i) - a(i-1)*cp(i-1);
        cp(i) = c(i) / denom;
        bp(i) = (b(i) - a(i-1)*bp(i-1)) / denom;
    end
    
    bp(n) = (b(n) - a(n-1)*bp(n-1)) / ...
        (d(n) - a(n-1)*cp(n-1));
    
    x = zeros(n,1);
    x(n) = bp(n);
    for i = n-1:-1:1
        x(i) = bp(i) - cp(i)*x(i+1);
    end
end
