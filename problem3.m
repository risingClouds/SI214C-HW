% -----------------------------------------------------------------------------
% Problem 3 — 1D advection (Lax–Wendroff). 
% Author: Tao Luo
% -----------------------------------------------------------------------------

%% 1. Initialization
clear;
clc;
close all;

%% 2. Function Definitions
a_func = @(x,t) (1 + x.^2) ./ (1 + 2*x.*t + 2*x.^2 + x.^4);
u0_func = @(x) (x >= 0.2) & (x <= 0.4);
bc_func = @(t) 0*t;

%% 3. Parameters Setup
params1 = struct( ...
    'dx', 0.01, ...
    'dt', 0.01, ...
    't_end', 1.0, ...
    'x_end', 2.0, ...
    'plot_times', [0 0.1 0.5 1.0], ...
    'title_str', 'Lax–Wendroff: \Delta t = \Delta x = 0.01' ...
);

params2 = struct( ...
    'dx', 0.02, ...
    'dt', 0.02, ...
    't_end', 1.0, ...
    'x_end', 2.0, ...
    'plot_times', [0 0.1 0.5 1.0], ...
    'title_str', 'Lax–Wendroff: \Delta t = \Delta x = 0.02' ...
);

%% 4. Run Solver
[U1, x1, t_plots1, plot_indices1] = solve_lax_wendroff( ...
    params1, a_func, u0_func, bc_func ...
);
[U2, x2, t_plots2, plot_indices2] = solve_lax_wendroff( ...
    params2, a_func, u0_func, bc_func ...
);

%% 5. Visualization and Plotting
f = figure('Name', 'Problem 3: Lax–Wendroff', 'NumberTitle', 'off', ...
    'Color', 'w', 'Position', [100 100 1200 650]);
tl = tiledlayout(2, 4, 'Padding', 'compact', 'TileSpacing', 'compact');
title(tl, 'Problem 3: $u_t + a(x,t)\,u_x = 0$ (Lax-Wendroff)', ...
    'Interpreter', 'latex');

for k = 1:length(plot_indices1)
    ax = nexttile(k);
    plot(ax, x1, U1(:, plot_indices1(k)), 'b-', 'LineWidth', 1.6);
    grid(ax, 'on');
    title(ax, sprintf('%s, t = %.1f', params1.title_str, t_plots1(k)));
    axis(ax, [0 params1.x_end -0.2 1.2]);
    xlabel(ax, 'x');
    ylabel(ax, 'u(x,t)');
end

for k = 1:length(plot_indices2)
    ax = nexttile(k+4);
    plot(ax, x2, U2(:, plot_indices2(k)), 'r-', 'LineWidth', 1.6);
    grid(ax, 'on');
    title(ax, sprintf('%s, t = %.1f', params2.title_str, t_plots2(k)));
    axis(ax, [0 params2.x_end -0.2 1.2]);
    xlabel(ax, 'x');
    ylabel(ax, 'u(x,t)');
end

set(f, 'InvertHardcopy', 'off');
print(f, 'problem3_lw.png', '-dpng', '-r300');

%% 6. Solver Function
function [U, x, t_plots, plot_indices] = solve_lax_wendroff(params, a, u0, bc)
    dx = params.dx;
    dt = params.dt;
    x = (0:dx:params.x_end)';
    t = (0:dt:params.t_end);
    Nx = length(x);
    Nt = length(t);
    
    plot_indices = zeros(size(params.plot_times));
    for k = 1:length(params.plot_times)
        [~, plot_indices(k)] = min(abs(t - params.plot_times(k)));
    end
    t_plots = t(plot_indices);
    
    U = zeros(Nx, Nt);
    U(:, 1) = u0(x);
    U(1, :) = bc(t);
    
    for n = 1:Nt-1
        for i = 2:Nx-1
            a_val = a(x(i), t(n));
            lambda = a_val * dt / dx;
            u_n = U(i, n);
            u_p = U(i+1, n);
            u_m = U(i-1, n);
            
            U(i, n+1) = u_n ...
                - 0.5*lambda*(u_p - u_m) ...
                + 0.5*lambda^2*(u_p - 2*u_n + u_m);
        end
        
        % Boundary condition at the right end (upwind)
        a_val = a(x(Nx), t(n));
        lambda = a_val * dt / dx;
        U(Nx, n+1) = U(Nx, n) ...
            - lambda*(U(Nx, n) - U(Nx-1, n));
    end
end
