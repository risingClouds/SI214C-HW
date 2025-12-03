% =============================================================================
% SI214C Homework 3: Finite Element Analysis (Corrected)
% =============================================================================
clear all; close all; clc;

fprintf('=== SI214C Homework 3: Finite Element Analysis ===\n');

%% 1. Problem Setup
u_exact = @(x,y) sin(2*pi*x).*sin(6*pi*y) + sin(4*pi*x).*cos(2*pi*y);
% Note: f = -Laplacian(u).
f = @(x,y) 40*pi^2.*sin(2*pi*x).*sin(6*pi*y) + 20*pi^2.*sin(4*pi*x).*cos(2*pi*y);

%% 2. Grid Setup
% We use N=64 ELEMENTS, so we need 65 Nodes
nx = 65; ny = 65; 

%% 3. P1 Linear Solution
fprintf('Computing P1 Linear Finite Element Solution...\n');
[u1, x1, y1] = fe_p1_solver(nx, ny, u_exact, f);

% Need P1 connectivity for plotting/error
ev1 = create_triangular_elements(nx, ny);
ev1 = ev1(:, 1:3); 

e1 = compute_l2_error_p1(u1, x1, y1, ev1, u_exact);
fprintf('P1 Solution: L2 Error = %.6e\n', e1);

%% 4. P3 Cubic Solution (True 10-Node)
fprintf('\nComputing P3 Cubic Finite Element Solution...\n');

% CALLING THE NEW SOLVER
[u3, x3, y3, ev3] = fe_p3_solver(nx, ny, u_exact, f);

% CALCULATE ERROR (Using Gaussian Quadrature)
e3 = compute_l2_error_p3(u3, x3, y3, ev3, u_exact);
fprintf('P3 Solution: L2 Error = %.6e\n', e3);

%% 5. Results Analysis
fprintf('\n=== Convergence Analysis ===\n');
fprintf('Error Reduction Ratio (e1/e3): %.3f\n', e1/e3);
% Note: For 64x64, P3 should be wildly more accurate than P1
% Expected ratio is usually > 100 for smooth functions

%% 6. Visualization
visualize_results(u1, u3, x1, y1, ev1, x3, y3, ev3, u_exact, e1, e3);

% Additional 3D mesh visualization
fprintf('\nCreating additional 3D mesh visualizations...\n');
visualize_mesh_3d(u1, x1, y1, ev1, 'P1 Numerical Solution');
visualize_mesh_3d(u3, x3, y3, ev3, 'P3 Numerical Solution');

fprintf('\nAnalysis Complete.\n');
