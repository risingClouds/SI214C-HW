% =============================================================================
% SI214C Homework 3: Finite Element Solutions for 2D Diffusion Equation
% =============================================================================
% Problem: ∇²u = f(x,y) on domain Ω = (0,1) × (0,1)
% Boundary condition: u = g(x,y) = sin(2πx)sin(6πy) + sin(4πx)cos(2πy) on ∂Ω
% 
% Comparing linear (P1) and cubic (P3) triangular finite elements
% =============================================================================

clear all; close all; clc;

fprintf('=== SI214C Homework 3: Finite Element Analysis ===\n');
fprintf('2D Diffusion Equation with P1 and P3 Elements\n\n');

%% Problem Definition
% Exact solution: u(x,y) = sin(2πx)sin(6πy) + sin(4πx)cos(2πy)
% Leads to f(x,y) = -∇²u = -40π²sin(2πx)sin(6πy) - 20π²sin(4πx)cos(2πy)

u_exact = @(x,y) sin(2*pi*x).*sin(6*pi*y) + sin(4*pi*x).*cos(2*pi*y);
f = @(x,y) -40*pi^2.*sin(2*pi*x).*sin(6*pi*y) - 20*pi^2.*sin(4*pi*x).*cos(2*pi*y);

%% Finite Element Setup
% Uniform grid: 64×64 nodes → 7938 triangular elements (P1)
% For P3: refined 128×128 grid → 32258 elements

nx = 64; ny = 64;  % Grid dimensions

%% P1 Linear Finite Element Solution
fprintf('Computing P1 Linear Finite Element Solution...\n');
[u1, x1, y1] = fe_p1_solver(nx, ny, u_exact, f);
e1 = l2_error(u1, x1, y1, u_exact);

fprintf('P1 Solution: L2 Error = %.6e\n', e1);

%% P3 Cubic Finite Element Solution  
fprintf('\nComputing P3 Cubic Finite Element Solution...\n');
[u3, x3, y3] = fe_p3_solver(nx, ny, u_exact, f);
e3 = l2_error(u3, x3, y3, u_exact);

fprintf('P3 Solution: L2 Error = %.6e\n', e3);

%% Results Analysis
fprintf('\n=== Convergence Analysis ===\n');
fprintf('Error Reduction Ratio: %.3f\n', e1/e3);
fprintf('Improvement: %.1f%%\n', (1-e3/e1)*100);

%% Visualization
visualize_results(u1, u3, x1, y1, x3, y3, u_exact, e1, e3);

fprintf('\nAnalysis Complete. See generated plots for detailed results.\n');
