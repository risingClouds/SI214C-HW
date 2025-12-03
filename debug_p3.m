% Debug script to investigate P3 error issue
clear all; close all; clc;

fprintf('=== Debugging P3 Implementation ===\n');

% Simple test case
u_exact = @(x,y) sin(2*pi*x).*sin(6*pi*y) + sin(4*pi*x).*cos(2*pi*y);
f = @(x,y) 40*pi^2.*sin(2*pi*x).*sin(6*pi*y) + 20*pi^2.*sin(4*pi*x).*cos(2*pi*y);

% Test with smaller grid for debugging
nx = 9; ny = 9; % 8x8 elements

% P1 solution
fprintf('Testing P1 with small grid...\n');
[u1, x1, y1] = fe_p1_solver(nx, ny, u_exact, f);
ev1 = create_triangular_elements(nx, ny);
ev1 = ev1(:, 1:3); 
e1 = compute_l2_error_p1(u1, x1, y1, ev1, u_exact);
fprintf('P1 Error: %.6e\n', e1);

% Check exact solution at nodes
u_ex_1 = u_exact(x1(:), y1(:));
max_err_1 = max(abs(u_ex_1 - u1(:)));
fprintf('P1 Max Error: %.6e\n', max_err_1);

% P3 solution
fprintf('\nTesting P3 with small grid...\n');
[u3, x3, y3, ev3] = fe_p3_solver(nx, ny, u_exact, f);
e3 = compute_l2_error_p3(u3, x3, y3, ev3, u_exact);
fprintf('P3 Error: %.6e\n', e3);

% Check exact solution at nodes
u_ex_3 = u_exact(x3(:), y3(:));
max_err_3 = max(abs(u_ex_3 - u3(:)));
fprintf('P3 Max Error: %.6e\n', max_err_3);

% Compare mesh resolution
fprintf('\nMesh Comparison:\n');
fprintf('P1: %d nodes, %d elements\n', length(x1), size(ev1,1));
fprintf('P3: %d nodes, %d elements\n', length(x3), size(ev3,1));

% Test exact solution evaluation
fprintf('\nTesting exact solution evaluation...\n');
test_points = [0.1 0.1; 0.5 0.5; 0.9 0.9];
for i = 1:size(test_points,1)
    x_test = test_points(i,1);
    y_test = test_points(i,2);
    u_exact_val = u_exact(x_test, y_test);
    fprintf('u(%.2f, %.2f) = %.6f\n', x_test, y_test, u_exact_val);
end
