% Compute L2 norm of error between numerical and exact solutions
% ||u_exact - u_h||_2 = sqrt(∫∫(u_exact - u_h)^2 dx dy)

function error_l2 = compute_l2_error(u_num, x, y, u_exact)
% INPUTS:
%   u_num - numerical solution matrix
%   x, y - grid coordinate vectors
%   u_exact - exact solution function handle
%
% OUTPUTS:
%   error_l2 - L2 norm of the error

fprintf('  Computing L2 norm error...\n');

% Create meshgrid for evaluation
[X, Y] = meshgrid(x, y);

% Evaluate exact solution on the grid
u_exact_grid = u_exact(X, Y);

% Compute error at each point
error_matrix = u_exact_grid - u_num;

% Compute integral using midpoint rule
% ∫∫ f(x,y) dx dy ≈ h_x * h_y * sum(f(x_i,y_j)) for all interior points
h_x = x(2) - x(1);
h_y = y(2) - y(1);

% Use midpoint rule for integration
error_squared = h_x * h_y * sum(sum(error_matrix.^2));

% L2 norm is square root of the integral
error_l2 = sqrt(error_squared);

fprintf('    L2 error computed: %e\n', error_l2);
end
