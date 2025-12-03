% =============================================================================
% L2 Error Norm Computation for Finite Element Solutions
% =============================================================================
% Computes ||u_h - u_exact||_L2 = sqrt(∫_Ω |u_h - u_exact|² dx dy)
% Using midpoint quadrature over triangular elements
% =============================================================================

function error = compute_l2_error(u, x, y, elements, u_exact)
% INPUTS:
%   u        - finite element solution (2D array)
%   x, y     - mesh coordinates (2D arrays)
%   elements - element connectivity matrix (N_elements × 3)
%   u_exact  - exact solution function handle
%
% OUTPUTS:
%   error    - L2 norm of error ||u_h - u_exact||_L2

% Flatten coordinates and solution for element assembly
x_flat = x(:);
y_flat = y(:);
u_flat = u(:);

N_elements = size(elements, 1);
error_squared = 0;

fprintf('  Computing L2 error...\n');

for e = 1:N_elements
    % Element node indices
    n = elements(e, 1:3);
    
    % Node coordinates
    xe = x_flat(n);
    ye = y_flat(n);
    
    % Element area
    area = 0.5 * abs(det([xe(2)-xe(1), xe(3)-xe(1);
                         ye(2)-ye(1), ye(3)-ye(1)]));
    
    % Midpoint quadrature (centroid)
    xc = (xe(1) + xe(2) + xe(3)) / 3;
    yc = (ye(1) + ye(2) + ye(3)) / 3;
    
    % Finite element solution at centroid (P1 interpolation)
    u_fe_centroid = mean(u_flat(n));
    
    % Exact solution at centroid
    u_exact_centroid = u_exact(xc, yc);
    
    % Add to integral
    error_squared = error_squared + area * (u_fe_centroid - u_exact_centroid)^2;
end

% L2 norm
error = sqrt(error_squared);
fprintf('  L2 error: %.6e\n', error);
end
