% =============================================================================
% P1 Linear Finite Element Solver for 2D Diffusion Equation
% =============================================================================
% Solves: -∇²u = f(x,y) in Ω = (0,1)×(0,1)
%         u = g(x,y) on ∂Ω (Dirichlet boundary conditions)
%
% Using linear triangular elements (P1)
% Discretization: ∇²u_h = ∑ᵢ u_i ∇²φ_i where φ_i are P1 basis functions
% =============================================================================

function [u, x, y] = fe_p1_solver(nx, ny, g, f)
% INPUTS:
%   nx, ny - uniform grid dimensions (nx×ny nodes)
%   g      - boundary condition function u|∂Ω = g(x,y)
%   f      - right-hand side function
%
% OUTPUTS:
%   u      - finite element solution (2D array)
%   x, y   - mesh coordinates

%% Mesh Generation
h = 1/(nx-1);
x = linspace(0, 1, nx);
y = linspace(0, 1, ny);
[X, Y] = meshgrid(x, y);

N_nodes = nx * ny;
fprintf('  P1 FE mesh: %d nodes, %d elements\n', N_nodes, (nx-1)*(ny-1)*2);

%% System Assembly
% Global stiffness matrix for Laplacian operator
A = sparse(N_nodes, N_nodes);
b = zeros(N_nodes, 1);

% Triangular element connectivity
elements = create_triangular_elements(nx, ny);

fprintf('  Assembling system matrices...\n');

for e = 1:size(elements, 1)
    % Element node indices (global numbering)
    n = elements(e, 1:3);
    
    % Node coordinates
    xe = elements(e, [4 6 8]);  % x-coordinates
    ye = elements(e, [5 7 9]);  % y-coordinates
    
    % Element area via cross product
    area = 0.5 * abs((xe(2)-xe(1))*(ye(3)-ye(1)) - (xe(3)-xe(1))*(ye(2)-ye(1)));
    
    % P1 stiffness matrix (standard formula for linear elements)
    % K_e = (area/|B|) * B^(-T) B^(-1) where B is the affine transformation
    K_e = area * [2 1 1; 1 2 1; 1 1 2] / 6;
    
    % Load vector using midpoint quadrature
    f_centroid = f(mean(xe), mean(ye));
    b_e = f_centroid * area / 3 * ones(3, 1);
    
    % Assembly
    for i = 1:3
        for j = 1:3
            A(n(i), n(j)) = A(n(i), n(j)) + K_e(i,j);
        end
        b(n(i)) = b(n(i)) + b_e(i);
    end
end

%% Boundary Conditions
fprintf('  Applying Dirichlet boundary conditions...\n');

boundary_nodes = find_boundary_nodes(nx, ny);

% Enforce u = g on boundary
for i = 1:length(boundary_nodes)
    node = boundary_nodes(i);
    [ib, jb] = ind2sub([ny, nx], node);
    
    A(node, :) = 0;
    A(node, node) = 1;
    b(node) = g(x(ib), y(jb));
end

%% Solve Linear System
fprintf('  Solving linear system...\n');

interior_nodes = setdiff(1:N_nodes, boundary_nodes);
u_interior = A(interior_nodes, interior_nodes) \ b(interior_nodes);

% Full solution vector
u = zeros(N_nodes, 1);
u(interior_nodes) = u_interior;
u(boundary_nodes) = b(boundary_nodes);

% Reshape to 2D grid
u = reshape(u, ny, nx);

fprintf('  P1 solution computed successfully\n');
end
