function [u, x, y] = fe_p1_solver(nx, ny, g, f)
%% Mesh Generation
x_vec = linspace(0, 1, nx);
y_vec = linspace(0, 1, ny);
[X, Y] = meshgrid(x_vec, y_vec);
x = X(:); 
y = Y(:);
N_nodes = nx * ny;
fprintf('  P1 FE mesh: %d nodes\n', N_nodes);

%% System Assembly
I = []; J = []; V = [];
b = zeros(N_nodes, 1);
elements = create_triangular_elements(nx, ny);
fprintf('  Assembling Stiffness Matrix (Laplacian)...\n');

for e = 1:size(elements, 1)
    nodes = elements(e, 1:3);
    xe = x(nodes);
    ye = y(nodes);
    
    %% Stiffness Matrix Calculation
    b1 = ye(2) - ye(3); 
    b2 = ye(3) - ye(1); 
    b3 = ye(1) - ye(2);
    c1 = xe(3) - xe(2); 
    c2 = xe(1) - xe(3); 
    c3 = xe(2) - xe(1);
    area = 0.5 * abs(xe(1)*(ye(2)-ye(3)) + xe(2)*(ye(3)-ye(1)) + xe(3)*(ye(1)-ye(2)));
    B = [b1 c1; b2 c2; b3 c3];
    K_e = (B * B') / (4 * area); 
    
    %% Load Vector
    xc = mean(xe); yc = mean(ye);
    f_val = f(xc, yc);
    b_e = f_val * area / 3 * [1; 1; 1];
    
    for i = 1:3
        for j = 1:3
            I(end+1) = nodes(i);
            J(end+1) = nodes(j);
            V(end+1) = K_e(i,j);
        end
        b(nodes(i)) = b(nodes(i)) + b_e(i);
    end
end

A = sparse(I, J, V, N_nodes, N_nodes);

%% Boundary Conditions
fprintf('  Applying Dirichlet boundary conditions...\n');
boundary_nodes = [1:nx, (nx*(ny-1)+1):N_nodes, 1:nx:N_nodes, nx:nx:N_nodes];
boundary_nodes = unique(boundary_nodes);

for k = boundary_nodes
    A(k, :) = 0;
    A(k, k) = 1;
    b(k) = g(x(k), y(k));
end

%% Solve System
fprintf('  Solving linear system...\n');
u_vec = A \ b;
u = reshape(u_vec, ny, nx);
x = X;
y = Y;
fprintf('  Done.\n');
end
