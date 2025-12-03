function [u, x, y] = fe_p1_solver(nx, ny, g, f)
% INPUTS:
%   nx, ny - uniform grid dimensions
%   g      - boundary condition function handle
%   f      - source term function handle

    %% 1. Mesh Generation
    x_vec = linspace(0, 1, nx);
    y_vec = linspace(0, 1, ny);
    [X, Y] = meshgrid(x_vec, y_vec);
    
    % Flatten coordinates for easier indexing
    x = X(:); 
    y = Y(:);
    N_nodes = nx * ny;
    
    fprintf('  P1 FE mesh: %d nodes\n', N_nodes);

    %% 2. System Assembly
    % We use the triplet method for sparse matrix (much faster than A(i,j)=...)
    I = []; J = []; V = []; % Stiffness matrix triplets
    b = zeros(N_nodes, 1);
    
    elements = create_triangular_elements(nx, ny);
    
    fprintf('  Assembling Stiffness Matrix (Laplacian)...\n');
    
    for e = 1:size(elements, 1)
        % Element node indices
        nodes = elements(e, 1:3);
        
        % Coordinates of the 3 vertices
        xe = x(nodes);
        ye = y(nodes);
        
        % --- STIFFNESS MATRIX CALCULATION (The Correction) ---
        % 1. Compute gradients of basis functions
        % Matrix B contains [1 x1 y1; 1 x2 y2; 1 x3 y3]
        % The gradients are constant for P1 elements.
        
        % b_i = y_j - y_m
        b1 = ye(2) - ye(3); 
        b2 = ye(3) - ye(1); 
        b3 = ye(1) - ye(2);
        
        % c_i = x_m - x_j
        c1 = xe(3) - xe(2); 
        c2 = xe(1) - xe(3); 
        c3 = xe(2) - xe(1);
        
        % Element Area
        area = 0.5 * abs(xe(1)*(ye(2)-ye(3)) + xe(2)*(ye(3)-ye(1)) + xe(3)*(ye(1)-ye(2)));
        
        % Local Stiffness Matrix K_e = (grad_phi_i * grad_phi_j) * Area
        % gradients are: [b1 c1; b2 c2; b3 c3] / (2*Area)
        B = [b1 c1; b2 c2; b3 c3];
        K_e = (B * B') / (4 * area); 
        
        % --- LOAD VECTOR ---
        % Centroid quadrature for f
        xc = mean(xe); yc = mean(ye);
        f_val = f(xc, yc);
        b_e = f_val * area / 3 * [1; 1; 1];
        
        % Store triplets for sparse matrix
        for i = 1:3
            for j = 1:3
                I(end+1) = nodes(i);
                J(end+1) = nodes(j);
                V(end+1) = K_e(i,j);
            end
            b(nodes(i)) = b(nodes(i)) + b_e(i);
        end
    end
    
    % Create global sparse matrix
    A = sparse(I, J, V, N_nodes, N_nodes);

    %% 3. Boundary Conditions
    fprintf('  Applying Dirichlet boundary conditions...\n');
    
    % Identify Boundary Nodes
    boundary_nodes = [1:nx, ...                  % Bottom
                      (nx*(ny-1)+1):N_nodes, ... % Top
                      1:nx:N_nodes, ...          % Left
                      nx:nx:N_nodes];            % Right
    boundary_nodes = unique(boundary_nodes);
    
    % Method: Modify A and b (Identity row method)
    % For boundary node k: set Row k of A to [0...0 1 0...0] and b(k) = g_val
    for k = boundary_nodes
        A(k, :) = 0;       % Zero out row
        A(k, k) = 1;       % Set diagonal to 1
        b(k) = g(x(k), y(k)); % Set RHS to boundary value
    end

    %% 4. Solve
    fprintf('  Solving linear system...\n');
    
    % SOLVE FULL SYSTEM
    % Note: We solve the full system because solving only interior nodes
    % requires subtracting A(interior,boundary)*u_boundary from the RHS first.
    % Solving the full matrix A \ b handles this automatically.
    u_vec = A \ b;
    
    % Reshape for plotting
    u = reshape(u_vec, ny, nx);
    x = X; % Return meshgrid format for surf
    y = Y;
    
    fprintf('  Done.\n');
end