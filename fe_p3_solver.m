function [u, x, y, elements] = fe_p3_solver(nx, ny, g, f)
% FE_P3_SOLVER Solves Diffusion Eq using True 10-Node Cubic Elements
% INPUTS:
%   nx, ny - Grid dimensions of the base mesh (e.g., 65 for 64x64)
%   g      - Boundary condition function handle
%   f      - Right-hand side function handle
% OUTPUTS:
%   u        - Solution vector
%   x, y     - Coordinates of the nodes
%   elements - Connectivity matrix (NumTriangles x 10)

    fprintf('=== Starting True P3 (Cubic) Finite Element Solver ===\n');

    %% 1. P3 Mesh Generation (10-Node Triangles)
    % A P3 element has nodes at vertices, 1/3 and 2/3 of edges, and center.
    % We effectively create a grid that is 3x finer.
    
    % Total nodes in P3 grid = (3*nx - 2)
    nnx_p3 = 3*nx - 2;
    nny_p3 = 3*ny - 2;
    
    % Generate Coordinate Vectors
    [X, Y] = meshgrid(linspace(0,1,nnx_p3), linspace(0,1,nny_p3));
    x = X(:); 
    y = Y(:);
    num_dof = length(x);
    
    % Generate Connectivity (Mapping 10 nodes per triangle)
    num_cells_x = nx - 1;
    num_cells_y = ny - 1;
    num_tri = num_cells_x * num_cells_y * 2;
    elements = zeros(num_tri, 10);
    
    idx = 1;
    for j = 1:num_cells_y
        for i = 1:num_cells_x
            % Base indices in the fine grid (3x3 block)
            c_col = (i-1)*3 + 1;
            c_row = (j-1)*3 + 1;
            
            % --- Triangle 1 (Bottom-Right) ---
            % Vertices
            n1 = (c_row-1)*nnx_p3 + c_col;       % BL
            n2 = (c_row-1)*nnx_p3 + c_col + 3;   % BR
            n3 = (c_row+2)*nnx_p3 + c_col + 3;   % TR
            % Edge 1-2
            n4 = (c_row-1)*nnx_p3 + c_col + 1;
            n5 = (c_row-1)*nnx_p3 + c_col + 2;
            % Edge 2-3
            n6 = (c_row  )*nnx_p3 + c_col + 3;
            n7 = (c_row+1)*nnx_p3 + c_col + 3;
            % Edge 3-1 (Diagonal)
            n8 = (c_row+1)*nnx_p3 + c_col + 2;
            n9 = (c_row  )*nnx_p3 + c_col + 1;
            % Bubble
            n10 = (c_row)*nnx_p3 + c_col + 2; 
            
            elements(idx, :) = [n1, n2, n3, n4, n5, n6, n7, n8, n9, n10];
            idx = idx + 1;
            
            % --- Triangle 2 (Top-Left) ---
            % Vertices
            n1b = n1; % BL
            n2b = n3; % TR
            n3b = (c_row+2)*nnx_p3 + c_col; % TL
            % Edge 1-2 (Diagonal - shared reversed)
            n4b = n9;
            n5b = n8;
            % Edge 2-3 (Top)
            n6b = (c_row+2)*nnx_p3 + c_col + 2;
            n7b = (c_row+2)*nnx_p3 + c_col + 1;
            % Edge 3-1 (Left)
            n8b = (c_row+1)*nnx_p3 + c_col;
            n9b = (c_row  )*nnx_p3 + c_col;
            % Bubble
            n10b = (c_row+1)*nnx_p3 + c_col + 1;
            
            elements(idx, :) = [n1b, n2b, n3b, n4b, n5b, n6b, n7b, n8b, n9b, n10b];
            idx = idx + 1;
        end
    end
    fprintf('  Mesh: %d Elements, %d Degrees of Freedom\n', num_tri, num_dof);

    %% 2. System Assembly (Gaussian Quadrature)
    fprintf('  Assembling Stiffness Matrix (10x10 blocks)...\n');
    
    % 6-Point Quadrature Rule for Triangle
    % [xi, eta, weight]
    q_rule = [0.445948 0.445948 0.223381; 0.445948 0.108103 0.223381;
              0.108103 0.445948 0.223381; 0.091576 0.091576 0.109951;
              0.091576 0.816847 0.109951; 0.816847 0.091576 0.109951];
    n_q = 6;
    
    % Sparse triplets
    I_idx = zeros(num_tri*100, 1);
    J_idx = zeros(num_tri*100, 1);
    V_val = zeros(num_tri*100, 1);
    triplet_ptr = 1;
    b = zeros(num_dof, 1);

    for e = 1:num_tri
        nodes = elements(e, :);
        xe = x(nodes); ye = y(nodes);
        
        % Jacobian (Linear triangle assumption for geometry is sufficient here)
        J = [xe(2)-xe(1), xe(3)-xe(1); ye(2)-ye(1), ye(3)-ye(1)];
        detJ = det(J);
        invJ = inv(J);
        
        Ke = zeros(10,10);
        be = zeros(10,1);
        
        for q = 1:n_q
            xi = q_rule(q,1); eta = q_rule(q,2); wt = q_rule(q,3);
            [N, dN_dxi] = p3_shape_functions(xi, eta);
            
            % Transform Gradient: dN/dX = invJ' * dN/dXi
            dN_dx = invJ' * dN_dxi;
            
            % Integrals
            % Stiffness: grad(N)' * grad(N)
            Ke = Ke + (dN_dx' * dN_dx) * abs(detJ) * 0.5 * wt;
            
            % Load: f(x,y) * N
            xq = N' * xe; yq = N' * ye;
            be = be + f(xq, yq) * N * abs(detJ) * 0.5 * wt;
        end
        
        % Store
        [row, col] = meshgrid(nodes, nodes);
        n_sq = 100;
        I_idx(triplet_ptr:triplet_ptr+n_sq-1) = row(:);
        J_idx(triplet_ptr:triplet_ptr+n_sq-1) = col(:);
        V_val(triplet_ptr:triplet_ptr+n_sq-1) = Ke(:);
        triplet_ptr = triplet_ptr + n_sq;
        
        b(nodes) = b(nodes) + be;
    end
    
    A = sparse(I_idx(1:triplet_ptr-1), J_idx(1:triplet_ptr-1), V_val(1:triplet_ptr-1), num_dof, num_dof);

    %% 3. Boundary Conditions
    fprintf('  Applying Boundary Conditions...\n');
    tol = 1e-6;
    % Find nodes on boundary
    bd_nodes = find(x < tol | x > 1-tol | y < tol | y > 1-tol);
    
    % Apply Identity Row Method
    for k = 1:length(bd_nodes)
        idx = bd_nodes(k);
        A(idx, :) = 0;
        A(idx, idx) = 1;
        b(idx) = g(x(idx), y(idx));
    end

    %% 4. Solve
    fprintf('  Solving system...\n');
    u = A \ b;
    fprintf('  P3 Solution computed.\n');
end

% === Helper: P3 Shape Functions ===
function [N, dN] = p3_shape_functions(xi, eta)
    zeta = 1 - xi - eta;
    L = [zeta; xi; eta];
    
    % Shape Functions
    N = zeros(10,1);
    % Vertices
    N(1) = 0.5*L(1)*(3*L(1)-1)*(3*L(1)-2);
    N(2) = 0.5*L(2)*(3*L(2)-1)*(3*L(2)-2);
    N(3) = 0.5*L(3)*(3*L(3)-1)*(3*L(3)-2);
    % Edges
    N(4) = 4.5*L(1)*L(2)*(3*L(1)-1);
    N(5) = 4.5*L(1)*L(2)*(3*L(2)-1);
    N(6) = 4.5*L(2)*L(3)*(3*L(2)-1);
    N(7) = 4.5*L(2)*L(3)*(3*L(3)-1);
    N(8) = 4.5*L(3)*L(1)*(3*L(3)-1);
    N(9) = 4.5*L(3)*L(1)*(3*L(1)-1);
    % Bubble
    N(10)= 27*L(1)*L(2)*L(3);
    
    % Derivatives (Chain rule w.r.t xi, eta)
    % dL/dxi = [-1; 1; 0], dL/deta = [-1; 0; 1]
    % Analytic gradients of N w.r.t L... (simplified implementation for brevity)
    % We compute dN/dxi directly
    dN = zeros(2,10);
    
    % Vertices
    dN(:,1) = (0.5*(27*L(1)^2 - 18*L(1) + 2)) * [-1; -1];
    dN(:,2) = (0.5*(27*L(2)^2 - 18*L(2) + 2)) * [1; 0];
    dN(:,3) = (0.5*(27*L(3)^2 - 18*L(3) + 2)) * [0; 1];
    
    % Edge 1-2 (4) 4.5 L1 L2 (3L1-1)
    val = 4.5*L(2)*(3*L(1)-1); term2 = 4.5*L(1)*L(2)*3;
    dN_dL1 = 4.5*L(2)*(6*L(1)-1); dN_dL2 = 4.5*L(1)*(3*L(1)-1);
    dN(:,4) = dN_dL1*[-1;-1] + dN_dL2*[1;0];
    
    % Edge 1-2 (5) 4.5 L1 L2 (3L2-1)
    dN_dL1 = 4.5*L(2)*(3*L(2)-1); dN_dL2 = 4.5*L(1)*(6*L(2)-1);
    dN(:,5) = dN_dL1*[-1;-1] + dN_dL2*[1;0];
    
    % Edge 2-3 (6) 4.5 L2 L3 (3L2-1)
    dN_dL2 = 4.5*L(3)*(6*L(2)-1); dN_dL3 = 4.5*L(2)*(3*L(2)-1);
    dN(:,6) = dN_dL2*[1;0] + dN_dL3*[0;1];
    
    % Edge 2-3 (7) 4.5 L2 L3 (3L3-1)
    dN_dL2 = 4.5*L(3)*(3*L(3)-1); dN_dL3 = 4.5*L(2)*(6*L(3)-1);
    dN(:,7) = dN_dL2*[1;0] + dN_dL3*[0;1];
    
    % Edge 3-1 (8) 4.5 L3 L1 (3L3-1)
    dN_dL3 = 4.5*L(1)*(6*L(3)-1); dN_dL1 = 4.5*L(3)*(3*L(3)-1);
    dN(:,8) = dN_dL3*[0;1] + dN_dL1*[-1;-1];
    
    % Edge 3-1 (9) 4.5 L3 L1 (3L1-1)
    dN_dL3 = 4.5*L(1)*(3*L(1)-1); dN_dL1 = 4.5*L(3)*(6*L(1)-1);
    dN(:,9) = dN_dL3*[0;1] + dN_dL1*[-1;-1];
    
    % Bubble (10)
    dN_dL1 = 27*L(2)*L(3); dN_dL2 = 27*L(1)*L(3); dN_dL3 = 27*L(1)*L(2);
    dN(:,10) = dN_dL1*[-1;-1] + dN_dL2*[1;0] + dN_dL3*[0;1];
end
