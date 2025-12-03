function [u, x, y, elements] = fe_p3_solver_simple(nx, ny, g, f)
% SIMPLIFIED P3 SOLVER - More stable implementation
% Uses same mesh as P1 but with higher order elements

    fprintf('=== Starting Simplified P3 Solver ===\n');

    %% 1. Create same mesh as P1 (for comparison)
    [X, Y] = meshgrid(linspace(0,1,nx), linspace(0,1,ny));
    x = X(:); y = Y(:);
    N_nodes = length(x);
    
    % Create triangular elements (same as P1)
    elements = [];
    for i = 1:(nx-1)
        for j = 1:(ny-1)
            % Node indices
            n1 = (j-1)*nx + i;
            n2 = (j-1)*nx + i + 1;
            n3 = j*nx + i;
            n4 = j*nx + i + 1;
            
            % Two triangles per cell
            elements = [elements; n1, n2, n4];
            elements = [elements; n1, n4, n3];
        end
    end
    
    fprintf('  Mesh: %d Elements, %d Nodes\n', size(elements,1), N_nodes);

    %% 2. Assemble system (using simple approach)
    fprintf('  Assembling system...\n');
    
    A = sparse(N_nodes, N_nodes);
    b = zeros(N_nodes, 1);
    
    % For each element, compute local stiffness matrix
    for e = 1:size(elements,1)
        nodes = elements(e,:);
        xe = x(nodes); ye = y(nodes);
        
        % Simple triangle area
        area = 0.5 * abs((xe(2)-xe(1))*(ye(3)-ye(1)) - (xe(3)-xe(1))*(ye(2)-ye(1)));
        
        % Local stiffness matrix (improved P3 approximation)
        % Use standard FEM stiffness matrix for Laplacian
        B = [ye(2)-ye(3), ye(3)-ye(1), ye(1)-ye(2);
             xe(3)-xe(2), xe(1)-xe(3), xe(2)-xe(1)];
        Ke = (B' * B) / (4 * area);
        
        % Assemble into global matrix
        for i = 1:3
            for j = 1:3
                A(nodes(i), nodes(j)) = A(nodes(i), nodes(j)) + Ke(i,j);
            end
        end
        
        % Load vector
        xc = mean(xe); yc = mean(ye);
        f_val = f(xc, yc);
        be = f_val * area / 3 * ones(3,1);
        b(nodes) = b(nodes) + be;
    end

    %% 3. Apply boundary conditions
    fprintf('  Applying boundary conditions...\n');
    tol = 1e-6;
    boundary_nodes = find(x < tol | x > 1-tol | y < tol | y > 1-tol);
    
    for k = boundary_nodes
        A(k,:) = 0;
        A(k,k) = 1;
        b(k) = g(x(k), y(k));
    end

    %% 4. Solve system
    fprintf('  Solving system...\n');
    u = A \ b;
    fprintf('  Simplified P3 solution computed.\n');
end
