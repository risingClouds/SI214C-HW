% Create triangular elements for uniform grid
% For nx x ny grid, creates 2*(nx-1)*(ny-1) triangular elements

function elements = create_triangular_elements(nx, ny)
% INPUTS:
%   nx, ny - grid dimensions
%
% OUTPUTS:
%   elements - matrix where each row contains:
%             [node1, node2, node3, x1, y1, x2, y2, x3, y3]

elements = [];

% For each grid cell, create two triangles
for i = 1:(nx-1)
    for j = 1:(ny-1)
        % Global node indices for corners of cell (i,j)
        n1 = (j-1)*nx + i;       % bottom-left
        n2 = (j-1)*nx + i + 1;   % bottom-right
        n3 = j*nx + i;           % top-left
        n4 = j*nx + i + 1;       % top-right
        
        % Triangle 1: (n1, n2, n4) - diagonal from n1 to n4
        x1 = (i-1)/(nx-1); y1 = (j-1)/(ny-1);  % coordinates of n1
        x2 = i/(nx-1);       y2 = (j-1)/(ny-1);  % coordinates of n2
        x4 = i/(nx-1);       y4 = j/(ny-1);      % coordinates of n4
        
        elements = [elements; n1, n2, n4, x1, y1, x2, y2, x4, y4];
        
        % Triangle 2: (n1, n4, n3) - diagonal from n1 to n4
        x3 = (i-1)/(nx-1); y3 = j/(ny-1);        % coordinates of n3
        
        elements = [elements; n1, n4, n3, x1, y1, x4, y4, x3, y3];
    end
end

fprintf('    Created %d triangular elements\n', size(elements, 1));
end
