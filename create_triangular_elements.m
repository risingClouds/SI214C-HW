function elements = create_triangular_elements(nx, ny)
%% Create Triangular Elements
elements = [];

for i = 1:(nx-1)
    for j = 1:(ny-1)
        n1 = (j-1)*nx + i;
        n2 = (j-1)*nx + i + 1;
        n3 = j*nx + i;
        n4 = j*nx + i + 1;
        
        x1 = (i-1)/(nx-1); y1 = (j-1)/(ny-1);
        x2 = i/(nx-1);       y2 = (j-1)/(ny-1);
        x4 = i/(nx-1);       y4 = j/(ny-1);
        
        elements = [elements; n1, n2, n4, x1, y1, x2, y2, x4, y4];
        
        x3 = (i-1)/(nx-1); y3 = j/(ny-1);
        
        elements = [elements; n1, n4, n3, x1, y1, x4, y4, x3, y3];
    end
end

fprintf('    Created %d triangular elements\n', size(elements, 1));
end
