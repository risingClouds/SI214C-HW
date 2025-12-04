function boundary_nodes = find_boundary_nodes(nx, ny)
%% Boundary Node Identification
N_nodes = nx * ny;
boundary_nodes = [];

bottom_nodes = 1:nx;
boundary_nodes = [boundary_nodes, bottom_nodes];

top_nodes = (ny-1)*nx + 1:ny*nx;
boundary_nodes = [boundary_nodes, top_nodes];

left_nodes = nx + 1:nx:(ny-2)*nx + 1;
boundary_nodes = [boundary_nodes, left_nodes];

right_nodes = 2*nx:nx:ny*nx;
boundary_nodes = [boundary_nodes, right_nodes];

boundary_nodes = sort(unique(boundary_nodes));
end
