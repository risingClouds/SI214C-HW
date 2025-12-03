% =============================================================================
% Boundary Node Identification for Rectangular Domain
% =============================================================================
% Identifies nodes on the boundary of Ω = [0,1]×[0,1] for Dirichlet conditions
% =============================================================================

function boundary_nodes = find_boundary_nodes(nx, ny)
% INPUTS:
%   nx, ny - grid dimensions (nx×ny nodes)
%
% OUTPUTS:
%   boundary_nodes - vector of node indices on domain boundary

N_nodes = nx * ny;
boundary_nodes = [];

% Bottom boundary: y = 0
bottom_nodes = 1:nx;
boundary_nodes = [boundary_nodes, bottom_nodes];

% Top boundary: y = 1
top_nodes = (ny-1)*nx + 1:ny*nx;
boundary_nodes = [boundary_nodes, top_nodes];

% Left boundary: x = 0 (excluding corners already counted)
left_nodes = nx + 1:nx:(ny-2)*nx + 1;
boundary_nodes = [boundary_nodes, left_nodes];

% Right boundary: x = 1 (excluding corners already counted)
right_nodes = 2*nx:nx:ny*nx;
boundary_nodes = [boundary_nodes, right_nodes];

% Sort and ensure uniqueness
boundary_nodes = sort(unique(boundary_nodes));
end
