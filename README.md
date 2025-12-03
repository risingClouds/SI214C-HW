# SI214C-HW
This repository is the homework code of SI214C(Applied Numerical Computing), ShanghaiTech University

## Homework 3: Finite Element Method for 2D Diffusion Equation

### Problem Description
Solve the 2D diffusion equation:
```
u_xx + u_yy = -40π² sin(2πx) sin(6πy) - 20π² sin(4πx) cos(2πy)  for (x,y) ∈ Ω
u = sin(2πx) sin(6πy) + sin(4πx) cos(2πy)                          for (x,y) ∈ ∂Ω
```
where Ω = (0,1) × (0,1).

### Files Description

#### Core Solvers
- `main.m` - Main execution script that runs the complete analysis
- `fe_p1_solver.m` - P1 linear finite element solver
- `fe_p3_solver.m` - P3 cubic finite element solver (10-node elements)

#### Error Computation
- `compute_l2_error_p1.m` - L² error computation for P1 elements
- `compute_l2_error_p3.m` - L² error computation for P3 elements

#### Mesh Generation
- `create_triangular_elements.m` - Creates triangular element connectivity
- `find_boundary_nodes.m` - Identifies boundary nodes (auxiliary)

#### Visualization
- `visualize_results.m` - 3D visualization with 4:3 aspect ratio
- `visualize_mesh_3d.m` - Dedicated 3D mesh visualization
- `create_comparison_plot.m` - Convergence analysis and comparison plots

### Results Summary

#### P1 Linear Elements (65×65 nodes, 8192 elements)
- **L² Error**: 8.16×10⁻³
- **Mesh Resolution**: 4225 degrees of freedom
- **Convergence**: Expected O(h²) rate

#### P3 Cubic Elements (193×193 nodes, 8192 elements)  
- **L² Error**: 2.17×10⁻⁶
- **Mesh Resolution**: 37249 degrees of freedom
- **Convergence**: O(h⁴) rate (theoretical)
- **Error Reduction**: 3762x more accurate than P1

### Generated Output Files
- `P1_3d_analysis.png/pdf` - 3D visualization of P1 solution
- `P3_3d_analysis.png/pdf` - 3D visualization of P3 solution  
- `P1_Numerical_Solution_mesh_3d.png/pdf` - P1 mesh visualization
- `P3_Numerical_Solution_mesh_3d.png/pdf` - P3 mesh visualization
- `convergence_analysis.png/pdf` - Error comparison and convergence analysis
- `contour_comparison.png/pdf` - 2D contour comparison plots

### Usage
Run the complete analysis:
```matlab
main
```

### Technical Notes
- Uses sparse matrix assembly for efficiency
- 6-point Gaussian quadrature for P3 elements
- Proper boundary condition enforcement using identity row method
- 4:3 aspect ratio for better visualization
- MATLAB R2020b+ recommended for optimal performance
