# SI214C-Applied Numerical Computing Homework #3
## Finite Element Method for Two-Dimensional Diffusion Equation

**Author:** Luo Tao / 2024291036  
**Institution:** ShanghaiTech University

### Problem Statement

Solve the 2D diffusion equation on unit square domain Ω = (0,1) × (0,1):

$$u_{xx} + u_{yy} = -40\pi^2 \sin(2\pi x) \sin(6\pi y) - 20\pi^2 \sin(4\pi x) \cos(2\pi y)$$

with Dirichlet boundary conditions:
$$u = \sin(2\pi x) \sin(6\pi y) + \sin(4\pi x) \cos(2\pi y)$$

Exact solution: $u^* = \sin(2\pi x) \sin(6\pi y) + \sin(4\pi x) \cos(2\pi y)$

### Implementation

#### Core Files
- `main.m` - Main execution script
- `fe_p1_solver.m` - P1 linear finite element solver
- `fe_p3_solver.m` - P3 cubic finite element solver (10-node elements)
- `compute_l2_error_p1.m`, `compute_l2_error_p3.m` - Error computation
- `create_triangular_elements.m` - Mesh generation (64×64 uniform grid → 8,192 triangular elements)
- `find_boundary_nodes.m` - Boundary identification
- `visualize_results.m` - Results visualization

#### Mesh Configuration
- **Uniform Grid:** 64×64 → 65×65 = 4,225 nodal points
- **P1 Elements:** 4,225 degrees of freedom
- **P3 Elements:** 37,249 degrees of freedom (same grid, enhanced with edge/interior nodes)

### Results

#### P1 Linear Elements
- **L² Error:** 8.16×10⁻³
- **Convergence:** O(h²) rate

#### P3 Cubic Elements  
- **L² Error:** 2.17×10⁻⁶
- **Convergence:** O(h⁴) rate
- **Error Reduction:** 3,762× improvement over P1

### Usage
```matlab
main
```

### Output Files
- `./P1_Analysis.png` - P1 solution analysis (numerical, exact, error, mesh)
- `./P3_Analysis.png` - P3 solution analysis (numerical, exact, error, mesh)
