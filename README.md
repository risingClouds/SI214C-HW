# SI214C-HW

Numerical PDE homework for SI214C (Applied Numerical Computing, ShanghaiTech University). Three MATLAB scripts solve three problems and save figures.

## Problems

- Problem 1 (problem1.m): 2D heat equation on a unit square with a circular hole, solved by Peaceman–Rachford ADI. Output: `problem1_adi.png`.
- Problem 2 (problem2.m): 1D advection, solved by first‑order upwind. Output: `problem2_upwind.png`.
- Problem 3 (problem3.m): 1D advection, solved by Lax–Wendroff (second order). Output: `problem3_lw.png`.

## Run (MATLAB/Octave)

```matlab
run('problem1.m');  % -> problem1_adi.png
run('problem2.m');  % -> problem2_upwind.png
run('problem3.m');  % -> problem3_lw.png
```

Notes:
- Scripts are self‑contained; figures are written to the repo root.

## Layout

```
SI214C-HW/
├─ problem1.m
├─ problem2.m
├─ problem3.m
├─ problem1_adi.png
├─ problem2_upwind.png
├─ problem3_lw.png
└─ report/
   └─ index.qmd
```

## License

Coursework for educational use.
