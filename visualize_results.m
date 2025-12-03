function visualize_results(u1, u3, x1, y1, ev1, x3, y3, ev3, u_exact, e1, e3)
fprintf('  Generating 3D visualization...\n');

% Data cleaning
x1 = double(x1(:)); y1 = double(y1(:)); u1 = double(u1(:));
x3 = double(x3(:)); y3 = double(y3(:)); u3 = double(u3(:));

% Compute exact solution and error
u_exact_1 = u_exact(x1, y1);
u_exact_3 = u_exact(x3, y3);
err1 = u_exact_1 - u1;
err3 = u_exact_3 - u3;

% Prepare triangulation
tri1 = delaunay(x1, y1);
tri3 = delaunay(x3, y3);

% Plot P1 and P3 results
plot_3d_comparison('P1', tri1, x1, y1, u1, u_exact_1, err1, e1);
plot_3d_comparison('P3', tri3, x3, y3, u3, u_exact_3, err3, e3);

fprintf('    Done. Generated 2 figures.\n');
end

function plot_3d_comparison(label, tri, x, y, u_num, u_ex, u_err, l2_err)
hFig = figure('Name', [label ' Finite Element Analysis'], ...
              'Position', [100, 100, 1200, 900], ... % 4:3 ratio
              'Color', 'w');
set(hFig, 'Renderer', 'zbuffer');

% Subplot 1: Numerical Solution
subplot(1, 3, 1);
trisurf(tri, x, y, u_num, 'EdgeColor', 'none', 'FaceColor', 'interp');
title([label ' Numerical Solution']);
xlabel('x'); ylabel('y'); zlabel('u_h');
view(3);
axis square;
grid on; box on;
colorbar;
colormap jet;

% Subplot 2: Exact Solution
subplot(1, 3, 2);
trisurf(tri, x, y, u_ex, 'EdgeColor', 'none', 'FaceColor', 'interp');
title('Exact Solution');
xlabel('x'); ylabel('y'); zlabel('u^*');
view(3);
axis square;
grid on; box on;
colorbar;

% Subplot 3: Error
subplot(1, 3, 3);
trisurf(tri, x, y, u_err, 'EdgeColor', 'none', 'FaceColor', 'interp');
title(sprintf('%s Error (L2: %.2e)', label, l2_err));
xlabel('x'); ylabel('y'); zlabel('Error');
view(3);
axis square;
grid on; box on;
colorbar;

% Save figure
filename = sprintf('%s_3d_analysis.png', label);
saveas(hFig, filename);
end
