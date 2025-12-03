function visualize_results(u1, u3, x1, y1, ev1, x3, y3, ev3, u_exact, e1, e3)
fprintf('  Generating complete 3D visualization...\n');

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

% Create comprehensive 2x2 visualization
create_comprehensive_plot(tri1, tri3, x1, y1, x3, y3, u1, u3, u_exact_1, u_exact_3, err1, err3, e1, e3);

% Create detailed comparison figures
create_detailed_comparisons(tri1, tri3, x1, y1, x3, y3, u1, u3, u_exact_1, u_exact_3, err1, err3, e1, e3);

fprintf('    Done. Generated complete visualization.\n');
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

function create_comprehensive_plot(tri1, tri3, x1, y1, x3, y3, u1, u3, u_ex1, u_ex3, err1, err3, e1, e3)
% Create 2x2 subplot layout for comprehensive visualization
hFig = figure('Name', 'Complete FEM Analysis', ...
              'Position', [50, 50, 1600, 1200], ... % 4:3 ratio
              'PaperPositionMode', 'manual', ...
              'PaperPosition', [0, 0, 16, 12], ...
              'PaperUnits', 'inches', ...
              'Color', [0.95 0.95 0.95], ...
              'Renderer', 'opengl');

set(0, 'DefaultAxesFontSize', 10, 'DefaultAxesFontName', 'Arial', ...
    'DefaultTextFontSize', 12, 'DefaultTextFontName', 'Arial');

% Row 1: P1 Results (Comparison + Mesh)
subplot('Position', [0.05, 0.55, 0.4, 0.4]); % Left half, top row
trisurf(tri1, x1, y1, u1, 'EdgeColor', [0.2 0.2 0.2], 'FaceColor', 'interp', ...
         'FaceLighting', 'gouraud', 'AmbientStrength', 0.6, ...
         'EdgeAlpha', 0.3, 'LineWidth', 0.8);
title('P1 Numerical Solution', 'FontWeight', 'bold');
xlabel('x'); ylabel('y'); zlabel('u_h');
view([30, 30]);
axis equal;
grid on; box on;
colormap(parula);

subplot(2, 2, 3); % Column 3, row 1
trisurf(tri1, x1, y1, u1, 'EdgeColor', [0.2 0.2 0.2], 'FaceColor', 'interp', ...
         'FaceLighting', 'gouraud', 'AmbientStrength', 0.6, ...
         'EdgeAlpha', 0.9, 'LineWidth', 1.2);
title('P1 Mesh Structure', 'FontWeight', 'bold');
xlabel('x'); ylabel('y'); zlabel('u_h');
view([30, 30]);
axis equal;
grid on; box on;
cb1 = colorbar;
cb1.Label.String = 'u_h';
cb1.Label.FontWeight = 'bold';

% Row 2: P3 Results (Comparison + Mesh)
subplot('Position', [0.05, 0.05, 0.4, 0.4]); % Right half, bottom row
trisurf(tri3, x3, y3, u3, 'EdgeColor', [0.2 0.2 0.2], 'FaceColor', 'interp', ...
         'FaceLighting', 'gouraud', 'AmbientStrength', 0.6, ...
         'EdgeAlpha', 0.3, 'LineWidth', 0.8);
title('P3 Numerical Solution', 'FontWeight', 'bold');
xlabel('x'); ylabel('y'); zlabel('u_h');
view([30, 30]);
axis equal;
grid on; box on;
colormap(parula);

subplot('Position', [0.55, 0.05, 0.4, 0.4]); % Right half, bottom row
trisurf(tri3, x3, y3, u3, 'EdgeColor', [0.2 0.2 0.2], 'FaceColor', 'interp', ...
         'FaceLighting', 'gouraud', 'AmbientStrength', 0.6, ...
         'EdgeAlpha', 0.9, 'LineWidth', 1.2);
title('P3 Mesh Structure', 'FontWeight', 'bold');
xlabel('x'); ylabel('y'); zlabel('u_h');
view([30, 30]);
axis equal;
grid on; box on;
cb2 = colorbar;
cb2.Label.String = 'u_h';
cb2.Label.FontWeight = 'bold';

% Add overall title with error information
sgtitle(sprintf('FEM Analysis: P1 Error = %.2e, P3 Error = %.2e (Reduction: %.0fx)', ...
              e1, e3, e1/e3), ...
              'FontSize', 14, 'FontWeight', 'bold', 'Color', [0 0.2 0.5]);

% Add lighting
camlight;
lighting phong;

% Save figure
saveas(hFig, 'complete_fem_analysis.png');
saveas(hFig, 'complete_fem_analysis.pdf');
fprintf('    Saved: complete_fem_analysis.png and complete_fem_analysis.pdf\n');
end

function create_detailed_comparisons(tri1, tri3, x1, y1, x3, y3, u1, u3, u_ex1, u_ex3, err1, err3, e1, e3)
% Create detailed 1x3 comparison figures for P1 and P3

% P1 Detailed Comparison
hFig1 = figure('Name', 'P1 Detailed Analysis', ...
               'Position', [100, 100, 1200, 900], ...
               'PaperPositionMode', 'manual', ...
               'PaperPosition', [0, 0, 12, 9], ...
               'PaperUnits', 'inches', ...
               'Color', 'w');

% P1 Subplots
subplot(1, 3, 1);
trisurf(tri1, x1, y1, u1, 'EdgeColor', 'none', 'FaceColor', 'interp');
title('P1 Numerical Solution');
xlabel('x'); ylabel('y'); zlabel('u_h');
view(3);
axis square;
grid on; box on;
colorbar;
colormap(jet);

subplot(1, 3, 2);
trisurf(tri1, x1, y1, u_ex1, 'EdgeColor', 'none', 'FaceColor', 'interp');
title('Exact Solution');
xlabel('x'); ylabel('y'); zlabel('u^*');
view(3);
axis square;
grid on; box on;
colorbar;

subplot(1, 3, 3);
trisurf(tri1, x1, y1, err1, 'EdgeColor', 'none', 'FaceColor', 'interp');
title(sprintf('P1 Error (L2: %.2e)', e1));
xlabel('x'); ylabel('y'); zlabel('Error');
view(3);
axis square;
grid on; box on;
colorbar;

saveas(hFig1, 'P1_detailed_analysis.png');
saveas(hFig1, 'P1_detailed_analysis.pdf');

% P3 Detailed Comparison
hFig2 = figure('Name', 'P3 Detailed Analysis', ...
               'Position', [100, 100, 1200, 900], ...
               'PaperPositionMode', 'manual', ...
               'PaperPosition', [0, 0, 12, 9], ...
               'PaperUnits', 'inches', ...
               'Color', 'w');

% P3 Subplots
subplot(1, 3, 1);
trisurf(tri3, x3, y3, u3, 'EdgeColor', 'none', 'FaceColor', 'interp');
title('P3 Numerical Solution');
xlabel('x'); ylabel('y'); zlabel('u_h');
view(3);
axis square;
grid on; box on;
colorbar;
colormap(jet);

subplot(1, 3, 2);
trisurf(tri3, x3, y3, u_ex3, 'EdgeColor', 'none', 'FaceColor', 'interp');
title('Exact Solution');
xlabel('x'); ylabel('y'); zlabel('u^*');
view(3);
axis square;
grid on; box on;
colorbar;

subplot(1, 3, 3);
trisurf(tri3, x3, y3, err3, 'EdgeColor', 'none', 'FaceColor', 'interp');
title(sprintf('P3 Error (L2: %.2e)', e3));
xlabel('x'); ylabel('y'); zlabel('Error');
view(3);
axis square;
grid on; box on;
colorbar;

saveas(hFig2, 'P3_detailed_analysis.png');
saveas(hFig2, 'P3_detailed_analysis.pdf');

fprintf('    Saved: P1_detailed_analysis.png/pdf and P3_detailed_analysis.png/pdf\n');
end
