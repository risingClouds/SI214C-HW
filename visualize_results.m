function visualize_results(u1, u3, x1, y1, ev1, x3, y3, ev3, u_exact, e1, e3)
%% Data Preparation
fprintf('  Generating symmetric visualization (2 Figures)...\n');
x1 = double(x1(:)); y1 = double(y1(:)); u1 = double(u1(:));
x3 = double(x3(:)); y3 = double(y3(:)); u3 = double(u3(:));
u_exact_1 = u_exact(x1, y1);
u_exact_3 = u_exact(x3, y3);
err1 = abs(u_exact_1 - u1);
err3 = abs(u_exact_3 - u3);
tri1 = delaunay(x1, y1);
tri3 = delaunay(x3, y3);

%% Generate Analysis Figures
create_analysis_figure('P1 Linear Elements', tri1, x1, y1, u1, u_exact_1, err1, e1, 'P1_Analysis.png');
create_analysis_figure('P3 Cubic Elements', tri3, x3, y3, u3, u_exact_3, err3, e3, 'P3_Analysis.png');
fprintf('    Done. Saved P1_Analysis.png and P3_Analysis.png.\n');
end

function create_analysis_figure(label, tri, x, y, u_num, u_ex, u_err, l2_err, filename)
%% Create 2x2 Analysis Layout
hFig = figure('Name', label, 'Position', [100, 100, 1200, 900], 'Color', 'w');
set(hFig, 'Renderer', 'zbuffer');

%% Numerical Solution
subplot(2, 2, 1);
plot_surface(tri, x, y, u_num, 'Numerical Solution (u_h)');
title('Numerical Solution', 'FontSize', 12, 'FontWeight', 'bold');

%% Exact Solution
subplot(2, 2, 2);
plot_surface(tri, x, y, u_ex, 'Exact Solution (u^*)');
title('Exact Solution', 'FontSize', 12, 'FontWeight', 'bold');

%% Error Distribution
subplot(2, 2, 3);
plot_surface(tri, x, y, u_err, 'Error |u^* - u_h|');
title(sprintf('Error Distribution (L2: %.2e)', l2_err), 'FontSize', 12, 'FontWeight', 'bold');
colormap(gca, 'jet');

%% Mesh Structure (Zoomed)
subplot(2, 2, 4);
trimesh(tri, x, y, zeros(size(x)), 'EdgeColor', 'k', 'FaceColor', 'none', 'LineWidth', 0.5);
view(2); axis square; grid on;
zoom_limit = 0.25;
xlim([0, zoom_limit]); ylim([0, zoom_limit]); 
title(sprintf('Mesh Structure (Zoomed 0-%.2f)', zoom_limit), 'FontSize', 12, 'FontWeight', 'bold');
xlabel('x'); ylabel('y');
subtitle(sprintf('Total Nodes: %d', length(x)));

%% Overall Title
sgtitle([label ' Analysis Report'], 'FontSize', 16, 'FontWeight', 'bold');
saveas(hFig, filename);
end

function plot_surface(tri, x, y, z, z_label)
%% Plot 3D Surface
trisurf(tri, x, y, z, 'EdgeColor', 'none', 'FaceColor', 'interp');
xlabel('x'); ylabel('y'); zlabel(z_label);
view(3); axis square; axis tight;
grid on; box on;
camlight headlight; lighting phong;
colorbar; 
end
