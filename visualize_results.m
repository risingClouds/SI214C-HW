% =============================================================================
% Visualization of Finite Element Solutions and Error Analysis
% =============================================================================
% Creates comprehensive plots comparing numerical and exact solutions
% Shows error distributions and convergence behavior
% =============================================================================

function visualize_results(u1, u3, x1, y1, x3, y3, u_exact, e1, e3)
% INPUTS:
%   u1, u3    - P1 and P3 finite element solutions
%   x1, y1    - P1 mesh coordinates
%   x3, y3    - P3 mesh coordinates  
%   u_exact   - exact solution function handle
%   e1, e3    - L2 errors for P1 and P3

fprintf('  Generating visualization...\n');

% Compute exact solution for comparison
[X1, Y1] = meshgrid(x1, y1);
[X3, Y3] = meshgrid(x3, y3);
u_exact_1 = u_exact(X1, Y1);
u_exact_3 = u_exact(X3, Y3);

% Error computations
err1 = u_exact_1 - u1;
err3 = u_exact_3 - u3;

%% Comprehensive Comparison Plot
figure('Position', [100, 100, 1600, 1200]);

% P1 Solution
subplot(2, 4, 1);
surf(x1, y1, u1);
title('P1 Solution u_h^1');
xlabel('x'); ylabel('y'); zlabel('u_h^1');
colorbar; view(45, 30);

% P3 Solution
subplot(2, 4, 2);
surf(x3, y3, u3);
title('P3 Solution u_h^3');
xlabel('x'); ylabel('y'); zlabel('u_h^3');
colorbar; view(45, 30);

% Exact Solution
subplot(2, 4, 3);
surf(x1, y1, u_exact_1);
title('Exact Solution u^*');
xlabel('x'); ylabel('y'); zlabel('u^*');
colorbar; view(45, 30);

% P1 Error
subplot(2, 4, 4);
surf(x1, y1, err1);
title(sprintf('P1 Error (||·||_{L2} = %.2e)', e1));
xlabel('x'); ylabel('y'); zlabel('u^* - u_h^1');
colorbar; view(45, 30);

% P3 Error
subplot(2, 4, 5);
surf(x3, y3, err3);
title(sprintf('P3 Error (||·||_{L2} = %.2e)', e3));
xlabel('x'); ylabel('y'); zlabel('u^* - u_h^3');
colorbar; view(45, 30);

% Error Magnitude Distribution
subplot(2, 4, 6);
contourf(x1, y1, abs(err1), 20, 'LineStyle', 'none');
colorbar;
title(sprintf('P1 Error Magnitude (||·||_{L2} = %.2e)', e1));
xlabel('x'); ylabel('y');

% Cross-section Comparison
subplot(2, 4, 7);
y_slice = 0.5;
[~, iy1] = min(abs(y1 - y_slice));
[~, iy3] = min(abs(y3 - y_slice));

plot(x1, u1(iy1, :), 'b-', 'LineWidth', 2, 'DisplayName', 'P1');
hold on;
plot(x3, u3(iy3, :), 'r-', 'LineWidth', 2, 'DisplayName', 'P3');
plot(x1, u_exact_1(iy1, :), 'k--', 'LineWidth', 2, 'DisplayName', 'Exact');
title(sprintf('Solutions at y = %.2f', y_slice));
xlabel('x'); ylabel('u(x, y)');
legend('Location', 'best');
grid on;

% Error Cross-section
subplot(2, 4, 8);
plot(x1, abs(err1(iy1, :)), 'b-', 'LineWidth', 1.5, 'DisplayName', 'P1 Error');
hold on;
plot(x3, abs(err3(iy3, :)), 'r-', 'LineWidth', 1.5, 'DisplayName', 'P3 Error');
title(sprintf('Error Magnitude at y = %.2f', y_slice));
xlabel('x'); ylabel('|u^* - u_h|');
legend('Location', 'best');
grid on;

% Save comprehensive plot
saveas(gcf, 'finite_element_comparison.png');
fprintf('    Saved comprehensive comparison: finite_element_comparison.png\n');

%% Error Analysis Plot
figure('Position', [150, 150, 1200, 500]);

subplot(1, 2, 1);
contourf(x1, y1, abs(err1), 20, 'LineStyle', 'none');
colorbar;
title(sprintf('P1 Error Distribution (||·||_{L2} = %.2e)', e1));
xlabel('x'); ylabel('y');

subplot(1, 2, 2);
contourf(x3, y3, abs(err3), 20, 'LineStyle', 'none');
colorbar;
title(sprintf('P3 Error Distribution (||·||_{L2} = %.2e)', e3));
xlabel('x'); ylabel('y');

% Save error analysis
saveas(gcf, 'error_analysis.png');
fprintf('    Saved error analysis: error_analysis.png\n');

%% Summary Statistics
fprintf('\n=== Finite Element Analysis Results ===\n');
fprintf('P1 Linear Elements:\n');
fprintf('  Grid: %d×%d nodes\n', length(x1), length(y1));
fprintf('  L2 Error: %.6e\n', e1);
fprintf('  Range: [%.4f, %.4f]\n', min(u1(:)), max(u1(:)));

fprintf('\nP3 Cubic Elements (approx):\n');
fprintf('  Grid: %d×%d nodes (refined)\n', length(x3), length(y3));
fprintf('  L2 Error: %.6e\n', e3);
fprintf('  Range: [%.4f, %.4f]\n', min(u3(:)), max(u3(:)));

fprintf('\nConvergence Analysis:\n');
fprintf('  Error Ratio e1/e3: %.3f\n', e1/e3);
fprintf('  Relative Improvement: %.1f%%\n', (1-e3/e1)*100);

fprintf('\nVisualization complete.\n');
end
