function create_comparison_plot(e1, e3, u1, u3, x1, y1, x3, y3, u_exact)
% CREATE_COMPARISON_PLOT Creates comprehensive comparison plots
% This function generates additional analysis figures for the report

    fprintf('  Creating comparison analysis plots...\n');
    
    % Compute exact solutions for error analysis
    u_ex_1 = u_exact(x1, y1);
    u_ex_3 = u_exact(x3, y3);
    
    % Create convergence analysis figure
    hFig1 = figure('Name', 'Convergence Analysis', ...
                   'Position', [150, 150, 1200, 500], ...
                   'PaperPositionMode', 'manual', ...
                   'PaperPosition', [0, 0, 12, 5], ...
                   'PaperUnits', 'inches', ...
                   'Color', [0.95 0.95 0.95]);
    
    % Set font properties
    set(0, 'DefaultAxesFontSize', 12, 'DefaultAxesFontName', 'Arial', ...
        'DefaultTextFontSize', 14, 'DefaultTextFontName', 'Arial');
    
    % Subplot 1: L2 Error Comparison
    subplot(1, 3, 1);
    elements = {'P1 Linear', 'P3 Cubic'};
    errors = [e1, e3];
    colors = [0.2 0.4 0.8; 0.8 0.2 0.2];
    
    b = bar(errors, 'FaceColor', 'flat');
    b.CData = colors;
    set(gca, 'XTickLabel', elements);
    ylabel('L₂ Error', 'FontWeight', 'bold');
    title('L₂ Error Comparison', 'FontWeight', 'bold', 'FontSize', 14);
    grid on;
    box on;
    set(gca, 'YScale', 'log');
    
    % Add error reduction ratio text
    ratio = e1/e3;
    text(1.5, max(errors)*0.5, sprintf('Reduction: %.0fx', ratio), ...
         'HorizontalAlignment', 'center', 'FontSize', 12, 'FontWeight', 'bold', ...
         'BackgroundColor', [1 1 0.8], 'EdgeColor', [0.8 0.8 0]);
    
    % Subplot 2: Error Distribution
    subplot(1, 3, 2);
    err1 = u_ex_1 - u1;
    err3 = u_ex_3 - u3;
    
    histogram(err1, 50, 'FaceColor', [0.2 0.4 0.8], 'FaceAlpha', 0.7, ...
              'EdgeColor', 'none', 'DisplayName', 'P1 Error');
    hold on;
    histogram(err3, 50, 'FaceColor', [0.8 0.2 0.2], 'FaceAlpha', 0.7, ...
              'EdgeColor', 'none', 'DisplayName', 'P3 Error');
    xlabel('Error Value', 'FontWeight', 'bold');
    ylabel('Frequency', 'FontWeight', 'bold');
    title('Error Distribution', 'FontWeight', 'bold', 'FontSize', 14);
    legend('Location', 'best');
    grid on;
    box on;
    
    % Subplot 3: Convergence Rate Analysis
    subplot(1, 3, 3);
    % Theoretical convergence rates for smooth solutions
    % P1: O(h^2), P3: O(h^4) in L2 norm
    h_values = [1/64, 1/32, 1/16, 1/8, 1/4]; % Representative mesh sizes
    theoretical_p1 = h_values.^2;
    theoretical_p3 = h_values.^4;
    
    % Normalize to our actual results
    theoretical_p1 = theoretical_p1 / theoretical_p1(end) * e1;
    theoretical_p3 = theoretical_p3 / theoretical_p3(end) * e3;
    
    loglog(h_values, theoretical_p1, 'b-o', 'LineWidth', 2, 'MarkerSize', 8, ...
           'DisplayName', 'P1 Theoretical (O(h²))');
    hold on;
    loglog(h_values, theoretical_p3, 'r-s', 'LineWidth', 2, 'MarkerSize', 8, ...
           'DisplayName', 'P3 Theoretical (O(h⁴))');
    
    % Mark our actual computed points
    loglog(1/64, e1, 'bo', 'MarkerSize', 12, 'MarkerFaceColor', 'b', ...
           'DisplayName', 'P1 Computed');
    loglog(1/64, e3, 'rs', 'MarkerSize', 12, 'MarkerFaceColor', 'r', ...
           'DisplayName', 'P3 Computed');
    
    xlabel('Mesh Size (h)', 'FontWeight', 'bold');
    ylabel('L₂ Error', 'FontWeight', 'bold');
    title('Convergence Rates', 'FontWeight', 'bold', 'FontSize', 14);
    legend('Location', 'best');
    grid on;
    box on;
    
    % Add overall title
    sgtitle('Finite Element Method: Error Analysis and Convergence', ...
            'FontSize', 16, 'FontWeight', 'bold', 'Color', [0 0.2 0.5]);
    
    % Save convergence analysis
    saveas(hFig1, 'convergence_analysis.png');
    saveas(hFig1, 'convergence_analysis.pdf');
    fprintf('    Saved: convergence_analysis.png and convergence_analysis.pdf\n');
    
    % Create 2D contour comparison
    hFig2 = figure('Name', '2D Contour Comparison', ...
                   'Position', [200, 200, 1400, 600], ...
                   'PaperPositionMode', 'manual', ...
                   'PaperPosition', [0, 0, 14, 6], ...
                   'PaperUnits', 'inches', ...
                   'Color', [0.95 0.95 0.95]);
    
    % Reshape data for contour plotting
    if length(x1) == 65*65
        X1 = reshape(x1, 65, 65);
        Y1 = reshape(y1, 65, 65);
        U1 = reshape(u1, 65, 65);
        U_ex1 = reshape(u_ex_1, 65, 65);
    else
        % Handle if data is already in meshgrid format
        [X1, Y1] = meshgrid(linspace(0,1,65), linspace(0,1,65));
        U1 = reshape(u1, 65, 65);
        U_ex1 = reshape(u_ex_1, 65, 65);
    end
    
    % P1 Contour Plot
    subplot(2, 3, 1);
    contourf(X1, Y1, U1, 20, 'LineColor', 'none');
    title('P1 Numerical Solution', 'FontWeight', 'bold');
    xlabel('x'); ylabel('y');
    colorbar;
    axis equal;
    
    subplot(2, 3, 2);
    contourf(X1, Y1, U_ex1, 20, 'LineColor', 'none');
    title('Exact Solution', 'FontWeight', 'bold');
    xlabel('x'); ylabel('y');
    colorbar;
    axis equal;
    
    subplot(2, 3, 3);
    contourf(X1, Y1, U_ex1 - U1, 20, 'LineColor', 'none');
    title('P1 Error', 'FontWeight', 'bold');
    xlabel('x'); ylabel('y');
    colorbar;
    axis equal;
    
    % P3 Contour Plot (sample on coarser grid for visualization)
    nx_sample = 65; ny_sample = 65;
    [X3, Y3] = meshgrid(linspace(0,1,nx_sample), linspace(0,1,ny_sample));
    
    % Interpolate P3 solution to regular grid
    U3_grid = griddata(x3, y3, u3, X3, Y3, 'cubic');
    U_ex3_grid = u_exact(X3, Y3);
    
    subplot(2, 3, 4);
    contourf(X3, Y3, U3_grid, 20, 'LineColor', 'none');
    title('P3 Numerical Solution', 'FontWeight', 'bold');
    xlabel('x'); ylabel('y');
    colorbar;
    axis equal;
    
    subplot(2, 3, 5);
    contourf(X3, Y3, U_ex3_grid, 20, 'LineColor', 'none');
    title('Exact Solution', 'FontWeight', 'bold');
    xlabel('x'); ylabel('y');
    colorbar;
    axis equal;
    
    subplot(2, 3, 6);
    contourf(X3, Y3, U_ex3_grid - U3_grid, 20, 'LineColor', 'none');
    title('P3 Error', 'FontWeight', 'bold');
    xlabel('x'); ylabel('y');
    colorbar;
    axis equal;
    
    sgtitle('2D Contour Comparison: P1 vs P3 Elements', ...
            'FontSize', 16, 'FontWeight', 'bold', 'Color', [0 0.2 0.5]);
    
    % Save contour comparison
    saveas(hFig2, 'contour_comparison.png');
    saveas(hFig2, 'contour_comparison.pdf');
    fprintf('    Saved: contour_comparison.png and contour_comparison.pdf\n');
    
    fprintf('    Comparison plots generated successfully.\n');
end
