function visualize_mesh_3d(u, x, y, elements, title_str)
% VISUALIZE_MESH_3D Creates 3D mesh visualization of numerical solution
% Shows the finite element mesh structure with the solution values

    fprintf('  Creating 3D mesh visualization...\n');
    
    % Create triangulation for plotting
    tri = delaunay(x, y);
    
    % Create figure
    hFig = figure('Name', title_str, ...
                  'Position', [100, 100, 800, 600], ...
                  'PaperPositionMode', 'manual', ...
                  'PaperPosition', [0, 0, 8, 6], ...
                  'PaperUnits', 'inches', ...
                  'Color', [0.95 0.95 0.95], ...
                  'Renderer', 'opengl');
    
    % Set font properties
    set(0, 'DefaultAxesFontSize', 12, 'DefaultAxesFontName', 'Arial', ...
        'DefaultTextFontSize', 14, 'DefaultTextFontName', 'Arial');
    
    % Plot mesh with solution
    trisurf(tri, x, y, u, 'EdgeColor', [0.2 0.2 0.2], 'FaceColor', 'interp', ...
             'FaceLighting', 'gouraud', 'AmbientStrength', 0.6, ...
             'EdgeAlpha', 0.9, 'LineWidth', 1.2);
    
    % Add lighting
    camlight;
    lighting phong;
    
    % Labels and formatting
    title(title_str, 'FontWeight', 'bold', 'FontSize', 16);
    xlabel('x', 'FontWeight', 'bold');
    ylabel('y', 'FontWeight', 'bold');
    zlabel('Solution u_h', 'FontWeight', 'bold');
    
    % View and axis
    view([30, 30]);
    axis equal;
    grid on;
    box on;
    
    % Colorbar
    cb = colorbar;
    cb.Label.String = 'u_h';
    cb.Label.FontWeight = 'bold';
    colormap(parula);
    
    % Save figure
    filename = sprintf('%s_mesh_3d.png', strrep(title_str, ' ', '_'));
    saveas(hFig, filename);
    saveas(hFig, strrep(filename, '.png', '.pdf'));
    
    fprintf('    Saved: %s and %s\n', filename, strrep(filename, '.png', '.pdf'));
end
