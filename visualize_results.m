function visualize_results(u1, u3, x1, y1, ev1, x3, y3, ev3, u_exact, e1, e3)
    % VISUALIZE_RESULTS Generates two symmetric figures for P1 and P3.
    % Each figure contains 4 subplots: Numerical, Exact, Error, and Zoomed Mesh.
    
        fprintf('  Generating symmetric visualization (2 Figures)...\n');
    
        %% 1. 数据准备 (Data Prep)
        % 强制列向量 & 双精度
        x1 = double(x1(:)); y1 = double(y1(:)); u1 = double(u1(:));
        x3 = double(x3(:)); y3 = double(y3(:)); u3 = double(u3(:));
    
        % 计算精确解与误差
        u_exact_1 = u_exact(x1, y1);
        u_exact_3 = u_exact(x3, y3);
        err1 = abs(u_exact_1 - u1); % 取绝对值用于绘图
        err3 = abs(u_exact_3 - u3);
    
        % 重新三角化 (用于绘图)
        tri1 = delaunay(x1, y1);
        tri3 = delaunay(x3, y3);
    
        %% 2. 生成 P1 分析大图
        create_analysis_figure('P1 Linear Elements', tri1, x1, y1, u1, u_exact_1, err1, e1, 'P1_Analysis.png');
    
        %% 3. 生成 P3 分析大图
        create_analysis_figure('P3 Cubic Elements', tri3, x3, y3, u3, u_exact_3, err3, e3, 'P3_Analysis.png');
    
        fprintf('    Done. Saved P1_Analysis.png and P3_Analysis.png.\n');
    end
    
    function create_analysis_figure(label, tri, x, y, u_num, u_ex, u_err, l2_err, filename)
        % 通用绘图函数：生成 2x2 的标准分析图
        
        hFig = figure('Name', label, 'Position', [100, 100, 1200, 900], 'Color', 'w');
        set(hFig, 'Renderer', 'zbuffer'); % 防报错
    
        % --- 1. 数值解 (Top-Left) ---
        subplot(2, 2, 1);
        plot_surface(tri, x, y, u_num, 'Numerical Solution (u_h)');
        title('Numerical Solution', 'FontSize', 12, 'FontWeight', 'bold');
    
        % --- 2. 精确解 (Top-Right) ---
        subplot(2, 2, 2);
        plot_surface(tri, x, y, u_ex, 'Exact Solution (u^*)');
        title('Exact Solution', 'FontSize', 12, 'FontWeight', 'bold');
    
        % --- 3. 误差分布 (Bottom-Left) ---
        subplot(2, 2, 3);
        plot_surface(tri, x, y, u_err, 'Error |u^* - u_h|');
        title(sprintf('Error Distribution (L2: %.2e)', l2_err), 'FontSize', 12, 'FontWeight', 'bold');
        colormap(gca, 'jet'); % 误差图单独使用 Jet 色图
    
        % --- 4. 网格局部特写 (Bottom-Right) ---
        subplot(2, 2, 4);
        trimesh(tri, x, y, zeros(size(x)), 'EdgeColor', 'k', 'FaceColor', 'none', 'LineWidth', 0.5);
        view(2); axis square; grid on;
        
        % 局部放大设置 (只看左下角 0.25 x 0.25)
        zoom_limit = 0.25;
        xlim([0, zoom_limit]); ylim([0, zoom_limit]); 
        
        title(sprintf('Mesh Structure (Zoomed 0-%.2f)', zoom_limit), 'FontSize', 12, 'FontWeight', 'bold');
        xlabel('x'); ylabel('y');
        subtitle(sprintf('Total Nodes: %d', length(x)));
    
        % --- 总标题 ---
        sgtitle([label ' Analysis Report'], 'FontSize', 16, 'FontWeight', 'bold');
    
        % 保存
        saveas(hFig, filename);
    end
    
    function plot_surface(tri, x, y, z, z_label)
        % 辅助函数：绘制平滑曲面
        trisurf(tri, x, y, z, 'EdgeColor', 'none', 'FaceColor', 'interp');
        xlabel('x'); ylabel('y'); zlabel(z_label);
        view(3); axis square; axis tight;
        grid on; box on;
        camlight headlight; lighting phong;
        colorbar; 
    end