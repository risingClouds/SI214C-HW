function visualize_results(u1, u3, x1, y1, ev1, x3, y3, ev3, u_exact, e1, e3)
% VISUALIZE_RESULTS Generates 3D comparison plots matching the user's style
% Creates two separate figures: one for P1 and one for P3.

    fprintf('  Generating 3D visualization...\n');

    %% 1. 数据清洗 (Data Cleaning)
    % 强制转为列向量
    x1 = double(x1(:)); y1 = double(y1(:)); u1 = double(u1(:));
    x3 = double(x3(:)); y3 = double(y3(:)); u3 = double(u3(:));

    %% 2. 计算精确解与误差
    u_exact_1 = u_exact(x1, y1);
    u_exact_3 = u_exact(x3, y3);

    err1 = u_exact_1 - u1;
    err3 = u_exact_3 - u3;

    %% 3. 为绘图准备三角网格 (Triangulation)
    % 重新生成 Delaunay 三角剖分，确保画图时不会因为 10 节点单元报错
    tri1 = delaunay(x1, y1);
    tri3 = delaunay(x3, y3);

    %% 4. 绘制 P1 结果 (Figure 1)
    plot_3d_comparison('P1', tri1, x1, y1, u1, u_exact_1, err1, e1);

    %% 5. 绘制 P3 结果 (Figure 2)
    plot_3d_comparison('P3', tri3, x3, y3, u3, u_exact_3, err3, e3);

    fprintf('    Done. Generated 2 figures.\n');
end

function plot_3d_comparison(label, tri, x, y, u_num, u_ex, u_err, l2_err)
    % 内部辅助函数：生成 1x3 的 3D 对比图
    
    hFig = figure('Name', [label ' Finite Element Analysis'], ...
                  'Position', [100, 100, 1500, 500], ... % 宽一点的窗口适应 1x3
                  'Color', 'w');
    set(hFig, 'Renderer', 'zbuffer'); % 修复 SceneNode 报错

    % --- Subplot 1: Numerical Solution ---
    subplot(1, 3, 1);
    trisurf(tri, x, y, u_num, 'EdgeColor', 'none', 'FaceColor', 'interp');
    title([label ' Numerical Solution']);
    xlabel('x'); ylabel('y'); zlabel('u_h');
    view(3);              % 切换到 3D 视角
    axis square;          % 坐标轴等比例
    grid on; box on;
    colorbar;
    colormap jet;         % 使用经典的 jet 色图（类似你上传的图片）

    % --- Subplot 2: Exact Solution ---
    subplot(1, 3, 2);
    trisurf(tri, x, y, u_ex, 'EdgeColor', 'none', 'FaceColor', 'interp');
    title('Exact Solution');
    xlabel('x'); ylabel('y'); zlabel('u^*');
    view(3);
    axis square;
    grid on; box on;
    colorbar;
    
    % --- Subplot 3: Error ---
    subplot(1, 3, 3);
    trisurf(tri, x, y, u_err, 'EdgeColor', 'none', 'FaceColor', 'interp');
    % 标题显示 L2 Error，格式参考了你的图片
    title(sprintf('%s Error (L2: %.2e)', label, l2_err));
    xlabel('x'); ylabel('y'); zlabel('Error');
    view(3);
    axis square;
    grid on; box on;
    colorbar;
    
    % 保存图片
    filename = sprintf('%s_3d_analysis.png', label);
    saveas(hFig, filename);
end