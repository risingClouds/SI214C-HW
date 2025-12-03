function err = compute_l2_error_p1(u_h, x, y, elems, u_ex)
    % Exact integration using 3-point quadrature for P1
    err_sq = 0;
    
    for k = 1:size(elems,1)
        nodes = elems(k, 1:3);
        
        % === 修正部分开始 ===
        % 强制转换为列向量 (3x1)，无论输入是什么形状
        xe = x(nodes); xe = xe(:); 
        ye = y(nodes); ye = ye(:);
        ue = u_h(nodes); ue = ue(:);
        % === 修正部分结束 ===
        
        % Area calculation (using column vectors is safer)
        area = 0.5 * abs((xe(2)-xe(1))*(ye(3)-ye(1)) - (xe(3)-xe(1))*(ye(2)-ye(1)));
        
        % Quadrature Points (Midpoints of edges)
        % Using midpoints is exact for quadratic error functions
        pts = [0.5 0.5 0; 0 0.5 0.5; 0.5 0 0.5]; % Barycentric coordinates
        
        for q = 1:3
            L = pts(q,:); % L is 1x3
            
            % Map to global x,y
            % Operation: (1x3) * (3x1) -> Scalar
            xq = L * xe;
            yq = L * ye;
            
            % Interpolate numerical solution
            uq_h = L * ue;
            
            % Exact solution
            uq_ex = u_ex(xq, yq);
            
            % Accumulate error
            err_sq = err_sq + (uq_ex - uq_h)^2 * (area/3);
        end
    end
    err = sqrt(err_sq);
end