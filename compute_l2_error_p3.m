function err = compute_l2_error_p3(u_h, x, y, elems, u_ex)
    % Integration for P3 elements (Requires higher order quadrature)
    err_sq = 0;
    
    % 6-point Quadrature Rule (Triangle)
    % [xi, eta, weight]
    rule = [0.445948 0.445948 0.223381;
            0.445948 0.108103 0.223381;
            0.108103 0.445948 0.223381;
            0.091576 0.091576 0.109951;
            0.091576 0.816847 0.109951;
            0.816847 0.091576 0.109951];
            
    for k = 1:size(elems,1)
        nodes = elems(k, :);
        xe = x(nodes); ye = y(nodes);
        ue = u_h(nodes);
        
        % Area (Approximate using vertices for Jacobian)
        J_det = abs((xe(2)-xe(1))*(ye(3)-ye(1)) - (xe(3)-xe(1))*(ye(2)-ye(1)));
        
        for q = 1:6
            xi = rule(q,1); eta = rule(q,2); wt = rule(q,3);
            
            % Calculate P3 Shape Functions at (xi, eta)
            % (You can use the helper inside solve_diffusion_p3 or copy it here)
            [N, ~] = p3_shape_functions_local(xi, eta);
            
            % Interpolate
            xq = N' * xe;
            yq = N' * ye;
            uq_h = N' * ue;
            uq_ex = u_ex(xq, yq);
            
            err_sq = err_sq + (uq_ex - uq_h)^2 * (J_det * 0.5 * wt);
        end
    end
    err = sqrt(err_sq);
end

function [N, dN] = p3_shape_functions_local(xi, eta)
    % Copy the helper function from the bottom of solve_diffusion_p3 here
    % (Or put this entire function inside the same file as compute_l2_error_p3)
    zeta = 1 - xi - eta;
    L = [zeta; xi; eta];
    N = zeros(10,1);
    N(1) = 0.5*L(1)*(3*L(1)-1)*(3*L(1)-2);
    N(2) = 0.5*L(2)*(3*L(2)-1)*(3*L(2)-2);
    N(3) = 0.5*L(3)*(3*L(3)-1)*(3*L(3)-2);
    N(4) = 4.5*L(1)*L(2)*(3*L(1)-1);
    N(5) = 4.5*L(1)*L(2)*(3*L(2)-1);
    N(6) = 4.5*L(2)*L(3)*(3*L(2)-1);
    N(7) = 4.5*L(2)*L(3)*(3*L(3)-1);
    N(8) = 4.5*L(3)*L(1)*(3*L(3)-1);
    N(9) = 4.5*L(3)*L(1)*(3*L(1)-1);
    N(10)= 27*L(1)*L(2)*L(3);
    dN = []; % Not needed for error
end