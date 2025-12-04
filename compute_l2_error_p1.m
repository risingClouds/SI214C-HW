function err = compute_l2_error_p1(u_h, x, y, elems, u_ex)
%% P1 L2 Error Computation
err_sq = 0;

for k = 1:size(elems,1)
    nodes = elems(k, 1:3);
    xe = x(nodes); xe = xe(:); 
    ye = y(nodes); ye = ye(:);
    ue = u_h(nodes); ue = ue(:);
    
    area = 0.5 * abs((xe(2)-xe(1))*(ye(3)-ye(1)) - (xe(3)-xe(1))*(ye(2)-ye(1)));
    
    pts = [0.5 0.5 0; 0 0.5 0.5; 0.5 0 0.5];
    
    for q = 1:3
        L = pts(q,:);
        xq = L * xe;
        yq = L * ye;
        uq_h = L * ue;
        uq_ex = u_ex(xq, yq);
        err_sq = err_sq + (uq_ex - uq_h)^2 * (area/3);
    end
end
err = sqrt(err_sq);
end
