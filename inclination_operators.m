function D = inclination_operators(n,h)
% 每列对应一个楼层单位水平位移，首行补入固定基底。
    U = [zeros(1,n); eye(n)];
    D.drift = diff(U)/h;
    D.fd = [(U(3:end,:)-U(1:end-2,:)); ...
        3*U(end,:)-4*U(end-1,:)+U(end-2,:)]/(2*h);

    % 等间距三次样条节点斜率 s 满足 s(i-1)+4s(i)+s(i+1)=3(r(i)+r(i+1))。
    r = D.drift;
    A = diag([2; 4*ones(n-1,1); 2]) + diag(ones(n,1),1) + diag(ones(n,1),-1);
    rhs = 3*[r(1,:); r(1:end-1,:)+r(2:end,:); r(end,:)];
    slopes = A\rhs;                % 两端二阶导数为零
    D.spline_nn = slopes(2:end,:);

    A(1,1:2) = [1 0];              % 改为底端斜率为零，顶端仍自然
    rhs(1,:) = 0;
    slopes = A\rhs;
    D.spline_cn = slopes(2:end,:);
    D = orderfields(D,{'drift','fd','spline_cn','spline_nn'});
end
