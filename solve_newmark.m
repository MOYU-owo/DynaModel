function [u,v,a] = solve_newmark(M,C,K,F,dt,u0,v0)
% 平均加速度法，按 shm.dynamics.newmark 改写为楼层×时间，固定基底。
    n = size(M,1);
    if nargin < 6, u0 = zeros(n,1); end
    if nargin < 7, v0 = zeros(n,1); end
    validateattributes(dt,{'numeric'},{'real','scalar','finite','positive'});
    assert(isequal(size(M),size(C),size(K),[n n]) && size(F,1)==n);
    assert(numel(u0)==n && numel(v0)==n && size(F,2)>=2);
    u = zeros(size(F));
    v = zeros(size(F));
    a = zeros(size(F));
    u(:,1) = u0(:);
    v(:,1) = v0(:);
    a(:,1) = M\(F(:,1)-C*v(:,1)-K*u(:,1));

    b = dt^2/4;
    c = dt/2;
    solver = decomposition(M+c*C+b*K);
    for k = 2:size(F,2)
        up = u(:,k-1)+dt*v(:,k-1)+b*a(:,k-1);
        vp = v(:,k-1)+c*a(:,k-1);
        a(:,k) = solver\(F(:,k)-K*up-C*vp);
        u(:,k) = up+b*a(:,k);
        v(:,k) = vp+c*a(:,k);
    end
    assert(all(isfinite(u),'all') && all(isfinite(v),'all') && ...
        all(isfinite(a),'all'),'时程出现非有限值。');
end
