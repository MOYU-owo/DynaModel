function [models,D] = build_mdof_models(cfg)
% 楼层从下往上编号，u 向右、截面顺时针为正。
    n = 9;
    d = linspace(1,0.6,n)';
    M = diag(cfg.mass1*d);
    check_spd(M,n);
    D = inclination_operators(n,cfg.h);
    L = cfg.h*D.drift;
    names = 'ABC';
    for j = 1:3
        T = [];
        if j == 1
            K0 = L'*diag(d)*L;
        else
            phi = (j-2)*0.5;
            [K0,T] = column_stiffness(d,cfg.h,phi);
            check_uniform_column(n,cfg.h,phi);
        end
        check_spd(K0,n);
        w0 = sqrt(min(eig(K0,M)));
        % 初始底层刚度为 1。C 固定 Phi，缩放 EI 时抗剪刚度同比例变化。
        scale = (2*pi*cfg.f1/w0)^2;
        K = scale*K0;
        check_spd(K,n);
        [Psi,lambda] = eig(K,M,'vector');
        [omega,idx] = sort(sqrt(lambda));
        Psi = Psi(:,idx);
        Psi = Psi.*(sign(Psi(end,:))./max(abs(Psi),[],1));
        freq = omega/(2*pi);
        assert(abs(freq(1)-cfg.f1)<1e-6 && all(isfinite(Psi),'all'), ...
            '模型 %s 频率标定或振型检查失败。',names(j));

        switch cfg.damping_mode
            case 'rayleigh_fixed_zeta'
                % 参考 shm.dynamics.rayleighDamping，以两个角频率拟合阻尼比。
                w = omega(1:2);
                ab = [1./w,w]\(2*cfg.zeta*ones(2,1));
            case 'rayleigh_fixed_ab'
                ab = cfg.ab;
            otherwise
                error('未知阻尼设置 %s。',cfg.damping_mode);
        end
        C = ab(1)*M + ab(2)*K;
        modal = compute_inclinations(D,T,Psi);
        models(j) = struct('name',names(j),'M',M,'K',K,'C',C,'T',T, ...
            'scale',scale,'freq',freq,'Psi',Psi,'modal',modal); %#ok<AGROW>
    end
end

function [K,T] = column_stiffness(EI,h,p)
    n = numel(EI);
    ke = [12, 6*h, -12, 6*h;
          6*h, (4+p)*h^2, -6*h, (2-p)*h^2;
          -12, -6*h, 12, -6*h;
          6*h, (2-p)*h^2, -6*h, (4+p)*h^2]/((1+p)*h^3);
    A = zeros(2*(n+1));
    for i = 1:n
        idx = 2*(i-1)+(1:4);
        A(idx,idx) = A(idx,idx)+EI(i)*ke;
    end
    A = A(3:end,3:end);             % 固结基底的两个自由度
    u = 1:2:2*n;
    r = 2:2:2*n;
    T = -(A(r,r)\A(r,u));
    K = A(u,u)+A(u,r)*T;
    assert(norm(K-K','fro')<1e-12*norm(K,'fro'),'凝聚刚度不对称。');
    K = (K+K')/2;
end

function check_uniform_column(n,h,p)
    % 等刚度独立算例。1 N 顶端水平力下，剪切只影响位移。
    EI = 1e10;
    H = n*h;
    [K,T] = column_stiffness(EI*ones(n,1),h,p);
    u = K\[zeros(n-1,1); 1];
    ref = [H^3/(3*EI)+H*p*h^2/(12*EI); H^2/(2*EI)];
    value = [u(end); T(end,:)*u];
    assert(max(abs(value./ref-1))<1e-8,'等刚度悬臂柱静力校验失败。');
end

function check_spd(A,n)
    assert(isequal(size(A),[n n]) && all(isfinite(A),'all') && issymmetric(A));
    [~,flag] = chol(A);
    assert(flag==0,'质量阵或刚度阵非正定。');
end
