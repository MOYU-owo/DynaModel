function [F,meta] = make_load_wind_stationary(t,z,cfg)
% 顺风向平稳风。楼层×时间，风速 m/s，节点力 N，单边谱频率 Hz。
    w = cfg.wind;
    validateattributes(t,{'double'},{'real','finite','row','increasing'});
    validateattributes(z,{'double'},{'real','finite','column','positive','increasing'});
    n = numel(z);
    nt = numel(t);
    assert(nt>=3 && max(abs(diff(t)-cfg.dt))<=100*eps(max(1,max(abs(t)))), ...
        '风速模拟要求 t 与 cfg.dt 一致且等间隔。');
    assert(cfg.cutoff>0 && cfg.cutoff<0.5/cfg.dt,'风速截止频率应低于奈奎斯特频率。');
    assert(w.U10>0 && w.Cz>0 && w.rho>0 && w.Cd>0 && w.B>0,'风场及气动参数应为正值。');
    assert(ismember(numel(w.I),[1 n]) && ismember(numel(w.L),[1 n]) && ...
        all(w.I(:)>=0) && all(w.L(:)>0),'湍流强度和积分尺度需为标量或逐层参数。');

    U = w.U10*(z/10).^w.alpha;
    df = 1/(nt*cfg.dt);
    f = (1:floor(cfg.cutoff/df))*df;
    assert(~isempty(f),'时程过短，风速频带内无正频点。');

    % 参考 shm.wind.kaimalSpectrum 的单边谱，行对应高度。
    tau = w.L(:)./U;
    sigma = w.I(:).*U;
    S = 4*sigma.^2.*tau./(1+6*tau*f).^(5/3);
    decay = 2*w.Cz*abs(z-z')./(U+U');
    stream = RandStream('mt19937ar','Seed',cfg.seed);
    phase = exp(2i*pi*rand(stream,n,numel(f)));
    X = complex(zeros(n,nt));
    for k = 1:numel(f)
        % 对根相干矩阵分解，再左乘各层谱幅值，等价于分解互谱矩阵。
        R = exp(-f(k)*decay);
        H = sqrt(S(:,k)).*chol(R,'lower');
        X(:,k+1) = nt*sqrt(df/2)*(H*phase(:,k));
    end
    % 补齐负频率共轭项。零频置零，平均风速单独加回。
    X(:,nt:-1:nt-numel(f)+1) = conj(X(:,2:numel(f)+1));
    V = U+ifft(X,[],2,'symmetric');
    q = 0.5*w.rho*w.Cd*w.B*cfg.h;
    F = q*V.^2;
    % E[V²] 使用合成频带内的方差，保留脉动风速平方项的均值。
    meta = struct('type','wind_stationary','seed',cfg.seed,'cutoff',cfg.cutoff, ...
        'speed',V,'mean_speed',U,'envelope',ones(1,nt), ...
        'initial_static_force',q*(U.^2+sum(S,2)*df));
end
