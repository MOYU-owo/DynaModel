function out = compare_mdof(cfg)
% 统一建模、生成一次荷载，再分别积分。外部力矩阵的列数决定总时长。
    [models,D] = build_mdof_models(cfg);
    z = (1:9)'*cfg.h;
    validateattributes(cfg.dt,{'numeric'},{'scalar','real','positive','finite'});
    if isempty(cfg.F_custom)
        t = 0:cfg.dt:cfg.duration;
        assert(numel(t)>=2,'至少需要两个时间点。');
        [F,meta] = cfg.load_fn(t,z,cfg);
    else
        F = cfg.F_custom;
        t = (0:size(F,2)-1)*cfg.dt;
        meta = struct('type','custom');
    end
    validateattributes(F,{'numeric'},{'real','finite','size',[9 numel(t)]});
    assert(numel(t)>=2,'至少需要两个时间点。');
    F = double(F);
    validateattributes(cfg.g,{'numeric'},{'scalar','real','finite','positive'});
    for i = 1:3
        m = models(i);
        u0 = zeros(size(z));
        if isstruct(meta) && isfield(meta,'initial_static_force')
            % 平均风在记录开始前已存在，初始静位移按各模型刚度独立求解。
            u0 = m.K\meta.initial_static_force;
        end
        [u,v,a] = solve_newmark(m.M,m.C,m.K,F,cfg.dt,u0);
        theta = compute_inclinations(D,m.T,u);
        theta_meas = [];
        if ~isempty(m.T)
            % 理想重力式倾角仪，忽略竖向加速度。顺时针为正，向右加速使读数减小。
            theta_meas = theta.true_theta - atan(a./cfg.g);
        end
        assert(all(structfun(@(x) all(isfinite(x),'all'),theta)));
        response(i) = struct('u',u,'v',v,'a',a,'theta',theta, ...
            'theta_meas',theta_meas); %#ok<AGROW>
    end
    out = struct('t',t,'z',z,'F',F,'meta',meta,'models',models, ...
        'D',D,'response',response);
end
