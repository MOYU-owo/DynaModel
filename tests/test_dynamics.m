function tests = test_dynamics
    tests = functiontests(localfunctions);
end

function setupOnce(tc)
    root = fileparts(fileparts(mfilename('fullpath')));
    tc.applyFixture(matlab.unittest.fixtures.PathFixture(root));
end

function test_builtin_loads(tc)
    cfg = mdof_config();
    cfg.duration = 2;
    loads = {@make_load_broadband_wn, @make_load_harmonic_sweep, @make_load_pulse};
    for k = 1:numel(loads)
        cfg.load_fn = loads{k};
        out = compare_mdof(cfg);
        verifySize(tc,out.F,[9,round(cfg.duration/cfg.dt)+1]);
        verifyGreaterThan(tc,norm(out.F,'fro'),0);
        verifyTrue(tc,all(isfinite(out.F),'all'));
        if k == 1
            % 固定种子时，重复生成同一荷载。
            repeat = compare_mdof(cfg);
            verifyEqual(tc,out.F,repeat.F);
        end
        check_balance(tc,out);
    end
end

function test_external_force(tc)
    cfg = mdof_config();
    cfg.load_fn = @(varargin) error('指定 F_custom 后不应再调用荷载函数。');
    t = (0:400)*cfg.dt;
    % 首步力非零，可检查零初始位移和速度下的初始加速度。
    cfg.F_custom = 1e4*(1:9)'*cos(2*pi*0.4*t);
    out = compare_mdof(cfg);
    verifyEqual(tc,out.t,t,'AbsTol',1e-14);
    verifyEqual(tc,out.F,cfg.F_custom);
    check_balance(tc,out);
    verifyEmpty(tc,out.response(1).theta.true_theta);
    verifyEmpty(tc,out.response(1).theta_meas);
    for j = 2:3
        r = out.response(j);
        theta = out.models(j).T*r.u;
        verifyEqual(tc,r.theta.true_theta,theta,'AbsTol',1e-13);
        % 将全局比力 [a,g] 投到随截面转动的两轴，独立核对读数正负号。
        fx = r.a.*cos(theta)-cfg.g*sin(theta);
        fz = r.a.*sin(theta)+cfg.g*cos(theta);
        verifyEqual(tc,r.theta_meas,atan2(-fx,fz),'AbsTol',1e-12);
        verifyTrue(tc,all(r.theta_meas(:,1)<0)); % 水平截面向右加速
    end
end

function test_static_inclinometer(tc)
    cfg = mdof_config();
    cfg.duration = 1;
    cfg.load_fn = @static_force;
    out = compare_mdof(cfg);
    for j = 2:3
        r = out.response(j);
        verifyGreaterThan(tc,r.theta.true_theta(end,1),0);
        verifyEqual(tc,r.theta_meas,r.theta.true_theta,'AbsTol',1e-11);
    end
end

function [F,meta] = static_force(t,z,~)
    F = 1e4*ones(numel(z),numel(t));
    meta.initial_static_force = F(:,1);
end

function check_balance(tc,out)
    dt = out.t(2)-out.t(1);
    for j = 1:3
        model = out.models(j);
        r = out.response(j);
        verifyEqual(tc,[r.u(:,1),r.v(:,1)],zeros(9,2));
        % 由三模型各自的响应独立反算力，检查是否共用同一输入。
        residual = model.M*r.a+model.C*r.v+model.K*r.u-out.F;
        verifyLessThan(tc,norm(residual,'fro')/norm(out.F,'fro'),1e-8);
        % 平均加速度法在相邻步上满足两条梯形积分关系。
        du = dt*(r.v(:,1:end-1)+r.v(:,2:end))/2;
        dv = dt*(r.a(:,1:end-1)+r.a(:,2:end))/2;
        verifyEqual(tc,diff(r.u,1,2),du,'AbsTol',1e-12);
        verifyEqual(tc,diff(r.v,1,2),dv,'AbsTol',1e-12);
    end
end
