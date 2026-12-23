function tests = test_wind
    tests = functiontests(localfunctions);
end

function setupOnce(tc)
    root = fileparts(fileparts(mfilename('fullpath')));
    tc.applyFixture(matlab.unittest.fixtures.PathFixture(root));
end

function test_speed_and_force(tc)
    cfg = mdof_config();
    w = cfg.wind;
    z = (1:9)'*cfg.h;
    t = 0:cfg.dt:cfg.duration;
    [F,s] = make_load_wind_stationary(t,z,cfg);
    [G,n] = make_load_wind_nonstationary(t,z,cfg);
    U = w.U10*(z/10).^w.alpha;
    A = 1+w.gain*exp(-0.5*((t-w.center)/w.width_s).^2);
    verifyEqual(tc,mean(s.speed,2),U,'AbsTol',1e-10);
    verifyEqual(tc,n.speed,s.speed.*A,'AbsTol',1e-11);
    verifyEqual(tc,n.speed./A-U,s.speed-U,'AbsTol',1e-11);
    verifyEqual(tc,F,0.5*w.rho*w.Cd*w.B*cfg.h*s.speed.^2,'RelTol',1e-12);
    verifyEqual(tc,G,F.*A.^2,'RelTol',1e-12);
    verifyEqual(tc,n.initial_static_force,s.initial_static_force*A(1)^2,'RelTol',1e-12);
end

function test_wind_integration(tc)
    cfg = mdof_config();
    cfg.duration = 4;
    cfg.wind.center = 2;
    cfg.wind.width_s = 0.5;
    for fn = {@make_load_wind_stationary,@make_load_wind_nonstationary}
        cfg.load_fn = fn{1};
        out = compare_mdof(cfg);
        verifySize(tc,out.F,[9,numel(out.t)]);
        for j = 1:3
            m = out.models(j);
            r = out.response(j);
            verifyEqual(tc,m.K*r.u(:,1),out.meta.initial_static_force,'RelTol',1e-8);
            verifyEqual(tc,r.v(:,1),zeros(9,1));
            balance = m.M*r.a+m.C*r.v+m.K*r.u;
            verifyLessThan(tc,norm(balance-out.F,'fro')/norm(out.F,'fro'),1e-8);
        end
    end
end

function test_wind_spectra(tc)
    % 由模拟时程估计，按每层及每对楼层分别判定频带平均误差。
    result = verify_wind();
    verifySize(tc,result.pairs,[36 2]);
    verifyLessThan(tc,max(mean(abs(result.psd./result.target_psd-1),2)),0.06);
    verifyLessThan(tc,max(mean(abs(result.msc-result.target_msc),2)),0.035);
end
