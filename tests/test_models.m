function tests = test_models
    tests = functiontests(localfunctions);
end

function setupOnce(tc)
    root = fileparts(fileparts(mfilename('fullpath')));
    tc.applyFixture(matlab.unittest.fixtures.PathFixture(root));
    cfg = mdof_config();
    [models,D] = build_mdof_models(cfg);
    tc.TestData.cfg = cfg;
    tc.TestData.models = models;
    tc.TestData.D = D;
end

function test_modal_properties(tc)
    models = tc.TestData.models;
    verifyEmpty(tc,models(1).T);
    verifyEmpty(tc,models(1).modal.true_theta);
    for j = 1:3
        m = models(j);
        verifyEqual(tc,m.M,diag(1.2e6*(1-0.4*(0:8)/8)),'AbsTol',1e-8);
        verifySize(tc,m.freq,[9 1]);
        verifyLessThan(tc,abs(m.freq(1)-0.458),1e-6);
        verifyTrue(tc,all(diff(m.freq)>0));
        verifyEqual(tc,max(abs(m.Psi),[],1),ones(1,9),'AbsTol',1e-12);
        verifyTrue(tc,all(m.Psi(end,:)>0));
        rhs = m.M*m.Psi*diag((2*pi*m.freq).^2);
        residual = vecnorm(m.K*m.Psi-rhs)./vecnorm(rhs);
        verifyLessThan(tc,max(residual),1e-9);
        for name = fieldnames(tc.TestData.D)'
            ref = tc.TestData.D.(name{1})*m.Psi;
            verifyEqual(tc,m.modal.(name{1}),ref,'AbsTol',1e-12);
        end
        if j>1
            verifyEqual(tc,m.modal.true_theta,m.T*m.Psi,'AbsTol',1e-12);
        end
    end
end

function test_flexibility(tc)
    % 逐段积分单位楼层力的弯矩图，独立核对变刚度体系的位移及转角。
    models = tc.TestData.models;
    h = tc.TestData.cfg.h;
    w = diag(1./(1-0.4*(0:8)/8));
    shear = tril(ones(9));
    moment = h*tril((1:9)'-(1:9)+0.5);
    S = shear*w*shear';
    verifyEqual(tc,models(1).K\eye(9),S/models(1).scale,'RelTol',1e-9);
    for j = 2:3
        phi = (j-2)*0.5;
        m = models(j);
        ref_u = h*(moment*w*moment'+h^2*(1+phi)*S/12)/m.scale;
        ref_theta = h*shear*w*moment'/m.scale;
        u = m.K\eye(9);
        verifyEqual(tc,u,ref_u,'RelTol',1e-8);
        verifyEqual(tc,m.T*u,ref_theta,'RelTol',1e-8);
    end
end

function test_damping(tc)
    cfg = tc.TestData.cfg;
    cfg.damping_mode = 'rayleigh_fixed_ab';
    fixed = build_mdof_models(cfg);
    for j = 1:3
        m = tc.TestData.models(j);
        v = m.Psi(:,1:2);
        zeta = diag(v'*m.C*v)./(4*pi*m.freq(1:2).*diag(v'*m.M*v));
        verifyEqual(tc,zeta,0.02*ones(2,1),'AbsTol',1e-10);
        verifyEqual(tc,fixed(j).C,0.05*m.M+0.002*m.K,'RelTol',1e-10);
    end
end

function test_inclination_operators(tc)
    D = tc.TestData.D;
    h = tc.TestData.cfg.h;
    z = h*(1:9)';
    verifyEqual(tc,D.drift*(z.^2),2*z-h,'AbsTol',1e-12);
    verifyEqual(tc,D.fd*(z.^2),2*z,'AbsTol',1e-12);

    % 用满足各自边界条件的三次函数，核对节点导数。
    H = z(end);
    u = z.^2.*(3*H-z);
    verifyEqual(tc,D.spline_cn*u,3*z.*(2*H-z),'AbsTol',1e-9);
    dz = max(z-H/3,0);
    u = z.^3-1.5*dz.^3;
    verifyEqual(tc,D.spline_nn*u,3*z.^2-4.5*dz.^2,'AbsTol',1e-9);
end
