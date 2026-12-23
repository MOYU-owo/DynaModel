function tests = test_reporting
    tests = functiontests(localfunctions);
end

function setupOnce(tc)
    root = fileparts(fileparts(mfilename('fullpath')));
    tc.applyFixture(matlab.unittest.fixtures.PathFixture(root));
end

function test_single_sided_psd(tc)
    % 两条已知频率与均方值的记录，同时检验谱峰和单边谱归一化。
    dt = 1/128;
    t = (0:16383)*dt;
    x = [2*sin(2*pi*4*t); 0.5*cos(2*pi*12*t)];
    [f,p] = response_psd(x,dt);
    verifyTrue(tc,isrow(f));
    verifySize(tc,p,[2 numel(f)]);
    verifyEqual(tc,f(1),0);
    verifyTrue(tc,all(diff(f)>0) && f(end)<=1/(2*dt));
    verifyTrue(tc,all(isfinite(p) & p>=0,'all'));
    [~,idx] = max(p,[],2);
    df = f(2)-f(1);
    verifyEqual(tc,f(idx),[4 12],'AbsTol',df);
    verifyEqual(tc,sum(p,2)*df,[2; 0.125],'RelTol',0.005);
end

function test_angle_comparisons(tc)
    cfg = mdof_config();
    cfg.duration = 6;
    out = compare_mdof(cfg);
    floor_index = 4;   % 避开默认顶层，确认统计随观察层变化。
    stats = response_stats(out,floor_index);
    a = stats.angles;
    e = stats.errors;
    verifyEqual(tc,height(a),14);
    verifyEqual(tc,height(e),8);
    verifyFalse(tc,any(e.Model=="A"));
    verifyEqual(tc,height(stats.motion),6);
    verifyEqual(tc,stats.inclinometer.Model,["B";"C"]);
    for j = 2:3
        rj = out.response(j);
        err = 1e3*(rj.theta_meas(floor_index,:)-rj.theta.true_theta(floor_index,:));
        verifyEqual(tc,stats.inclinometer.ErrorRMS_mrad(j-1), ...
            norm(err)/sqrt(numel(err)),'AbsTol',1e-11);
        verifyEqual(tc,stats.inclinometer.PeakAbsError_mrad(j-1),max(abs(err)),'AbsTol',1e-11);
    end
    for j = 1:3
        model = string(out.models(j).name);
        theta = out.response(j).theta;
        for method = string(fieldnames(theta))'
            if isempty(theta.(method)), continue; end
            x = theta.(method)(floor_index,:);
            row = a(a.Model==model & a.Method==method,:);
            verifyEqual(tc,row.RMS,norm(x)/sqrt(numel(x)),'AbsTol',1e-12);
            verifyEqual(tc,row.Peak,norm(x,inf),'AbsTol',1e-12);
            if j==1 || method=="true_theta", continue; end
            y = theta.true_theta(floor_index,:);
            err = e(e.Model==model & e.Method==method,:);
            r = corrcoef(x,y);
            verifyEqual(tc,err.NRMSE,norm(x-y)/norm(y),'AbsTol',1e-12);
            verifyEqual(tc,err.PeakError,abs(norm(x,inf)/norm(y,inf)-1),'AbsTol',1e-12);
            verifyEqual(tc,err.Correlation,r(1,2),'AbsTol',1e-12);
        end
    end
end
