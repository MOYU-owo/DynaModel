function [F,meta] = make_load_wind_nonstationary(t,z,cfg)
% 同一包络调制平均风与脉动风。风速乘 A，准定常风力乘 A²。
    w = cfg.wind;
    assert(w.width_s>0 && w.gain>=0,'包络宽度应为正，增幅应非负。');
    [F,meta] = make_load_wind_stationary(t,z,cfg);
    A = 1+w.gain*exp(-0.5*((t-w.center)/w.width_s).^2);
    meta.type = 'wind_nonstationary';
    meta.envelope = A;
    meta.mean_speed = meta.mean_speed.*A;
    meta.speed = meta.speed.*A;
    meta.initial_static_force = meta.initial_static_force*A(1)^2;
    F = F.*A.^2;
end
