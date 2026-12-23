function [F,meta] = make_load_pulse(t,z,cfg)
% 顶层半正弦脉冲结束后自由衰减。
    assert(cfg.pulse_width>cfg.dt,'脉冲宽度需大于时间步长。');
    F = zeros(numel(z),numel(t));
    idx = t<cfg.pulse_width;
    F(end,idx) = cfg.force*sin(pi*t(idx)/cfg.pulse_width);
    meta = struct('type','pulse','width_s',cfg.pulse_width,'force_N',cfg.force);
end
