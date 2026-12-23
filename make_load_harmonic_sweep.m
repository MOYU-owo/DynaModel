function [F,meta] = make_load_harmonic_sweep(t,z,cfg)
% 顶层线性扫频，频率由零增长至指定上限。
    F = zeros(numel(z),numel(t));
    F(end,:) = cfg.force*sin(pi*cfg.cutoff*t.^2/t(end));
    meta = struct('type','sweep','end_hz',cfg.cutoff,'force_N',cfg.force);
end
