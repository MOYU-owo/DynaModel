function [F,meta] = make_load_broadband_wn(t,z,cfg)
% 各层独立带限随机力叠加同相缓变力，沿高度线性加权。
    nt = numel(t);
    stream = RandStream('mt19937ar','Seed',cfg.seed);
    X = fft(randn(stream,numel(z),nt),[],2);
    k = 0:nt-1;
    f = min(k,nt-k)/(nt*cfg.dt);
    X(:,f==0 | f>cfg.cutoff) = 0;
    noise = ifft(X,[],2,'symmetric');
    sigma = sqrt(mean(noise.^2,2));
    assert(all(sigma>0),'记录过短，截止频率内没有非零频点。');
    slow = sin(2*pi*0.05*t);
    F = cfg.force*(z/z(end)).*(slow+noise./sigma);
    meta = struct('type','broadband','seed',cfg.seed,'cutoff',cfg.cutoff, ...
        'slow_hz',0.05,'force_N',cfg.force);
end
