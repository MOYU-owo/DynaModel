function [f,p] = response_psd(x,dt)
% 基础 MATLAB 单边 Welch 谱。输入每行一条时程，输出单位为原量平方/Hz。
    nt = size(x,2);
    n = min(nt,max(4,round(40/dt)));
    hop = max(1,floor(n/2));
    starts = 1:hop:nt-n+1;
    win = 0.5-0.5*cos(2*pi*(0:n-1)/n);
    bins = 0:floor(n/2);
    f = bins/(n*dt);
    p = zeros(size(x,1),numel(f));
    for k = starts
        segment = x(:,k:k+n-1);
        X = fft((segment-mean(segment,2)).*win,[],2);
        p = p+abs(X(:,bins+1)).^2;
    end
    p = p*(dt/(sum(win.^2)*numel(starts)));
    % 偶数窗长的奈奎斯特频点没有负频率配对。
    idx = 2:ceil(n/2);
    p(:,idx) = 2*p(:,idx);
end
