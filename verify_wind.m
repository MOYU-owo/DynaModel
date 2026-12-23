function result = verify_wind(cfg)
% 从风速时程估计单边自谱和幅值平方相干性。直接运行 verify_wind 显示对比图。
    if nargin==0, cfg = mdof_config(); end
    nonstationary = isequal(cfg.load_fn,@make_load_wind_nonstationary);
    if nonstationary
        generate = @make_load_wind_nonstationary;
        caption = "非平稳风去调制后";
    else
        generate = @make_load_wind_stationary;
        caption = "平稳风";
    end
    t = 0:cfg.dt:cfg.duration;
    nt = numel(t);
    z = (1:9)'*cfg.h;
    df = 1/(nt*cfg.dt);
    f = (1:floor(cfg.cutoff/df))*df;
    assert(numel(f)>=12,'频点过少，请增加风速验证时长。');
    % 低频至少合并 6 个频点，高频按对数分带。理论与估计使用相同频带。
    edges = unique([1 round(logspace(log10(7),log10(numel(f)+1),16))]);
    nb = numel(edges)-1;
    pairs = nchoosek(1:9,2);
    ij = sub2ind([9 9],pairs(:,1),pairs(:,2));
    runs = 32;
    spectra = complex(zeros(9,9,nb));
    for run = 1:runs
        c = cfg;
        c.seed = cfg.seed+run-1;
        [~,meta] = generate(t,z,c);
        v = (meta.speed-meta.mean_speed)./meta.envelope;
        X = fft(v,[],2);
        for b = 1:nb
            k = edges(b):edges(b+1)-1;
            Y = X(:,k+1);
            % 先平均复互谱，再取模平方。单个频点的单次估计恒为 1。
            spectra(:,:,b) = spectra(:,:,b)+(Y*Y')*(2*cfg.dt/(nt*numel(k)*runs));
        end
    end

    w = cfg.wind;
    U = w.U10*(z/10).^w.alpha;
    sigma = w.I(:).*U;
    L = w.L(:).*ones(size(z));
    S = (4*sigma.^2.*L./U)./(1+6*(L./U)*f).^(5/3);
    i = pairs(:,1);
    j = pairs(:,2);
    gamma = exp(-w.Cz*(abs(z(i)-z(j))./((U(i)+U(j))/2))*f);
    cross = gamma.*sqrt(S(i,:).*S(j,:));
    result = struct('pairs',pairs,'frequency',zeros(1,nb), ...
        'psd',zeros(9,nb),'target_psd',zeros(9,nb), ...
        'msc',zeros(numel(i),nb),'target_msc',zeros(numel(i),nb));
    for b = 1:nb
        k = edges(b):edges(b+1)-1;
        result.frequency(b) = mean(f(k));
        B = spectra(:,:,b);
        p = real(diag(B));
        target = mean(S(:,k),2);
        result.psd(:,b) = p;
        result.target_psd(:,b) = target;
        result.msc(:,b) = abs(B(ij)).^2./(p(i).*p(j));
        % 同一频带内先平均目标互谱，避免用频带中心相干值替代。
        result.target_msc(:,b) = mean(cross(:,k),2).^2./(target(i).*target(j));
    end
    if nargout==0
        show_comparison(result,caption,runs);
    end
end

function show_comparison(r,caption,runs)
    figure('Name','风速模拟验证','Color','w','Position',[80 80 1080 460]);
    layout = tiledlayout(1,2,'TileSpacing','compact');
    title(layout,sprintf('%s  |  %d 组风速时程，实线为理论值，圆点为模拟值',caption,runs));
    f = r.frequency;
    colors = lines(3);
    floors = [1 5 9];
    ax = nexttile(layout);
    hold(ax,'on');
    for a = 1:3
        i = floors(a);
        plot(ax,f,r.target_psd(i,:),'Color',colors(a,:),'LineWidth',1.5, ...
            'DisplayName',sprintf('第 %d 层',i));
        plot(ax,f,r.psd(i,:),'o','Color',colors(a,:),'HandleVisibility','off');
    end
    set(ax,'XScale','log','YScale','log');
    title(ax,'Kaimal 单边风速谱');
    ylabel(ax,'PSD ((m/s)^2/Hz)');
    xlabel(ax,'频率 (Hz)');
    legend(ax,'Location','southwest');
    grid(ax,'on');
    ax = nexttile(layout);
    hold(ax,'on');
    pairs = [1 2; 1 5; 1 9];
    for a = 1:3
        k = find(all(r.pairs==pairs(a,:),2));
        plot(ax,f,r.target_msc(k,:),'Color',colors(a,:),'LineWidth',1.5, ...
            'DisplayName',sprintf('第 %d、%d 层',pairs(a,:)));
        plot(ax,f,r.msc(k,:),'o','Color',colors(a,:),'HandleVisibility','off');
    end
    set(ax,'XScale','log','YLim',[-0.02 1.02]);
    title(ax,'Davenport 空间相干性');
    ylabel(ax,'幅值平方相干性');
    xlabel(ax,'频率 (Hz)');
    legend(ax,'Location','northeast');
    grid(ax,'on');
end
