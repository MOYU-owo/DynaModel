function plot_comparison(out,cfg)
% 同一种倾角跨模型比较，再对 B、C 分别进行模型内比较。
    names = ["true_theta","drift","fd","spline_cn","spline_nn"];
    labels = ["截面转角","层间位移角","有限差分","底端夹持样条","两端自然样条"];
    models = ["A 纯剪切","B 纯弯曲","C 弯剪耦合"];
    floor_id = cfg.floor;
    r = out.response;
    t = out.t;
    fmax = 1/(2*cfg.dt);
    if isempty(cfg.F_custom) && isequal(cfg.load_fn,@make_load_broadband_wn)
        fmax = min(fmax,cfg.cutoff);
    end
    prefix = sprintf('第 %d 层  |  ',floor_id);
    plot_modes(out,names,labels,models);

    % 所有倾角图共用以 B 观察层最大绝对转角为中心的局部时窗。
    [~,peak] = max(abs(r(2).theta.true_theta(floor_id,:)));
    width = min(t(end),cfg.zoom);
    left = max(0,min(t(peak)-width/2,t(end)-width));
    local = [left left+width];
    angles = cell(1,3);
    for j = 1:3
        angles{j} = NaN(5,numel(t));
        for k = 1:5
            x = r(j).theta.(names(k));
            if ~isempty(x)
                angles{j}(k,:) = x(floor_id,:)*1e3;
            end
        end
    end
    for k = 1:5
        if k==1
            layout = panel(prefix+"跨模型倾角对比",3,2);
        elseif k==4
            layout = panel(prefix+"跨模型样条对比",2,2);
        end
        idx = (1+(k==1)):3;
        X = zeros(numel(idx),numel(t));
        for j = 1:numel(idx)
            X(j,:) = angles{idx(j)}(k,:);
        end
        plot_pair(layout,t,local,X,labels(k),"mrad",models(idx),idx,fmax);
    end

    layout = panel(prefix+"同一模型内的倾角对比",2,2);
    for j = 2:3
        plot_pair(layout,t,local,angles{j},models(j),"mrad",labels,1:5,fmax);
    end

    layout = panel(prefix+"水平动力响应",2,2);
    span = [0 t(end)];
    U = [r(1).u(floor_id,:); r(2).u(floor_id,:); r(3).u(floor_id,:)];
    A = [r(1).a(floor_id,:); r(2).a(floor_id,:); r(3).a(floor_id,:)];
    plot_pair(layout,t,span,U,"位移","m",models,1:3,fmax);
    plot_pair(layout,t,span,A,"加速度","m/s²",models,1:3,fmax);

    layout = panel(prefix+"水平加速度对倾角仪读数的影响",2,2);
    for j = 2:3
        X = 1e3*[r(j).theta.true_theta(floor_id,:); r(j).theta_meas(floor_id,:)];
        plot_pair(layout,t,local,X,models(j),"mrad",["截面转角","倾角仪读数"],1:2,fmax);
    end

    for j = 2:3
        plot_floor_angles(t,local,r(j).theta,models(j));
    end
end

function plot_floor_angles(t,span,theta,model)
    layout = panel(model+"  |  各层层间位移角与真实倾角时程对比",3,3);
    for i = 1:9
        ax = nexttile(layout);
        % 第 i 层区段的层间位移角与上端节点的截面转角。
        X = 1e3*[theta.true_theta(i,:); theta.drift(i,:)];
        lines = plot(ax,t,X');
        style(ax,lines,1:2);
        xlim(ax,span);
        title(ax,sprintf('第 %d 层',i));
    end
    xlabel(layout,'时间 (s)');
    ylabel(layout,'角度 (mrad)');
    lg = legend(ax,lines,{'真实倾角（截面转角）','层间位移角'}, ...
        'Orientation','horizontal','Box','off');
    lg.Layout.Tile = 'south';
end

function plot_modes(out,names,labels,models)
    layout = panel("前三阶振型  |  各阶平动振型最大绝对分量为 1",3,3);
    for row = 1:3
        for k = 1:3
            ax = nexttile(layout);
            if row==1
                X = zeros(10,3);
                for j = 1:3
                    X(2:end,j) = out.models(j).Psi(:,k);
                end
                lines = plot(ax,X,[0; out.z]);
                key = models;
                xlabel(ax,'归一化水平位移');
                title(ax,sprintf('第 %d 阶',k));
            else
                X = zeros(9,5);
                for j = 1:5
                    X(:,j) = out.models(row).modal.(names(j))(:,k);
                end
                lines = plot(ax,1e3*X,out.z);
                key = labels;
                xlabel(ax,models(row)+"  |  转角 (mrad/m)");
            end
            style(ax,lines,1:numel(lines));
            yticks(ax,[0; out.z]);
            ylim(ax,[0 out.z(end)]);
            if k==1, ylabel(ax,'高度 (m)'); end
            if k==3
                legend(ax,key,'Location','eastoutside','Box','off');
            end
        end
    end
end

function layout = panel(caption,rows,cols)
    fig = figure('Name',caption,'NumberTitle','off','Color','w', ...
        'Units','normalized','Position',[0.08 0.1 0.84 0.8]);
    layout = tiledlayout(fig,rows,cols,'TileSpacing','compact','Padding','compact');
    title(layout,caption,'FontSize',14);
end

function plot_pair(layout,t,span,X,caption,unit,key,ids,fmax)
    ax = nexttile(layout);
    lines = plot(ax,t,X');
    style(ax,lines,ids);
    title(ax,caption);
    xlabel(ax,'时间 (s)');
    ylabel(ax,unit);
    xlim(ax,span);
    legend(ax,key,'Location','southoutside','Orientation','horizontal', ...
        'Box','off','FontSize',9);

    [f,p] = response_psd(X,t(2)-t(1));
    p(p<=0) = NaN;                 % 对数坐标不显示零频及非正谱值
    ax = nexttile(layout);
    band = f>0 & f<=fmax;
    lines = loglog(ax,f(band),p(:,band)');
    style(ax,lines,ids);
    title(ax,caption+"  |  全时程 PSD");
    xlabel(ax,'频率 (Hz)');
    ylabel(ax,"("+unit+")²/Hz");
    if fmax>f(2), xlim(ax,[f(2) fmax]); end
end

function style(ax,lines,ids)
    colors = [0.05 0.25 0.48; 0.85 0.29 0.06; 0.00 0.53 0.45; ...
        0.50 0.28 0.71; 0.62 0.42 0.02];
    patterns = {'-','--','-.',':','--'};
    widths = [1.9 1.6 1.35 1.7 1.0];
    for j = 1:numel(lines)
        k = ids(j);
        set(lines(j),'Color',colors(k,:),'LineStyle',patterns{k}, ...
            'LineWidth',widths(k));
    end
    grid(ax,'on');
    ax.GridAlpha = 0.14;
    ax.Box = 'off';
end
