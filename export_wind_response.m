function files = export_wind_response(cfg, model_sel)
%EXPORT_WIND_RESPONSE 平稳/非平稳风荷载下指定模型的响应导出。
%   files = export_wind_response()          默认配置，A 模型，300 s
%   files = export_wind_response(cfg)       覆盖 mdof_config 字段
%   files = export_wind_response(cfg,"C")   选模型 "A"/"B"/"C" 或 1/2/3
%
%   每工况在 data/ 下保存 wind_response_<工况>_<模型>.mat（显式 -v7，供
%   scipy.io.loadmat 读取；重复运行覆盖同名文件），内含结构体 S：
%   t(1×Nt), dt, z(9×1), u/v/a(9×Nt), drift(9×Nt 层间位移角,行=层 i 对应
%   楼层 i-1→i), theta_true(B/C 截面转角真值,A 为 []), model, case, freq,
%   units, meta(种子/截止频率/时长/荷载类型/风场参数)。同步保存同名 png。
%   时程自静平衡初值起算（compare_mdof 内部处理风荷载静力初值），故
%   cfg.F_custom 必须为空。字符字段均以 char 保存，保证 Python 可读。
%   Python 端建议 loadmat(..., mat_dtype=True)：v7 将取整值 double（z、
%   seed 等）落为整型存储。
    if nargin < 1 || isempty(cfg), cfg = mdof_config(); end
    if nargin < 2 || isempty(model_sel), model_sel = "A"; end
    assert(isempty(cfg.F_custom),'本导出仅支持荷载函数工况，请清空 cfg.F_custom。');

    cases = ["wind_stationary","wind_nonstationary"];
    fns = {@make_load_wind_stationary,@make_load_wind_nonstationary};
    outdir = fullfile(fileparts(mfilename('fullpath')),'data');
    if ~exist(outdir,'dir'), mkdir(outdir); end

    files = strings(1,numel(cases));
    for k = 1:numel(cases)
        cfg.load_fn = fns{k};                 % cfg 按值传递，不泄漏到下一工况
        out = compare_mdof(cfg);
        idx = model_index(out.models,model_sel);
        r = out.response(idx);
        S.t = out.t;
        S.dt = cfg.dt;
        S.z = out.z;
        S.model = char(out.models(idx).name);
        S.case = char(cases(k));
        S.freq = out.models(idx).freq;
        S.u = r.u;
        S.v = r.v;
        S.a = r.a;
        S.drift = r.theta.drift;              % 复用 compare_mdof 已算结果
        S.theta_true = r.theta.true_theta;
        S.units = struct('t','s','z','m','u','m','v','m/s','a','m/s2', ...
            'drift','rad','theta_true','rad','freq','Hz');
        S.meta = struct('seed',cfg.seed,'cutoff',cfg.cutoff, ...
            'duration',cfg.duration,'load_type',char(out.meta.type),'wind',cfg.wind);
        base = "wind_response_"+cases(k)+"_"+S.model;
        fname = fullfile(outdir,char(base+".mat"));
        save(fname,'S','-v7');                % 显式版本，防首选项切到 v7.3
        files(k) = string(fname);
        fprintf('已保存 %s\n',fname);
        plot_case(fullfile(outdir,char(base+".png")),S);
    end
end

function idx = model_index(models,sel)
    names = string({models.name});
    if isnumeric(sel)
        assert(sel == round(sel),'模型索引必须为整数，收到 %g。',sel);
        idx = sel;
    else
        idx = find(names == upper(string(sel)),1);
    end
    assert(isscalar(idx) && idx>=1 && idx<=numel(models), ...
        '未知的模型选择 %s。',string(sel));
end

function plot_case(pngfile,S)
    fig = figure('Color','w','Visible','off', ...
        'Units','normalized','Position',[0.08 0.08 0.8 0.78]);
    tl = tiledlayout(fig,2,2,'TileSpacing','compact','Padding','compact');
    title(tl,S.case+"  |  模型 "+S.model+"  |  种子 "+string(S.meta.seed),'FontSize',13);

    nexttile
    plot(S.t,S.u(end,:));
    grid on
    ylabel('顶层位移 (m)'); xlabel('时间 (s)');

    nexttile
    plot(S.t,1e3*S.drift(end,:));
    grid on
    ylabel('第 9 层间位移角 (mrad)'); xlabel('时间 (s)');

    nexttile
    yyaxis left
    plot(S.z,sqrt(mean(S.u.^2,2)),'-o');
    ylabel('位移 RMS (m)');
    yyaxis right
    plot(S.z,1e3*sqrt(mean(S.drift.^2,2)),'-s');
    ylabel('层间位移角 RMS (mrad)');
    grid on
    xlabel('高度 (m)'); title('沿高度 RMS 剖面');

    nexttile
    [f,p] = response_psd(S.u(end,:),S.dt);
    loglog(f,p);
    grid on
    xlabel('频率 (Hz)'); ylabel('PSD (m²/Hz)');
    xlim([f(2) min(1/(2*S.dt),3*S.meta.cutoff)]);

    exportgraphics(fig,pngfile,'Resolution',130);
    close(fig);
end
