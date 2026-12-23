function stats = compare_wind_shapes(cfg)
% 平稳风荷载下比较 A/B/C 三种模型的静力轮廓、动力包络、振型与频谱。
% 用法：在项目根目录运行 compare_wind_shapes 或 compare_wind_shapes(cfg)。
    if nargin < 1 || isempty(cfg)
        cfg = mdof_config();
    end
    cfg.load_fn = @make_load_wind_stationary;
    cfg.F_custom = [];

    out = compare_mdof(cfg);
    z = [0; out.z];
    dt = cfg.dt;
    names = ["A 纯剪切", "B 纯弯曲", "C 弯剪耦合"];
    fmax = min(1 / (2 * dt), cfg.cutoff);

    u_mean_norm = zeros(10, 3);
    u_rms_norm = zeros(10, 3);
    u_mean_top = zeros(1, 3);
    u_rms_top = zeros(1, 3);
    drift_mean = zeros(9, 3);
    drift_rms = zeros(9, 3);
    pod_ratio = zeros(3, 2);
    mac_pod_m1 = zeros(3, 1);
    mac_mean_m1 = zeros(3, 1);
    psi1 = zeros(10, 3);
    psi2 = zeros(10, 3);
    f_modes = zeros(3, 3);
    f_psd = [];
    psd_bot_cell = cell(3, 1);
    psd_top_cell = cell(3, 1);

    for j = 1:3
        m = out.models(j);
        u = out.response(j).u;
        d = out.response(j).theta.drift;
        u_mean = mean(u, 2);
        u_fluc = u - u_mean;
        u_rms = std(u_fluc, 0, 2);

        u_mean_top(j) = u_mean(end);
        u_rms_top(j) = u_rms(end);
        u_mean_norm(2:end, j) = u_mean / u_mean(end);
        u_rms_norm(2:end, j) = u_rms / u_rms(end);

        drift_mean(:, j) = mean(d, 2);
        drift_rms(:, j) = std(d - drift_mean(:, j), 0, 2);

        psi1(2:end, j) = m.Psi(:, 1);
        psi2(2:end, j) = m.Psi(:, 2);
        f_modes(j, :) = m.freq(1:3)';

        % POD：提取脉动位移的主导空间形态，并与一阶振型计算 MAC
        [U_pod, S_pod, ~] = svd(u_fluc, 'econ');
        sv2 = diag(S_pod).^2;
        pod_ratio(j, :) = sv2(1:2)' / sum(sv2);
        phi1 = U_pod(:, 1);
        mac_pod_m1(j) = calc_mac(phi1, m.Psi(:, 1));
        mac_mean_m1(j) = calc_mac(u_mean, m.Psi(:, 1));

        [f_psd, p_pair] = response_psd(u([1 9], :), dt);
        psd_bot_cell{j} = p_pair(1, :);
        psd_top_cell{j} = p_pair(2, :);
    end
    psd_bot = vertcat(psd_bot_cell{:});
    psd_top = vertcat(psd_top_cell{:});

    stats = struct( ...
        'freq_123', f_modes, ...
        'u_mean_top_m', u_mean_top, ...
        'u_rms_top_m', u_rms_top, ...
        'drift_mean_rad', drift_mean, ...
        'drift_rms_rad', drift_rms, ...
        'pod_energy_12', pod_ratio, ...
        'mac_pod1_mode1', mac_pod_m1, ...
        'mac_mean_mode1', mac_mean_m1);

    print_summary(stats, names);
    plot_shapes(z, psi1, psi2, u_mean_norm, u_rms_norm, ...
        f_psd, psd_bot, psd_top, fmax, f_modes, names);
end

function val = calc_mac(a, b)
    num = abs(a' * b)^2;
    den = (a' * a) * (b' * b);
    val = num / den;
end

function print_summary(s, names)
    fprintf('\n=== 平稳风荷载变形形态对比（A/B/C）===\n');
    fprintf('%-10s %8s %8s %8s %11s %11s %10s %10s %10s\n', ...
        '模型', 'f1(Hz)', 'f2(Hz)', 'f3(Hz)', '均值顶(mm)', '脉动顶(mm)', ...
        'POD1(%)', 'MAC(P1,M1)', 'MAC(均,M1)');
    for j = 1:3
        fprintf('%-10s %8.3f %8.3f %8.3f %11.2f %11.2f %10.2f %10.4f %10.4f\n', ...
            names(j), s.freq_123(j, 1), s.freq_123(j, 2), s.freq_123(j, 3), ...
            s.u_mean_top_m(j) * 1e3, s.u_rms_top_m(j) * 1e3, ...
            s.pod_energy_12(j, 1) * 100, s.mac_pod1_mode1(j), s.mac_mean_mode1(j));
    end
    fprintf('\n层间位移角对比（单位：mrad，第 1 层 / 第 9 层）\n');
    for j = 1:3
        fprintf('%-10s  均值: %6.4f / %6.4f   脉动RMS: %6.4f / %6.4f\n', ...
            names(j), ...
            s.drift_mean_rad(1, j) * 1e3, s.drift_mean_rad(9, j) * 1e3, ...
            s.drift_rms_rad(1, j) * 1e3, s.drift_rms_rad(9, j) * 1e3);
    end
    fprintf('\n');
end

function plot_shapes(z, psi1, psi2, u_mean_n, u_rms_n, ...
    f_psd, psd_bot, psd_top, fmax, f_modes, names)
    fig = figure('Name', '平稳风变形形态对比', 'NumberTitle', 'off', ...
        'Color', 'w', 'Units', 'normalized', 'Position', [0.06 0.08 0.88 0.82]);
    tl = tiledlayout(fig, 2, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
    title(tl, '平稳风荷载下三种模型的变形形态对比（A / B / C）', 'FontSize', 14);

    ax = nexttile(tl);
    lines = plot(ax, psi1, z);
    style_lines(ax, lines);
    title(ax, sprintf('第 1 阶振型 (f1 = %.3f Hz)', f_modes(1, 1)));
    xlabel(ax, '归一化位移'); ylabel(ax, '高度 (m)');
    yticks(ax, z); ylim(ax, [0 z(end)]);

    ax = nexttile(tl);
    lines = plot(ax, psi2, z);
    style_lines(ax, lines);
    title(ax, sprintf('第 2 阶振型 (f2 = %.2f / %.2f / %.2f Hz)', ...
        f_modes(1, 2), f_modes(2, 2), f_modes(3, 2)));
    xlabel(ax, '归一化位移');
    yticks(ax, z); ylim(ax, [0 z(end)]);

    ax = nexttile(tl);
    lines = plot(ax, u_mean_n, z);
    style_lines(ax, lines);
    title(ax, '平稳风均值剖面（静力曲线，顶层=1）');
    xlabel(ax, '归一化平均位移');
    yticks(ax, z); ylim(ax, [0 z(end)]);

    ax = nexttile(tl);
    lines = plot(ax, u_rms_n, z);
    style_lines(ax, lines);
    title(ax, '脉动位移 RMS 剖面（动力包络，顶层=1）');
    xlabel(ax, '归一化脉动 RMS'); ylabel(ax, '高度 (m)');
    yticks(ax, z); ylim(ax, [0 z(end)]);

    band = f_psd > 0 & f_psd <= fmax;
    p_bot = psd_bot(:, band);
    p_bot(p_bot <= 0) = NaN;
    ax = nexttile(tl);
    lines = loglog(ax, f_psd(band), p_bot');
    style_lines(ax, lines);
    title(ax, '第 1 层（底层）位移 PSD');
    xlabel(ax, '频率 (Hz)'); ylabel(ax, 'm²/Hz');
    xlim(ax, [f_psd(2) fmax]);

    p_top = psd_top(:, band);
    p_top(p_top <= 0) = NaN;
    ax = nexttile(tl);
    lines = loglog(ax, f_psd(band), p_top');
    style_lines(ax, lines);
    title(ax, '第 9 层（顶层）位移 PSD');
    xlabel(ax, '频率 (Hz)'); ylabel(ax, 'm²/Hz');
    xlim(ax, [f_psd(2) fmax]);

    lg = legend(ax, names, 'Orientation', 'horizontal', 'Box', 'off', 'FontSize', 10);
    lg.Layout.Tile = 'south';

    out_png = fullfile(fileparts(mfilename('fullpath')), 'wind_shapes_comparison.png');
    exportgraphics(fig, out_png, 'Resolution', 150);
    fprintf('已保存对比图：%s\n', out_png);
end

function style_lines(ax, lines)
    colors = [0.05 0.25 0.48; 0.85 0.29 0.06; 0.00 0.53 0.45];
    patterns = {'-', '--', '-.'};
    widths = [1.9 1.7 1.45];
    for j = 1:numel(lines)
        set(lines(j), 'Color', colors(j, :), 'LineStyle', patterns{j}, ...
            'LineWidth', widths(j));
    end
    grid(ax, 'on');
    ax.GridAlpha = 0.14;
    ax.Box = 'off';
end
