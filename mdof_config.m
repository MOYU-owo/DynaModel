function cfg = mdof_config()
% 默认算例，所有量均采用 SI 单位，角度为 rad。
    cfg.h = 4;
    cfg.mass1 = 1.2e6;
    cfg.f1 = 0.458;
    cfg.damping_mode = 'rayleigh_fixed_zeta';
    cfg.zeta = 0.02;
    cfg.ab = [0.05; 0.002];

    cfg.dt = 0.005;
    cfg.duration = 300;
    cfg.load_fn = @make_load_broadband_wn;
    cfg.F_custom = [];              % 直接输入 9×Nt 的力矩阵，优先于 load_fn
    cfg.seed = 42;
    cfg.cutoff = 10;
    cfg.force = 2e5;                % N，按默认宽频工况 B 顶层峰值约 0.1 m 选定
    cfg.pulse_width = 0.1;
    % 顺风向数值算例假设。I、L 可取标量或逐层向量。
    cfg.wind.U10 = 20;             % 10 m 高度平均风速，m/s
    cfg.wind.alpha = 0.16;         % 风速剖面指数
    cfg.wind.I = 0.15;             % 湍流强度
    cfg.wind.L = 60;               % Kaimal 纵向积分尺度，m
    cfg.wind.Cz = 8;               % Davenport 竖向根相干衰减系数
    cfg.wind.rho = 1.225;          % kg/m^3
    cfg.wind.Cd = 1.3;
    cfg.wind.B = 20;               % 建筑迎风宽度，m
    cfg.wind.gain = 0.8;           % 非平稳风速峰值增量比例
    cfg.wind.center = 150;         % 调制中心，s
    cfg.wind.width_s = 40;         % 高斯包络标准差，s

    cfg.floor = 9;
    cfg.g = 9.81;
    cfg.zoom = 12;                  % 倾角局部时程显示秒数
end
