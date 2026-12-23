% 运行本脚本。默认配置集中在 mdof_config.m，可在下方覆盖。
cfg = mdof_config();
% cfg.floor = 5;
cfg.load_fn = @make_load_wind_stationary;     % 平稳风
cfg.load_fn = @make_load_wind_nonstationary;  % 同一风场叠加幅值调制
% cfg.load_fn = @make_load_harmonic_sweep;  % 或 @make_load_pulse
% cfg.F_custom = F;                         % 9×Nt，时间步长由 cfg.dt 指定
% cfg.damping_mode = 'rayleigh_fixed_ab';

out = compare_mdof(cfg);
stats = response_stats(out,cfg.floor);
print_results(out,stats,cfg.floor);
plot_comparison(out,cfg);
