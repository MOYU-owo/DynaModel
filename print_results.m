function print_results(out,stats,floor_index)
    f = [out.models.freq];
    fprintf('\n各阶频率 (Hz) 与频率比\n');
    disp(array2table([(1:9)' f f./f(1,:)],'VariableNames', ...
        {'Mode','A_Hz','B_Hz','C_Hz','A_ratio','B_ratio','C_ratio'}));
    fprintf('各阶推算转角与截面转角沿高度的最大绝对差 (rad/m)\n');
    disp(stats.modes);
    fprintf('第 %d 层位移 (m) 与加速度 (m/s^2)\n',floor_index);
    disp(stats.motion);
    fprintf('第 %d 层倾角 (rad)，true_theta 为节点截面转角\n',floor_index);
    disp(stats.angles);
    fprintf('模型内误差（NRMSE 和绝对峰值相对误差均为比例）与相关系数\n');
    disp(stats.errors);
    fprintf('第 %d 层水平加速度对倾角仪读数的影响（读数减去截面转角，mrad）\n',floor_index);
    disp(stats.inclinometer);
end
