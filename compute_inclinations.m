function theta = compute_inclinations(D,T,U)
% U 的列可为平动振型或各时刻位移，保留同一幅值尺度。
    theta = structfun(@(op) op*U,D,'UniformOutput',false);
    theta.true_theta = [];
    if ~isempty(T)
        theta.true_theta = T*U;
    end
end
