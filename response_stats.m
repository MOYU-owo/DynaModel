function stats = response_stats(out,floor_index)
% 位移单位 m，加速度单位 m/s²，倾角单位 rad，倾角仪对比表用 mrad。
    stats.motion = table();
    stats.angles = table();
    stats.errors = table();
    stats.inclinometer = table();
    % 同一平动归一化下，每列给出该阶各层中最大的转角绝对差。
    stats.modes = table((1:9)','VariableNames',{'Mode'});
    for j = 1:3
        model = string(out.models(j).name);
        modal = out.models(j).modal;
        r = out.response(j);
        for key = ["u","a"]
            stats.motion = [stats.motion; summary_row(model,key,r.(key)(floor_index,:))];
        end
        if ~isempty(r.theta_meas)
            ref = 1e3*r.theta.true_theta(floor_index,:);
            reading = 1e3*r.theta_meas(floor_index,:);
            err = reading-ref;
            row = table(model,sqrt(mean(ref.^2)),sqrt(mean(reading.^2)), ...
                sqrt(mean(err.^2)),max(abs(err)),'VariableNames', ...
                {'Model','TrueRMS_mrad','ReadingRMS_mrad','ErrorRMS_mrad','PeakAbsError_mrad'});
            stats.inclinometer = [stats.inclinometer; row];
        end
        for key = string(fieldnames(r.theta))'
            if isempty(r.theta.(key)), continue; end
            x = r.theta.(key)(floor_index,:);
            stats.angles = [stats.angles; summary_row(model,key,x)];
            if ~isempty(r.theta.true_theta) && key~="true_theta"
                y = r.theta.true_theta(floor_index,:);
                stats.errors = [stats.errors; error_row(model,key,x,y)];
                delta = modal.(key)-modal.true_theta;
                stats.modes.(model+"_"+key) = max(abs(delta),[],1)';
            end
        end
    end
end

function row = summary_row(model,key,x)
    row = table(model,key,sqrt(mean(x.^2)),max(abs(x)), ...
        'VariableNames',{'Model','Method','RMS','Peak'});
end

function row = error_row(model,key,x,y)
    % 零参考量及常量信号的相对误差或相关系数无定义。
    nr = NaN;
    pe = NaN;
    rho = NaN;
    if norm(y)>0
        nr = norm(x-y)/norm(y);
        pe = abs(max(abs(x))-max(abs(y)))/max(abs(y));
    end
    xc = x-mean(x);
    yc = y-mean(y);
    denom = norm(xc)*norm(yc);
    if denom>0
        rho = (xc*yc')/denom;
    end
    row = table(model,key,nr,pe,rho,'VariableNames', ...
        {'Model','Method','NRMSE','PeakError','Correlation'});
end
