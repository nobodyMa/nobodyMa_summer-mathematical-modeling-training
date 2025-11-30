g = 9.8;
A = [1.751751073609299e+04, 4.679290821150683e-09, 1.756390698545682e+03];
v = 71.056028589304574;
B = [17800, 0, 1800];
C = [0, 0, 1800];
t2 = 3.975584753543769;
delta_t = sqrt(2 * abs(B(3) - A(3)) / g);
t1 = t2 - delta_t;
vx = (A(1) - B(1)) / t2;
vy = (A(2) - B(2)) / t2;
v_dir = [vx, vy, 0];
v_vec = v * v_dir / norm(v_dir);
C(1) = B(1) + v_vec(1) * t1;
C(2) = B(2) + v_vec(2) * t1;
fprintf('无人机速度: (%.3f, %.3f, %.3f)\n', v_dir(1), v_dir(2), v_dir(3));
fprintf('烟幕弹抛出位置: (%.3f, %.3f, %.3f)\n', C(1), C(2), C(3));
fprintf('烟幕弹抛出时间: %.3f\n', t1);
fprintf('时间间隔 delta_t: %.3f\n', delta_t);
fprintf('烟幕弹爆炸位置: (%.3f, %.3f, %.3f)\n', A(1), A(2), A(3));
fprintf('无人机初始位置: (%.3f, %.3f, %.3f)\n', B(1), B(2), B(3));

% 目标函数：计算遮挡时间

function occlusion_time = compute_occlusion_time(x, M1_start, v_M1_vec, FY1_start, v_FY1_vec, ...
                                                g, dt, t_sim_max, cylinder_samples)
    x_explode = x(1);
    y_explode = x(2);
    z_explode = x(3);
    t_explode = x(4);
    
    % 爆炸点坐标
    explosion_pos = [x_explode, y_explode, z_explode];
    
    % 生成模拟时间序列（从爆炸时刻开始到爆炸后20秒或最大模拟时间）
    t_start = t_explode;
    t_end = min(t_sim_max, t_explode + 20);
    t_sim = t_start:dt:t_end;
    
    % 初始化位置数组
    M1_pos = zeros(length(t_sim), 3);
    smoke_pos = zeros(length(t_sim), 3);
    
    % 计算各时刻M1的位置（匀速直线运动）
    for i = 1:length(t_sim)
        t = t_sim(i);
        M1_pos(i, :) = M1_start + v_M1_vec * t;
    end
    
    % 烟雾弹位置：爆炸后以3m/s的速度下降
    for i = 1:length(t_sim)
        t = t_sim(i);
        if t <= t_explode + 20
            smoke_pos(i, 1:2) = explosion_pos(1:2);
            smoke_pos(i, 3) = explosion_pos(3) - 3 * (t - t_explode);
        else
            smoke_pos(i, :) = [NaN, NaN, NaN];
        end
    end
    
    % 从爆炸时刻开始分析
    start_time_idx = 1;
    end_time_idx = length(t_sim);
    
    % 时间采样（每隔1e-3秒）
    time_indices_coarse = 1:length(t_sim);
    
    % 存储每个时刻的遮挡状态
    exposure_states = false(length(time_indices_coarse), 1);
    
    for time_idx_idx = 1:length(time_indices_coarse)
        time_idx = time_indices_coarse(time_idx_idx);
        t = t_sim(time_idx);
        
        if isnan(smoke_pos(time_idx, 1)) % 烟雾已消散
            exposure_states(time_idx_idx) = true; % 烟雾消散，圆柱暴露
            continue;
        end
        
        B = M1_pos(time_idx, :);      % 观察点
        C = smoke_pos(time_idx, :);   % 球心
        R = 10;             % 球半径
        
        % 检查是否有至少一个采样点没有被遮挡
        any_exposed = false; % 初始假设所有点都被遮挡
        
        for sample_idx = 1:size(cylinder_samples, 1)
            A = cylinder_samples(sample_idx, :); % 圆柱上的点
            
            % 计算直线BA的参数方程系数
            AB = A - B;
            BC = B - C;
            
            a = dot(AB, AB);
            b = 2 * dot(AB, BC);
            c = dot(BC, BC) - R^2;
            
            % 解二次方程
            discriminant = b^2 - 4*a*c;
            
            if discriminant >= 0
                s1 = (-b + sqrt(discriminant)) / (2*a);
                s2 = (-b - sqrt(discriminant)) / (2*a);
                
                % 检查是否有解在线段[0,1]上（即视线被球遮挡）
                if (s1 >= -1e-8 && s1 <= 1+1e-8) || (s2 >= -1e-8 && s2 <= 1+1e-8)
                    continue;
                else
                    % 当前采样点没有被遮挡
                    any_exposed = true;
                    break; % 只要有一个点暴露，整个圆柱就暴露
                end
            else
                % 没有实数解，说明视线没有被球遮挡
                any_exposed = true;
                break; % 只要有一个点暴露，整个圆柱就暴露
            end
        end
        
        exposure_states(time_idx_idx) = any_exposed;
    end
    
    % 计算总遮挡时间（即未被暴露的时间）
    occlusion_time = sum(~exposure_states) * dt;
end
