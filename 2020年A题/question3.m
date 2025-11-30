clc;
clear;
rng(23);
%% 1. 加载优化参数和初始数据
alpha_opt = [3.122e-04, 2.232e-03, 2.698e-03, 8.305e-03, 9.694e-02, 8.969e-06];
h_opt = [4.225e-03, 5.795e-04, 6.716e-04, 1.931e-04, 6.185e-06, 9.790e-03];

%% 2. 定义物理参数和温区结构
params = struct();
params.L = 7.5e-5;           % 细条半厚度 [m]
params.T0 = 25;              % 初始温度 [°C]
params.zones = {[0.25,1.975], [2.025,2.33], [2.38,2.685], [2.735,3.395], [3.445,4.105]};
params.gaps = [0.05, 0.05, 0.05, 0.05]; % 温区间隔长度 [m]

%% 3. 定义约束条件
constraints = struct();
constraints.slope_min = -3;   % 温度斜率下限 [°C/s]
constraints.slope_max = 3;    % 温度斜率上限 [°C/s]
constraints.t_150_190_min = 60; % 150°C~190°C 时间下限 [s]
constraints.t_150_190_max = 120; % 150°C~190°C 时间上限 [s]
constraints.t_above_217_min = 40; % 大于217°C 时间下限 [s]
constraints.t_above_217_max = 90; % 大于217°C 时间上限 [s]
constraints.peak_temp_min = 240; % 峰值温度下限 [°C]
constraints.peak_temp_max = 250; % 峰值温度上限 [°C]

%% 4. 定义优化变量范围
% 温区设定温度范围（温区1-4可调，温区5固定为25°C）
temp_bounds = [165, 185;  % 温区1：175±10°C
               185, 205;  % 温区2：195±10°C
               225, 245;  % 温区3：235±10°C
               245, 265]; % 温区4：255±10°C

% 速度范围 [cm/min] 转换为 [m/s]
v_bounds = [65, 100] / 6000; % 65~100 cm/min → 0.0108~0.0167 m/s

%% 5. 组合优化变量（温区1-4温度 + 速度）
nvars = 5; % 4个温区温度 + 1个速度
lb = [temp_bounds(:,1); v_bounds(1)]; % 下限
ub = [temp_bounds(:,2); v_bounds(2)]; % 上限

%% 6. PSO全局搜索（带约束处理）
options_pso = optimoptions('particleswarm',...
    'Display', 'iter','UseParallel',true,...
    'SwarmSize', 300,'SelfAdjustmentWeight',2.0,...
    'SocialAdjustmentWeight',1.5,'InertiaRange',[1.1,1.1],...
    'MaxIterations', 40);

% 定义PSO的目标函数（包装约束惩罚）
pso_objective = @(x) constrained_objective(x, params, alpha_opt, h_opt, constraints);

[x_pso, fval_pso, ~, pso_output] = particleswarm(pso_objective, nvars, lb, ub, options_pso);

% 检查PSO结果是否可行
[~, feasible] = constrained_objective(x_pso, params, alpha_opt, h_opt, constraints);
if ~feasible
    warning('PSO未找到可行解，请调整搜索范围或约束条件！');
else
    fprintf('PSO找到可行解，覆盖面积: %.2f °C·s\n', fval_pso);
end


options_fmincon = optimoptions('fmincon',...
'Algorithm','interior-point','Display','iter','UseParallel',false,'StepTolerance',1e-13);


%% 7. fmincon局部微调（在PSO可行解周围采样优化）
if feasible
    % 在PSO解周围生成候选点（拉丁超立方采样）
    n_samples = 1;  % 采样点数量
    candidate_points = lhsdesign(n_samples, nvars);  % 生成[0,1]范围内的采样

    % 将采样点映射到PSO解周围的搜索空间
    search_range = 0;  % 搜索范围为PSO解的±0.01%
    for i = 1:n_samples
        candidate_points(i,:) = x_pso + search_range * (2*candidate_points(i,:) - 1) .* (ub-lb)';
        % 确保候选点在边界内
        candidate_points(i,:) = max(min(candidate_points(i,:), ub'), lb');
    end

    % 存储所有优化结果
    optimized_points = zeros(n_samples, nvars);
    optimized_values = zeros(n_samples, 1);
    feasible_flags = false(n_samples, 1);

    % 优化每个候选点
    for i = 1:n_samples
            [opt_x, opt_val] = fmincon(@(x) constrained_objective(x, params, alpha_opt, h_opt, constraints), ...
                                      candidate_points(i,:)', [], [], [], [], lb, ub, ...
                                      @(x) nonlinear_constraints(x, params, alpha_opt, h_opt, constraints), ...
                                      options_fmincon);

            % 检查是否满足约束
            [~, is_feasible] = constrained_objective(opt_x, params, alpha_opt, h_opt, constraints);

            if is_feasible
                optimized_points(i,:) = opt_x';
                optimized_values(i) = opt_val;
                feasible_flags(i) = true;
            end
    end

    % 选择最优可行解
    feasible_indices = find(feasible_flags);
    if ~isempty(feasible_indices)
        [best_val, best_idx] = min(optimized_values(feasible_indices));
        x_opt = optimized_points(feasible_indices(best_idx), :)';
        fval_opt = best_val;

        fprintf('从%d个候选点中找到%d个可行解\n', n_samples, length(feasible_indices));
        fprintf('最优解覆盖面积: %.2f °C·s\n', fval_opt);
    else
        error('在候选点中未找到可行解，请扩大搜索范围。');
    end

    %% 8. 可视化候选点及优化结果
    % 提取温度和速度参数
    temps = optimized_points(feasible_indices, 1:4);
    vs = optimized_points(feasible_indices, 5) * 6000;  % 转换为cm/min
    areas = optimized_values(feasible_indices);

    % 绘制3D曲面图（示例：温区1温度、速度和覆盖面积）
    figure;
    scatter3(temps(:,1), vs, areas, 40, areas, 'filled');
    colorbar;
    xlabel('温区1温度 (°C)');
    ylabel('速度 (cm/min)');
    zlabel('覆盖面积 (°C·s)');
    title('可行解的覆盖面积分布');
    grid on;

    % 标记最优解
    hold on;
    scatter3(x_opt(1), x_opt(5)*6000, fval_opt, 100, 'r', 'pentagram', 'filled');
    legend('候选解', '最优解');
    hold off;

end
params.temps = [temps,25];params.v = optimized_points(feasible_indices, 5);
[~, T_center, T_center_up, t_data, t_data_up] = simulate_temperature_profile...
(optimized_points(feasible_indices, 5), params, alpha_opt, h_opt);
    
%% 9. 可视化温度曲线
plot_temperature_profile(t_data, T_center, params, optimized_points(feasible_indices, 5));



%% 约束感知的PSO目标函数
function [fval, is_feasible] = constrained_objective(x, params, alpha, h, constraints)
    % 解包变量
    temps = x(1:4);
    temps = temps(:); 
    v = x(5);
    
    % 更新温区温度
    params.temps = [temps; 25];
    params.v = v;
    
    % 模拟温度分布
    [~, T_center, ~, t_data, ~] = simulate_temperature_profile(v, params, alpha, h);
    
    % 计算覆盖面积（目标函数）
    above_217 = T_center > 217;
    if any(above_217)
        area = trapz(t_data(above_217), T_center(above_217) - 217);
    else
        area = 0;
    end
    
    % 计算约束违反量
    [c, ~] = nonlinear_constraints(x, params, alpha, h, constraints);
    total_violation = sum(max(0, c)); % 总违反量
    
    % 惩罚项：若违反约束，目标函数值增加一个大数
    penalty = 1e4 * total_violation;
    fval = area + penalty;
    
    % 标记是否可行
    is_feasible = (total_violation == 0);
end

%% 辅助函数：非线性约束
function [c, ceq] = nonlinear_constraints(x, params, alpha, h, constraints)
    % 解包变量
    temps = x(1:4);
    temps = temps(:); 
    v = x(5);
    
    % 更新温区温度
    params.temps = [temps; 25];
    params.v = v;
    
    % 模拟温度分布
    [T_surface, T_center, T_center_up, t_data, t_data_up] = simulate_temperature_profile(v, params, alpha, h);
    
    % 1. 温度斜率约束
    dTdt = diff(T_center) ./ diff(t_data');
    slope_violation = sum(dTdt < constraints.slope_min | dTdt > constraints.slope_max);
    
    % 2. 150°C~190°C时间约束
    t_150_190 = sum(T_center_up >= 150 & T_center_up <= 190) * mean(diff(t_data_up));
    t_150_190_violation = max(0, constraints.t_150_190_min - t_150_190) + ...
                          max(0, t_150_190 - constraints.t_150_190_max);
    
    % 3. >217°C时间约束
    t_above_217 = sum(T_center > 217) * mean(diff(t_data));
    t_above_217_violation = max(0, constraints.t_above_217_min - t_above_217) + ...
                            max(0, t_above_217 - constraints.t_above_217_max);
    
    % 4. 峰值温度约束
    peak_temp = max(T_center);
    peak_temp_violation = max(0, constraints.peak_temp_min - peak_temp) + ...
                          max(0, peak_temp - constraints.peak_temp_max);
    
    % 合并约束违反量
    c = [slope_violation; t_150_190_violation; t_above_217_violation; peak_temp_violation];
    ceq = [];
end

%% 辅助函数：模拟温度分布
function [T_surface, T_center, T_center_up, t_data, t_data_up] = simulate_temperature_profile(v, params, alpha, h)
    params.v = v;
    z = linspace(0, params.L, 20);
    t_total = (params.zones{end}(2)+0.25) / v;
    t_total_up = 3.545 / v;
    t_data = 0:1e-2:t_total;
    t_data_up = 0:1e-2:t_total_up;
    
    sol = pdepe(0, @(z,t,u,DuDz) heatpde(z,t,u,DuDz,params,alpha,h), ...
                @(z) heatic(z,params), ...
                @(zl,ul,zr,ur,t) heatbc(zl,ul,zr,ur,t,params,alpha,h), ...
                z, t_data);
    
    T_surface = sol(:,end);    % 表面温度 (z=0)
    T_center = sol(:,1);   % 中心温度 (z=L)
    T_center_up = sol(1:length(t_data_up), 1); % 仅上升阶段
end

%% 辅助函数：验证约束
function check_constraints(T_center,T_center_up, t_data, t_data_up, constraints)
    dTdt = diff(T_center) ./ diff(t_data');
    t_150_190 = sum(T_center_up >= 150 & T_center_up <= 190) * mean(diff(t_data_up));
    t_above_217 = sum(T_center > 217) * mean(diff(t_data));
    peak_temp = max(T_center);
    
    fprintf('\n=== 约束验证 ===\n');
    fprintf('温度斜率: %.2f ~ %.2f °C/s (约束: %.0f ~ %.0f)\n', ...
            min(dTdt), max(dTdt), constraints.slope_min, constraints.slope_max);
    fprintf('150-190°C时间: %.1f s (约束: %.0f ~ %.0f s)\n', ...
            t_150_190, constraints.t_150_190_min, constraints.t_150_190_max);
    fprintf('>217°C时间: %.1f s (约束: %.0f ~ %.0f s)\n', ...
            t_above_217, constraints.t_above_217_min, constraints.t_above_217_max);
    fprintf('峰值温度: %.1f °C (约束: %.0f ~ %.0f °C)\n', ...
            peak_temp, constraints.peak_temp_min, constraints.peak_temp_max);
end

%% 辅助函数：绘制温度曲线
function plot_temperature_profile(t_data, T_center, params, v)
    figure;
    plot(t_data, T_center, 'LineWidth', 2);
    hold on;
    
    % 标记各温区边界
    for i = 1:5
        for j = 1:2
        xline(params.zones{i}(j)/params.v, 'k--', 'HandleVisibility', 'off');
        end
    end
    
    % 添加217度水平线
    h217 = yline(217, 'g--', '217°C', 'LineWidth', 1.5, 'LabelHorizontalAlignment','right');
    
    % 填充高于217度的区域（曲线和217线之间的区域）
    above217 = T_center > 217;
    fill_x = [t_data(above217), flipud(t_data(above217))];
    fill_y = [T_center(above217); 217*ones(sum(above217),1)];
    
    fill(fill_x, fill_y, [1 0.5 0.5], 'EdgeColor', 'none', 'FaceAlpha', 0.3, 'DisplayName', '温度>217°C区域');
    % 添加温区标注
    text((params.zones{1}(1)+params.zones{1}(2))/(2*params.v)-30, 150, sprintf('温区1设定温度%.1f°C',params.temps(1)), 'FontSize', 8);
    text((params.zones{2}(1))/(params.v)+5, 150, sprintf('温区2\n设定温度\n%.1f°C',params.temps(2)), 'FontSize', 8);
    text((params.zones{3}(1))/(params.v)+5, 150, sprintf('温区3\n设定温度\n%.1f°C',params.temps(3)), 'FontSize', 8);
    text((params.zones{4}(1)+params.zones{4}(2))/(2*params.v)-15, 150, sprintf('温区4设定温度%.1f°C',params.temps(4)), 'FontSize', 8);
    text((params.zones{5}(1)+params.zones{5}(2))/(2*params.v)-15, 150, sprintf('温区5设定温度%.1f°C',params.temps(5)), 'FontSize', 8);
    
    % 峰值温度标记
    [peak_temp, idx] = max(T_center);
    plot(t_data(idx), peak_temp, 'ro', 'MarkerSize',8, 'MarkerFaceColor','r');
    
    xlabel('时间 (s)','FontSize',12);
    ylabel('焊接区域中心温度 (°C)','FontSize',12);
    title(sprintf('速度 %.2f cm/min 时炉温曲线',params.v*6000),'FontSize',14);
    grid on;
    legend('炉温曲线',sprintf('峰值温度: %.1f°C',peak_temp),'Location','southeast');

end

%% PDE方程定义（与 solution0.m 相同）
function [c,f,s] = heatpde(z,t,u,DuDz,params,alpha,h)
    x = params.v * t;
    [current_alpha, current_h, current_Tw] = get_zone_params(x, alpha, h, params);
    c = 1/current_alpha;
    f = DuDz;
    s = 0;
end

%% 初始条件
function u0 = heatic(z,params)
    u0 = params.T0;
end

%% 边界条件
function [pl,ql,pr,qr] = heatbc(zl,ul,zr,ur,t,params,alpha,h)
    x = params.v * t;
    [current_alpha, current_h, current_Tw] = get_zone_params(x, alpha, h, params);
    pl = 0; ql = 1;         % 左边界: 绝热
    pr = current_h*(ur - current_Tw); qr = 1; % 右边界: 对流
end

%% 区域参数获取（与 solution0.m 相同）
function [current_alpha, current_h, current_Tw] = get_zone_params(x, alpha, h, params)
    if x < 0.30
        current_Tw = params.T0 + (params.temps(1) - params.T0) * (x - 0) / (params.zones{1}(1) - 0);
        current_alpha = alpha(1);
        current_h = h(1);
        return;
    end
    
    if x > params.zones{4}(2) && x < 3.545
        left_x = params.zones{4}(2);
        right_x = 3.545;
        frac = (x - left_x) / (right_x - left_x);
        current_alpha = alpha(6);
        current_h = h(6);
        current_Tw = params.temps(4) + frac * (params.temps(5) - params.temps(5));
        return;
    end

    for i = 1:5
        if x >= params.zones{i}(1) && x <= params.zones{i}(2)
            current_alpha = alpha(i);
            current_h = h(i);
            current_Tw = params.temps(i);
            return;
        end
    end

    for i = 1:3
        if x > params.zones{i}(2) && x < params.zones{i+1}(1)
            left_x = params.zones{i}(2);
            right_x = params.zones{i+1}(1);
            frac = (x - left_x) / (right_x - left_x);
            current_alpha = alpha(i) + frac * (alpha(i+1) - alpha(i));
            current_h = h(i) + frac * (h(i+1) - h(i));
            current_Tw = params.temps(i) + frac * (params.temps(i+1) - params.temps(i));
            return;
        end
    end
    current_alpha = alpha(5);
    current_h = h(5);
    current_Tw = params.temps(5);
end







