% % === 优化参数结果 ===
% % 热扩散系数 α:
% % α1(温区1): 3.122e-04
% % α2(温区2): 2.232e-03
% % α3(温区3): 2.698e-03
% % α4(温区4): 8.305e-03
% % α5(冷却区): 9.694e-02
% % α6(温区4-冷却区过渡区): 8.969e-06
% % 
% % 对流系数 h:
% % h1(温区1): 4.225e-03
% % h2(温区2): 5.795e-04
% % h3(温区3): 6.716e-04
% % h4(温区4): 1.931e-04
% % h5(冷却区): 6.185e-06
% % h6(温区4-冷却区过渡区): 9.790e-03


%% 1. 初始化设置
clc;
rng(23); % 固定随机种子保证可重复性

%% 2. 加载实验数据
data = readtable("附件.xlsx");
t_data = data{:,1};          % 时间数据 [s]
T_exp = data{:,2};           % 实验温度 [°C]

%% 3. 定义物理参数和温区
params = struct();
params.v = 0.7/60;           % 细线速度 [m/s]
params.L = 7.5e-5;           % 细条半厚度 [m]
params.T0 = 25;              % 初始温度 [°C]

% 温区定义 [起始位置，结束位置] (单位：m)
params.zones = {[0.25,1.975], [2.025,2.33], [2.38,2.685],...
               [2.735,3.395], [3.445,4.105]};
params.temps = [175, 195, 235, 255, 25]; % 各温区设定温度 [°C]
params.gaps = [0.05, 0.05, 0.05, 0.05]; % 温区间隔长度 [m]

%% 4. 参数初始化
p0 = ones(1,12);             % 初始猜测
lb = [1e-11,1e-11,1e-11,1e-11,1e-7,1e-11,...
    1e-11,1e-11,1e-11,1e-11,1e-7,1e-11];     % 参数下界
ub = [1e-2,1e-2,1e-2,1e-2,1e-1,1e-2,...
    1e-2,1e-2,1e-2,1e-2,1e-1,1e-2];       % 参数上界

%% PSO选项设置
options = optimoptions('particleswarm',...
    'Display', 'iter','UseParallel',true,...
    'SwarmSize', 300,'SelfAdjustmentWeight',2.0,...
    'SocialAdjustmentWeight',1.5,'InertiaRange',[1.1,1.1],...
    'MaxIterations', 40);

options1 = optimoptions('particleswarm',...
    'Display', 'iter','UseParallel',true,...
    'SwarmSize', 500,'SelfAdjustmentWeight',2.0,...
    'SocialAdjustmentWeight',1.5,'InertiaRange',[1.1,1.1],...
    'MaxIterations', 40);

%% 5. 分步优化各温区
params_fit = p0; % 存储拟合参数
z = linspace(0, params.L, 20); % 空间网格

% ==============================================
% 第一部分：优化初始冷却区和温区1 [0,0.25]和[0.25,1.975]
% ==============================================
fprintf('\n=== 优化炉前区和温区1 ===\n');

zone1_range = [0, params.zones{1}(2)]; % [0,1.975]
t_physical_range = zone1_range / params.v;
t_offset = t_physical_range(1);
in_zone = (t_data >= t_physical_range(1)) & (t_data <= t_physical_range(2));
t_pde = t_data(in_zone) - t_offset; % 使用实际数据时间点

% 目标函数
objective = @(p) partial_objective0(p, params_fit, [1,7], t_data, T_exp, params, zone1_range);

[p_opt, ~] = particleswarm(objective, 2, lb([1,7]), ub([1,7]), options);
params_fit([1,7]) = p_opt;

sol1 = pdepe(0, @(z,t,u,DuDz) heatpde(z,t+t_offset,u,DuDz,params,params_fit(1:6),params_fit(7:12)),...
            @(z) heatic(z,params),...
            @(zl,ul,zr,ur,t) heatbc(zl,ul,zr,ur,t+t_offset,params,params_fit(1:6),params_fit(7:12)),...
            z, t_pde);

% 提取温度分布（使用实际时间）
T_initial_zone2 = interp1(z, sol1(end,:), z, 'linear', 'extrap');

fprintf('优化结果: α_cool=%.3e, h_cool=%.3e\n', p_opt(1), p_opt(2));

% ==============================================
% 第二部分：优化温区1-2过渡区和温区2 [1.975,2.33]
% ==============================================
fprintf('\n=== 优化温区1-2过渡区和温区2 ===\n');

zone2_range = [params.zones{1}(2), params.zones{2}(2)];
t_physical_range = zone2_range / params.v;
t_offset = t_physical_range(1);
in_zone = (t_data >= t_physical_range(1)) & (t_data <= t_physical_range(2));
t_pde = t_data(in_zone) - t_offset;

% 自定义初始条件（使用上一部分最终温度分布）
z_fixed = z;
heatic_zone2 = @(z) interp1(z_fixed, T_initial_zone2, z, 'linear', 'extrap');

objective = @(p) partial_objective(p, params_fit, [2,8], t_data, T_exp, params, zone2_range,heatic_zone2);

[p_opt, ~] = particleswarm(objective, 2, lb([2,8]), ub([2,8]), options);
params_fit([2,8]) = p_opt;

sol2 = pdepe(0, @(z,t,u,DuDz) heatpde(z,t+t_offset,u,DuDz,params,params_fit(1:6),params_fit(7:12)),...
            heatic_zone2,...
            @(zl,ul,zr,ur,t) heatbc(zl,ul,zr,ur,t+t_offset,params,params_fit(1:6),params_fit(7:12)),...
            z, t_pde);

T_initial_zone3 = interp1(z, sol2(end,:), z, 'linear', 'extrap');

% 显示结果
fprintf('优化结果: α2=%.3e, h2=%.3e\n', p_opt(1), p_opt(2));

% ==============================================
% 第三部分：优化温区2-3过渡区和温区3 [2.33,2.685]
% ==============================================
fprintf('\n=== 优化温区2-3过渡区和温区3 ===\n');

zone3_range = [params.zones{2}(2), params.zones{3}(2)]; % [2.33,2.685]
t_physical_range = zone3_range / params.v;
t_offset = t_physical_range(1);
in_zone = (t_data >= t_physical_range(1)) & (t_data <= t_physical_range(2));
t_pde = t_data(in_zone) - t_offset;

% 自定义初始条件（使用上一部分最终温度分布）
z_fixed = z;
heatic_zone3 = @(z) interp1(z_fixed, T_initial_zone3, z, 'linear', 'extrap');

% 目标函数 - 只优化α3和h3
objective = @(p) partial_objective(p, params_fit, [3,9], t_data, T_exp, params, zone3_range,heatic_zone3);

% 运行PSO优化
[p_opt, ~] = particleswarm(objective, 2, lb([3,9]), ub([3,9]), options);

% 更新参数
params_fit([3,9]) = p_opt;

% 求解PDE（注意时间处理）
sol3 = pdepe(0, @(z,t,u,DuDz) heatpde(z,t+t_offset,u,DuDz,params,params_fit(1:6),params_fit(7:12)),...
            heatic_zone3,...
            @(zl,ul,zr,ur,t) heatbc(zl,ul,zr,ur,t+t_offset,params,params_fit(1:6),params_fit(7:12)),...
            z, t_pde);

% 提取温度分布
T_initial_zone4 = interp1(z, sol3(end,:), z, 'linear', 'extrap');

% 显示结果
fprintf('优化结果: α3=%.3e, h3=%.3e\n', p_opt(1), p_opt(2));

% ==============================================
% 第四部分：优化温区3-4过渡区和温区4 [2.685,3.395]
% ==============================================
fprintf('\n=== 优化温区3-4过渡区和温区4 ===\n');

zone4_range = [params.zones{3}(2), params.zones{4}(2)]; % [2.685,3.395]
t_physical_range = zone4_range / params.v;
t_offset = t_physical_range(1);
in_zone = (t_data >= t_physical_range(1)) & (t_data <= t_physical_range(2));
t_pde = t_data(in_zone) - t_offset;

% 自定义初始条件
z_fixed = z;
heatic_zone4 = @(z) interp1(z_fixed, T_initial_zone4, z, 'linear', 'extrap');

% 目标函数 - 只优化α4和h4
objective = @(p) partial_objective(p, params_fit, [4,10], t_data, T_exp, params, zone4_range,heatic_zone4);

% 运行PSO优化
[p_opt, ~] = particleswarm(objective, 2, lb([4,10]), ub([4,10]), options);

% 更新参数
params_fit([4,10]) = p_opt;

% 求解PDE
sol4 = pdepe(0, @(z,t,u,DuDz) heatpde(z,t+t_offset,u,DuDz,params,params_fit(1:6),params_fit(7:12)),...
            heatic_zone4,...
            @(zl,ul,zr,ur,t) heatbc(zl,ul,zr,ur,t+t_offset,params,params_fit(1:6),params_fit(7:12)),...
            z, t_pde);

% 提取温度分布
T_initial_zone5 = interp1(z, sol4(end,:), z, 'linear', 'extrap');

% 显示结果
fprintf('优化结果: α4=%.3e, h4=%.3e\n', p_opt(1), p_opt(2));

% ==============================================
% 第五部分：优化温区4-冷却区
% ==============================================
fprintf('\n=== 优化温区4-冷却区过渡区 ===\n');

zone5_range = [params.zones{4}(2), 3.545]; % [3.395,3.495]
t_physical_range = zone5_range / params.v;
t_offset = t_physical_range(1);
in_zone = (t_data >= t_physical_range(1)) & (t_data <= t_physical_range(2));
t_pde = t_data(in_zone) - t_offset;

% 自定义初始条件
z_fixed = z;
heatic_zone5 = @(z) interp1(z_fixed, T_initial_zone5, z, 'linear', 'extrap');

% 目标函数 - 只优化α_cool和h_cool
objective = @(p) partial_objective(p, params_fit, [6,12], t_data, T_exp, params, zone5_range,heatic_zone5);

% 运行PSO优化
[p_opt, ~] = particleswarm(objective, 2, lb([6,12]), ub([6,12]), options);

% 更新参数
params_fit([6,12]) = p_opt;

% 求解PDE
sol5 = pdepe(0, @(z,t,u,DuDz) heatpde(z,t+t_offset,u,DuDz,params,params_fit(1:6),params_fit(7:12)),...
            heatic_zone5,...
            @(zl,ul,zr,ur,t) heatbc(zl,ul,zr,ur,t+t_offset,params,params_fit(1:6),params_fit(7:12)),...
            z, t_pde);

% 提取温度分布
T_initial_zone6 = interp1(z, sol5(end,:), z, 'linear', 'extrap');

% 显示结果（不需要提取初始温度）
fprintf('优化结果: α_cool=%.3e, h_cool=%.3e\n', p_opt(1), p_opt(2));

fprintf('\n=== 优化冷却区-炉后区 ===\n');

zone6_range = [3.545, params.zones{5}(2)+0.25]; % [3.495,4.5]
t_physical_range = zone6_range / params.v;
t_offset = t_physical_range(1);
in_zone = (t_data >= t_physical_range(1)) & (t_data <= t_physical_range(2));
t_pde = t_data(in_zone) - t_offset;

% 自定义初始条件
z_fixed = z;
heatic_zone6 = @(z) interp1(z_fixed, T_initial_zone6, z, 'linear', 'extrap');

% 目标函数 - 只优化α_cool和h_cool
objective = @(p) partial_objective(p, params_fit, [5,11], t_data, T_exp, params, zone6_range,heatic_zone6);

% 运行PSO优化
[p_opt, ~] = particleswarm(objective, 2, lb([5,11]), ub([5,11]), options1);

% 更新参数
params_fit([5,11]) = p_opt;

% 求解PDE
sol6 = pdepe(0, @(z,t,u,DuDz) heatpde(z,t+t_offset,u,DuDz,params,params_fit(1:6),params_fit(7:12)),...
            heatic_zone6,...
            @(zl,ul,zr,ur,t) heatbc(zl,ul,zr,ur,t+t_offset,params,params_fit(1:6),params_fit(7:12)),...
            z, t_pde);

% 显示结果（不需要提取初始温度）
fprintf('优化结果: α_cool=%.3e, h_cool=%.3e\n', p_opt(1), p_opt(2));


plot_final_results(params_fit, t_data, T_exp, params);

%% 辅助函数 ====================================
function resnorm = partial_objective0(p_part, p_all, idx, t_data, T_exp, params, zone_range)
    % 更新参数向量
    p_all(idx) = p_part;
    
    % 计算当前区域残差
    residuals = partial_residuals0(p_all, t_data, T_exp, params, zone_range);
    
    % 返回残差平方和
    resnorm = sum(residuals.^2);
end

function residuals = partial_residuals0(p, t_data, T_exp, params, zone_range)
    % 解包参数
    alpha = p(1:6);
    h = p(7:12);
    
    % 空间网格
    z = linspace(0, params.L, 20);
    
    % 时间处理
    t_physical_range = zone_range / params.v;
    t_offset = t_physical_range(1);
    in_zone = (t_data >= t_physical_range(1)) & (t_data <= t_physical_range(2));
    t_pde = t_data(in_zone) - t_offset;
    
    % 求解PDE
    sol = pdepe(0, @(z,t,u,DuDz) heatpde(z,t+t_offset,u,DuDz,params,alpha,h),...
                @(z) heatic(z,params),...
                @(zl,ul,zr,ur,t) heatbc(zl,ul,zr,ur,t+t_offset,params,alpha,h),...
                z, t_pde);
    
    % 直接计算残差
    residuals = sol(:,1) - T_exp(in_zone);
end

function resnorm = partial_objective(p_part, p_all, idx, t_data, T_exp, params, zone_range,T_initial_zone)
    % 更新参数向量
    p_all(idx) = p_part;
    
    % 计算当前区域残差
    residuals = partial_residuals(p_all, t_data, T_exp, params, zone_range,T_initial_zone);
    
    % 返回残差平方和
    resnorm = sum(residuals.^2);
end

function residuals = partial_residuals(p, t_data, T_exp, params, zone_range,T_initial_zone)
    % 解包参数
    alpha = p(1:6);
    h = p(7:12);
    
    % 空间网格
    z = linspace(0, params.L, 20);
    
    % 时间处理
    t_physical_range = zone_range / params.v;
    t_offset = t_physical_range(1);
    in_zone = (t_data >= t_physical_range(1)) & (t_data <= t_physical_range(2));
    t_pde = t_data(in_zone) - t_offset;
    
    % 求解PDE
    sol = pdepe(0, @(z,t,u,DuDz) heatpde(z,t+t_offset,u,DuDz,params,alpha,h),...
                T_initial_zone,...
                @(zl,ul,zr,ur,t) heatbc(zl,ul,zr,ur,t+t_offset,params,alpha,h),...
                z, t_pde);
    
    % 直接计算残差
    residuals = sol(:,1) - T_exp(in_zone);
end

%% PDE方程定义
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

%% 区域参数获取
function [current_alpha, current_h, current_Tw] = get_zone_params(x, alpha, h, params)
    % 处理初始冷却区[0,0.30] - 特殊处理
    if x < 0.30 % [0,0.30]过渡区
        % 温度线性插值
        current_Tw = params.T0 + (params.temps(1) - params.T0) * (x - 0) / (params.zones{1}(1) - 0);
        % 参数使用温区1的值
        current_alpha = alpha(1);
        current_h = h(1);
        return;
    end
    
    if x > params.zones{4}(2) && x < 3.545
        left_x = params.zones{4}(2);
        right_x = 3.545;
        
        % 计算插值因子
        frac = (x - left_x) / (right_x - left_x);
        
        % 温度线性插值
        current_alpha = alpha(6);
        current_h = h(6);
        current_Tw = params.temps(4) + frac * (params.temps(5) - params.temps(5));
        return;
    end

    % 检查是否在明确的加热/冷却区内
    for i = 1:4
        if x >= params.zones{i}(1) && x <= params.zones{i}(2)
            current_alpha = alpha(i);
            current_h = h(i);
            current_Tw = params.temps(i);
            return;
        end
    end
    if x >= 3.495
        current_alpha = alpha(5);
        current_h = h(5);
        current_Tw = params.T0;
        return;
    end
    
    % 处理其他过渡区（参数和温度都线性插值）
    for i = 1:3
        if x > params.zones{i}(2) && x < params.zones{i+1}(1)
            left_x = params.zones{i}(2);
            right_x = params.zones{i+1}(1);
            
            % 计算插值因子
            frac = (x - left_x) / (right_x - left_x);
            
            % 参数和温度都线性插值
            current_alpha = alpha(i) + frac * (alpha(i+1) - alpha(i));
            current_h = h(i) + frac * (h(i+1) - h(i));
            current_Tw = params.temps(i) + frac * (params.temps(i+1) - params.temps(i));
            return;
        end
    end
end

function plot_final_results(params_fit, t_data, T_exp, params)
    % 合并所有区域的解
    
    % 空间网格
    z = linspace(0, params.L, 20);
    
    % 1. 初始冷却区和温区1 [0,1.975]
    zone1_range = [0, params.zones{1}(2)];
    t_physical_range1 = zone1_range / params.v;
    t_offset1 = t_physical_range1(1);
    in_zone1 = (t_data >= t_physical_range1(1)) & (t_data <= t_physical_range1(2));
    t_pde1 = t_data(in_zone1) - t_offset1;
    
    sol1 = pdepe(0, @(z,t,u,DuDz) heatpde(z,t+t_offset1,u,DuDz,params,params_fit(1:6),params_fit(7:12)),...
                @(z) heatic(z,params),...
                @(zl,ul,zr,ur,t) heatbc(zl,ul,zr,ur,t+t_offset1,params,params_fit(1:6),params_fit(7:12)),...
                z, t_pde1);
    t_model1 = t_pde1 + t_offset1;
    T_model1 = sol1(:,1); % 取表面温度(z=0处)
    
    % 2. 温区1-2过渡区和温区2 [1.975,2.33]
    zone2_range = [params.zones{1}(2), params.zones{2}(2)];
    t_physical_range2 = zone2_range / params.v;
    t_offset2 = t_physical_range2(1);
    in_zone2 = (t_data >= t_physical_range2(1)) & (t_data <= t_physical_range2(2));
    t_pde2 = t_data(in_zone2) - t_offset2;
    
    % 安全插值函数
    T_initial_zone2 = sol1(end,:);
    heatic_zone2 = @(z) safe_interp(z, T_initial_zone2, params.L);
    
    sol2 = pdepe(0, @(z,t,u,DuDz) heatpde(z,t+t_offset2,u,DuDz,params,params_fit(1:6),params_fit(7:12)),...
                heatic_zone2,...
                @(zl,ul,zr,ur,t) heatbc(zl,ul,zr,ur,t+t_offset2,params,params_fit(1:6),params_fit(7:12)),...
                z, t_pde2);
    t_model2 = t_pde2 + t_offset2;
    T_model2 = sol2(:,1);
    
    % 3. 温区2-3过渡区和温区3 [2.33,2.685]
    zone3_range = [params.zones{2}(2), params.zones{3}(2)];
    t_physical_range3 = zone3_range / params.v;
    t_offset3 = t_physical_range3(1);
    in_zone3 = (t_data >= t_physical_range3(1)) & (t_data <= t_physical_range3(2));
    t_pde3 = t_data(in_zone3) - t_offset3;
    
    T_initial_zone3 = sol2(end,:);
    heatic_zone3 = @(z) safe_interp(z, T_initial_zone3, params.L);
    
    sol3 = pdepe(0, @(z,t,u,DuDz) heatpde(z,t+t_offset3,u,DuDz,params,params_fit(1:6),params_fit(7:12)),...
                heatic_zone3,...
                @(zl,ul,zr,ur,t) heatbc(zl,ul,zr,ur,t+t_offset3,params,params_fit(1:6),params_fit(7:12)),...
                z, t_pde3);
    t_model3 = t_pde3 + t_offset3;
    T_model3 = sol3(:,1);
    
    % 4. 温区3-4过渡区和温区4 [2.685,3.395]
    zone4_range = [params.zones{3}(2), params.zones{4}(2)];
    t_physical_range4 = zone4_range / params.v;
    t_offset4 = t_physical_range4(1);
    in_zone4 = (t_data >= t_physical_range4(1)) & (t_data <= t_physical_range4(2));
    t_pde4 = t_data(in_zone4) - t_offset4;
    
    T_initial_zone4 = sol3(end,:);
    heatic_zone4 = @(z) safe_interp(z, T_initial_zone4, params.L);
    
    sol4 = pdepe(0, @(z,t,u,DuDz) heatpde(z,t+t_offset4,u,DuDz,params,params_fit(1:6),params_fit(7:12)),...
                heatic_zone4,...
                @(zl,ul,zr,ur,t) heatbc(zl,ul,zr,ur,t+t_offset4,params,params_fit(1:6),params_fit(7:12)),...
                z, t_pde4);
    t_model4 = t_pde4 + t_offset4;
    T_model4 = sol4(:,1);
    
    % 5. 温区4-冷却区 [3.395,4.105]
    zone5_range = [params.zones{4}(2), params.zones{5}(1)];
    t_physical_range5 = zone5_range / params.v;
    t_offset5 = t_physical_range5(1);
    in_zone5 = (t_data >= t_physical_range5(1)) & (t_data <= t_physical_range5(2));
    t_pde5 = t_data(in_zone5) - t_offset5;
    
    T_initial_zone5 = sol4(end,:);
    heatic_zone5 = @(z) safe_interp(z, T_initial_zone5, params.L);
    
    sol5 = pdepe(0, @(z,t,u,DuDz) heatpde(z,t+t_offset5,u,DuDz,params,params_fit(1:6),params_fit(7:12)),...
                heatic_zone5,...
                @(zl,ul,zr,ur,t) heatbc(zl,ul,zr,ur,t+t_offset5,params,params_fit(1:6),params_fit(7:12)),...
                z, t_pde5);
    t_model5 = t_pde5 + t_offset5;
    T_model5 = sol5(:,1);
    
    % 6. 冷却区-炉后区
    zone6_range = [params.zones{5}(1), params.zones{5}(2)+0.25];
    t_physical_range6 = zone6_range / params.v;
    t_offset6 = t_physical_range6(1);
    in_zone6 = (t_data >= t_physical_range6(1)) & (t_data <= t_physical_range6(2));
    t_pde6 = t_data(in_zone6) - t_offset6;
    
    T_initial_zone6 = sol5(end,:);
    heatic_zone6 = @(z) safe_interp(z, T_initial_zone6, params.L);
    
    sol6 = pdepe(0, @(z,t,u,DuDz) heatpde(z,t+t_offset6,u,DuDz,params,params_fit(1:6),params_fit(7:12)),...
                heatic_zone6,...
                @(zl,ul,zr,ur,t) heatbc(zl,ul,zr,ur,t+t_offset6,params,params_fit(1:6),params_fit(7:12)),...
                z, t_pde6);
    t_model6 = t_pde6 + t_offset6;
    T_model6 = sol6(:,1);
    
    % 合并所有时间点和温度
    t_model_all = [t_model1; t_model2; t_model3; t_model4; t_model5; t_model6];
    T_model_all = [T_model1; T_model2; T_model3; T_model4; T_model5; T_model6];
  
    % 绘制完整曲线
    figure;
    subplot(2,1,1);
    plot(t_data, T_exp, 'b-', 'LineWidth', 1.5, 'DisplayName', '实验数据');
    hold on;
    plot(t_model_all, T_model_all, 'r--', 'LineWidth', 1.5, 'DisplayName', '模型预测');
    
    % 标记各温区
    zone_boundaries = [params.zones{1}(1), params.zones{1}(2), params.zones{2}(2), ...
                      params.zones{3}(2), params.zones{4}(2), params.zones{5}(1)] / params.v;
    for i = 1:length(zone_boundaries)
        xline(zone_boundaries(i), 'k:', 'HandleVisibility', 'off');
    end
    
    xlabel('时间 (s)');
    ylabel('温度 (°C)');
    title('温度曲线对比');
    legend('Location', 'best');
    grid on;
    hold off;
    
    % 绘制残差图
    subplot(2,1,2);
    T_model_interp = interp1(t_model_all, T_model_all, t_data, 'linear', 'extrap');
    residuals = T_model_interp - T_exp;
    plot(t_data, residuals, 'k-', 'LineWidth', 1);
    xlabel('时间 (s)');
    ylabel('残差 (°C)');
    title('模型残差');
    grid on;
    hold off;
print('solution.png', '-dpng', '-r500');
    % 显示参数结果
    fprintf('\n=== 优化参数结果 ===\n');
    fprintf('热扩散系数 α:\n');
    fprintf('α1(温区1): %.3e\n', params_fit(1));
    fprintf('α2(温区2): %.3e\n', params_fit(2));
    fprintf('α3(温区3): %.3e\n', params_fit(3));
    fprintf('α4(温区4): %.3e\n', params_fit(4));
    fprintf('α5(冷却区): %.3e\n', params_fit(5));
    fprintf('α6(温区4-冷却区过渡区): %.3e\n', params_fit(6));
    
    fprintf('\n对流系数 h:\n');
    fprintf('h1(温区1): %.3e\n', params_fit(7));
    fprintf('h2(温区2): %.3e\n', params_fit(8));
    fprintf('h3(温区3): %.3e\n', params_fit(9));
    fprintf('h4(温区4): %.3e\n', params_fit(10));
    fprintf('h5(冷却区): %.3e\n', params_fit(11));
    fprintf('h6(温区4-冷却区过渡区): %.3e\n', params_fit(12));
end

% 安全插值函数
function T = safe_interp(z, T_initial, L)
    z_fixed = linspace(0, L, length(T_initial));
    
    % 确保z在插值范围内
    z = max(min(z, L), 0);
    
    % 使用pchip插值（比linear更平滑且稳定）
    T = interp1(z_fixed, T_initial, z, 'spline');
    
    % 确保温度不会出现非物理值
    T = max(min(T, max(T_initial)), min(T_initial));
end