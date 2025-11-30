% 投弹坐标: (17620.00, 0.00, 1800.00)
% 爆炸坐标: (17188.00, 0.00, 1736.50)
% === 圆柱暴露时间段计算 ===
% 圆柱表面采样点数: 44880
% 圆柱暴露时间段:
% 暴露时间段 1: 5.100 - 8.056 秒 (爆炸后 0.000 - 2.956 秒)
% 暴露时间段 2: 9.449 - 25.100 秒 (爆炸后 4.349 - 20.000 秒)
% 有效遮蔽时间段 1: 8.057 - 9.448 秒 (爆炸后 2.957 - 4.348 秒)
% === 稳定性检验 ===
% 更密网格圆柱表面采样点数: 4408800
% 状态改变时间点: 
% 8.056 8.057 9.448 9.449 
% 不稳定时间点: 
% 无
% 稳定暴露时间段:
% 时间段 1: 5.100 - 8.056 秒 (爆炸后 0.000 - 2.956 秒)
% 时间段 2: 9.449 - 25.100 秒 (爆炸后 4.349 - 20.000 秒)
% 有效遮蔽时间段 1: 8.057 - 9.448 秒 (爆炸后 2.957 - 4.348 秒)

clc;clear;

% 定义初始参数
g = 9.8; % 重力加速度

% M1的初始状态
M1_start = [20000, 0, 2000]; % 初始位置 (m)
v_M1 = 300; % 速度大小 (m/s)
dir_M1 = -M1_start / norm(M1_start); % 速度方向（指向原点）
v_M1_vec = v_M1 * dir_M1; % 速度向量

% FY1的初始状态
FY1_start = [17800, 0, 1800]; % 初始位置
v_FY1 = 120; % 速度大小
dir_FY1 = [-1,0,0]; % 速度方向
v_FY1_vec = v_FY1 * dir_FY1; % 速度向量

t_launch = 1.5; % 发射时间 (s)
t_explode_after_launch = 3.6; % 发射后到爆炸的时间 (s)
t_explode = t_launch + t_explode_after_launch;

% 模拟时间设置
dt = 1e-3; % 时间步长 (s)
t_sim = 0:dt:25.2; % 总模拟时间

% 初始化位置数组
M1_pos = zeros(length(t_sim), 3);
FY1_pos = zeros(length(t_sim), 3);
smoke_pos = zeros(length(t_sim), 3); % 烟雾弹位置

% 初始位置
M1_pos(1, :) = M1_start;
FY1_pos(1, :) = FY1_start;
smoke_pos(1, :) = [NaN, NaN, NaN]; % 初始时烟雾弹未发射

% 模拟运动
for i = 2:length(t_sim)
    t = t_sim(i);

    % 更新M1位置（匀速直线运动）
    M1_pos(i, :) = M1_start + v_M1_vec * t;

    % 更新FY1位置（匀速直线运动）
    FY1_pos(i, :) = FY1_start + v_FY1_vec * t;

    if  t < t_launch
        smoke_pos(i, :) = [NaN, NaN, NaN];
    end

    % 检查是否发射烟雾弹
    if t == t_launch
        % 发射时刻：记录烟雾弹初始位置和速度
        launch_pos = FY1_start + v_FY1_vec * t_launch;
        dir_to_origin = [-1,0,0]; % 指向原点的单位向量
        v_smoke = v_FY1_vec;
    end

    % 更新烟雾弹位置
    if t >= t_launch && t < t_explode
        % 计算从发射到当前时间的时间差
        t_since_launch = t - t_launch;
        % 水平方向：精确的匀速直线运动
        smoke_pos(i, 1:2) = launch_pos(1:2) + v_smoke(1:2) * t_since_launch;
        % 垂直方向：受重力影响的匀加速运动
        smoke_pos(i, 3) = launch_pos(3) + v_smoke(3) * t_since_launch - 0.5 * g * t_since_launch^2;
    end

    if t > t_explode
        break;
    end
end
[~, idx_explode] = min(abs(t_sim - t_explode));
% 找到爆炸时刻
explosion_pos(1:2) = launch_pos(1:2) + v_smoke(1:2) * (t_explode - t_launch);
explosion_pos(3) = launch_pos(3) + v_smoke(3) * (t_explode - t_launch) - 0.5 * g * (t_explode - t_launch)^2;

for i = idx_explode:length(t_sim)
    t = t_sim(i);

    % 更新M1位置（匀速直线运动）
    M1_pos(i, :) = M1_start + v_M1_vec * t;

    % 更新FY1位置（匀速直线运动）
    FY1_pos(i, :) = FY1_start + v_FY1_vec * t;
    if  t >= t_explode && t <= t_explode + 20
        smoke_pos(i, 1:2) = explosion_pos(1:2);
        smoke_pos(i, 3) = explosion_pos(3) - 3 * (t - t_explode);
    end

    if  t > t_explode + 20
        smoke_pos(i, :) = [NaN, NaN, NaN];
    end
end

fprintf('投弹坐标: (%.2f, %.2f, %.2f)\n', launch_pos(1), launch_pos(2), launch_pos(3))
fprintf('爆炸坐标: (%.2f, %.2f, %.2f)\n', explosion_pos(1), explosion_pos(2), explosion_pos(3))

%% 添加圆柱暴露时刻计算
fprintf('\n=== 圆柱暴露时间段计算 ===\n');

% 圆柱参数
cyl_center1 = [0, 200, 0]; % 底面中心1
cyl_center2 = [0, 200, 10];  % 底面中心2
cyl_radius = 7;           % 圆柱半径

% 采样圆柱表面
num_height_samples = 10;     % 高度方向采样点数
num_circle_samples = 44;    % 圆周方向采样点数

% 生成角度和高度参数（避免重复点）
angles0 = linspace(0, 2*pi, num_circle_samples+1);
angles0 = angles0(1:end-1); % 移除最后一个重复点
h_fracs0 = linspace(0, 1, num_height_samples);

% 使用meshgrid创建网格
[ANG0, HF0] = meshgrid(angles0, h_fracs0);

% 计算侧面采样点（向量化操作）
height_pos_x0 = cyl_center1(1) + HF0 * (cyl_center2(1) - cyl_center1(1));
height_pos_y0 = cyl_center1(2) + HF0 * (cyl_center2(2) - cyl_center1(2));
height_pos_z0 = cyl_center1(3) + HF0 * (cyl_center2(3) - cyl_center1(3));

side_x0 = height_pos_x0 + cyl_radius * cos(ANG0);
side_y0 = height_pos_y0 + cyl_radius * sin(ANG0);
side_z0 = height_pos_z0; % 保持高度不变

% 重塑为点列表
side_points0 = [side_x0(:), side_y0(:), side_z0(:)];

% 计算上底面采样点
top_x0 = cyl_center2(1) + cyl_radius * cos(angles0);
top_y0 = cyl_center2(2) + cyl_radius * sin(angles0);
top_z0 = cyl_center2(3) * ones(size(angles0));
top_points = [top_x0(:), top_y0(:), top_z0(:)];

% 计算下底面采样点
bottom_x0 = cyl_center1(1) + cyl_radius * cos(angles0);
bottom_y0 = cyl_center1(2) + cyl_radius * sin(angles0);
bottom_z0 = cyl_center1(3) * ones(size(angles0));
bottom_points0 = [bottom_x0(:), bottom_y0(:), bottom_z0(:)];

% 合并所有采样点
cylinder_samples = [side_points0; top_points; bottom_points0];


fprintf('圆柱表面采样点数: %d\n', size(cylinder_samples, 1));

% 从爆炸时刻开始分析
start_time_idx = idx_explode;
end_time_idx = min(length(t_sim), start_time_idx + round(20/dt)); % 分析爆炸后20秒

% 时间采样
time_indices_coarse0 = find(mod(t_sim, 1e-3) < dt/2 | mod(t_sim, 1e-3) > 0.1-dt/2);
time_indices_coarse = time_indices_coarse0(time_indices_coarse0 >= start_time_idx & time_indices_coarse0 <= end_time_idx);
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

% 找出暴露时间段
exposure_periods = [];
current_state = exposure_states(1);
start_idx = 1;

% 找出暴露时间段
exposure_periods = [];
current_state = exposure_states(1);
start_time = t_sim(time_indices_coarse(1));

for i = 2:length(exposure_states)
    current_time = t_sim(time_indices_coarse(i));

    if exposure_states(i) ~= current_state
        if current_state % 暴露状态结束（暴露 -> 被遮挡）
            % 记录上一个暴露时间段的结束
            exposure_periods = [exposure_periods; start_time,  t_sim(time_indices_coarse(i-1))];
        else % 暴露状态开始（被遮挡 -> 暴露）
            % 记录当前暴露时间段的起始
            start_time = current_time;
        end
        current_state = exposure_states(i); % 更新当前状态
    end
end

% 处理最后一段
if current_state % 最后一段是暴露状态
    exposure_periods = [exposure_periods; start_time, t_sim(time_indices_coarse(end))];
end

fprintf('\n圆柱暴露时间段:\n');
if ~isempty(exposure_periods)
    for i = 1:size(exposure_periods, 1)
        fprintf('暴露时间段 %d: %.3f - %.3f 秒 (爆炸后 %.3f - %.3f 秒)\n', ...
            i, exposure_periods(i, 1), exposure_periods(i, 2), ...
            exposure_periods(i, 1) - t_explode, exposure_periods(i, 2) - t_explode);
    end
    for i = (1:size(exposure_periods, 1)-1)
        fprintf('有效遮蔽时间段 %d: %.3f - %.3f 秒 (爆炸后 %.3f - %.3f 秒)\n', ...
            i, exposure_periods(i, 2) + dt, exposure_periods(i+1, 1) - dt, ...
            exposure_periods(i, 2)  + dt - t_explode, exposure_periods(i+1, 1)  - dt - t_explode);
    end
else
    fprintf('在模拟时间内圆柱始终被遮挡\n');
end

%% 稳定性检验
fprintf('\n=== 稳定性检验 ===\n');

% 创建更密的圆柱采样网格（使用矩阵运算）
dense_num_height = 1000;     % 高度方向更多采样点
dense_num_circle = 4400;     % 圆周方向更多采样点

% 生成角度和高度参数（避免重复点）
angles = linspace(0, 2*pi, dense_num_circle+1);
angles = angles(1:end-1); % 移除最后一个重复点
h_fracs = linspace(0, 1, dense_num_height);

% 使用meshgrid创建网格
[ANG, HFR] = meshgrid(angles, h_fracs);

% 计算侧面采样点（向量化操作）
height_pos_x = cyl_center1(1) + HFR * (cyl_center2(1) - cyl_center1(1));
height_pos_y = cyl_center1(2) + HFR * (cyl_center2(2) - cyl_center1(2));
height_pos_z = cyl_center1(3) + HFR * (cyl_center2(3) - cyl_center1(3));

side_x = height_pos_x + cyl_radius * cos(ANG);
side_y = height_pos_y + cyl_radius * sin(ANG);
side_z = height_pos_z; % 保持高度不变

% 重塑为点列表
side_points = [side_x(:), side_y(:), side_z(:)];

% 计算上底面采样点
top_x = cyl_center2(1) + cyl_radius * cos(angles);
top_y = cyl_center2(2) + cyl_radius * sin(angles);
top_z = cyl_center2(3) * ones(size(angles));
top_points = [top_x(:), top_y(:), top_z(:)];

% 计算下底面采样点
bottom_x = cyl_center1(1) + cyl_radius * cos(angles);
bottom_y = cyl_center1(2) + cyl_radius * sin(angles);
bottom_z = cyl_center1(3) * ones(size(angles));
bottom_points = [bottom_x(:), bottom_y(:), bottom_z(:)];

% 合并所有采样点
dense_cylinder_samples = [side_points; top_points; bottom_points];

fprintf('更密网格圆柱表面采样点数: %d\n', size(dense_cylinder_samples, 1));

% 找出状态改变的时间点
state_change_indices = [];
for i = 2:length(exposure_states)
    if exposure_states(i) ~= exposure_states(i-1)
        state_change_indices = [state_change_indices, i-1, i];
    end
end
state_change_indices = unique(state_change_indices);

% 检验每个状态改变点及前后一个时间点的稳定性
unstable_points = [];
for idx = state_change_indices
    % 检验前一个时间点（如果存在）
    if idx > 1
        test_time_prev = t_sim(time_indices_coarse(idx-1));
        is_prev_stable = check_exposure(test_time_prev, dense_cylinder_samples, t_explode);
        if is_prev_stable ~= exposure_states(idx-1)
            unstable_points = [unstable_points, idx-1];
        end
    end
    
    % 检验当前时间点
    test_time_current = t_sim(time_indices_coarse(idx));
    is_current_stable = check_exposure(test_time_current, dense_cylinder_samples, t_explode);
    if is_current_stable ~= exposure_states(idx)
        unstable_points = [unstable_points, idx];
    end
    
    % 检验后一个时间点（如果存在）
    if idx < length(exposure_states)
        test_time_next = t_sim(time_indices_coarse(idx+1));
        is_next_stable = check_exposure(test_time_next, dense_cylinder_samples, t_explode);
        if is_next_stable ~= exposure_states(idx+1)
            unstable_points = [unstable_points, idx+1];
        end
    end
end

% 根据不稳定点重新确定稳定的暴露时间段
stable_periods = [];
current_start = t_sim(time_indices_coarse(1));
current_state = exposure_states(1);

for i = 1:length(exposure_states)
    current_time = t_sim(time_indices_coarse(i));
    
    % 检查当前点是否为不稳定点或状态改变点
    if ismember(i, unstable_points) || (i > 1 && exposure_states(i) ~= exposure_states(i-1))
        % 结束当前时间段（如果是暴露状态）
        if current_state
            stable_periods = [stable_periods; current_start,  t_sim(time_indices_coarse(i-1))];
        end
        % 开始新的时间段
        current_start = current_time;
        current_state = exposure_states(i);
    end
    
    % 处理最后一个点
    if i == length(exposure_states) && current_state
        stable_periods = [stable_periods; current_start, current_time];
    end
end

% 输出结果
fprintf('状态改变时间点: ');
fprintf('%.3f ', t_sim(time_indices_coarse(state_change_indices)));
fprintf('\n');

fprintf('不稳定时间点: ');
if ~isempty(unstable_points)
    fprintf('%.3f ', t_sim(time_indices_coarse(unstable_points)));
else
    fprintf('无');
end
fprintf('\n');

fprintf('\n稳定暴露时间段:\n');
if ~isempty(stable_periods)
    for i = 1:size(stable_periods, 1)
        fprintf('时间段 %d: %.3f - %.3f 秒 (爆炸后 %.3f - %.3f 秒)\n', ...
            i, stable_periods(i, 1), stable_periods(i, 2), ...
            stable_periods(i, 1) - t_explode, stable_periods(i, 2) - t_explode);
    end
    for i = (1:size(stable_periods, 1)-1)
        fprintf('有效遮蔽时间段 %d: %.3f - %.3f 秒 (爆炸后 %.3f - %.3f 秒)\n', ...
            i, stable_periods(i, 2) + dt, stable_periods(i+1, 1) - dt, ...
            stable_periods(i, 2)  + dt - t_explode, stable_periods(i+1, 1)  - dt - t_explode);
    end
else
    fprintf('没有稳定的暴露时间段\n');
end

%% 检查特定时间点的暴露状态

function is_exposed = check_exposure(t_check, cylinder_samples, t_explode)
    % 定义参数
    g = 9.8; % 重力加速度
    
    % M1的初始状态
    M1_start = [20000, 0, 2000];
    v_M1 = 300;
    dir_M1 = -M1_start / norm(M1_start);
    v_M1_vec = v_M1 * dir_M1;
    
    % FY1的初始状态
    FY1_start = [17800, 0, 1800];
    v_FY1 = 120;
    dir_FY1 = [-1,0,0];
    v_FY1_vec = v_FY1 * dir_FY1;
    
    t_launch = 1.5;
    
    % 计算观察点B(M1)在t_check时刻的精确位置
    B = M1_start + v_M1_vec * t_check;
    
    % 计算烟雾球心C在t_check时刻的精确位置
    if t_check < t_launch
        % 烟雾弹还未发射
        C = [NaN, NaN, NaN];
    elseif t_check >= t_launch && t_check < t_explode
        % 烟雾弹在飞行中（抛物线运动）
        t_since_launch = t_check - t_launch;
        launch_pos = FY1_start + v_FY1_vec * t_launch;
        C_x = launch_pos(1) + v_FY1_vec(1) * t_since_launch;
        C_y = launch_pos(2) + v_FY1_vec(2) * t_since_launch;
        C_z = launch_pos(3) + v_FY1_vec(3) * t_since_launch - 0.5 * g * t_since_launch^2;
        C = [C_x, C_y, C_z];
    elseif t_check >= t_explode && t_check <= t_explode + 20
        % 烟雾弹爆炸后匀速下降
        t_since_explode = t_check - t_explode;
        explosion_pos_x = FY1_start(1) + v_FY1_vec(1) * t_explode;
        explosion_pos_y = FY1_start(2) + v_FY1_vec(2) * t_explode;
        explosion_pos_z = FY1_start(3) + v_FY1_vec(3) * (t_explode - t_launch) - 0.5 * g * (t_explode - t_launch)^2;
        C = [explosion_pos_x, explosion_pos_y, explosion_pos_z - 3 * t_since_explode];
    else
        % 烟雾已消散
        C = [NaN, NaN, NaN];
    end
    
    if isnan(C(1)) % 烟雾已消散
        is_exposed = true;
        return;
    end
    
    R = 10; % 球半径
    
    % 使用矩阵运算计算所有采样点
    n_samples = size(cylinder_samples, 1);
    
    % 计算向量 AB 和 BC（矩阵形式）
    AB = cylinder_samples - B; 
    BC = B - C; 
    
    % 计算二次方程系数（向量化）
    a = sum(AB.^2, 2); 
    b = 2 * sum(AB .* BC, 2); 
    c = sum(BC.^2, 2) - R^2; 

    % 计算判别式
    discriminant = b.^2 - 4 * a * c;
    
    % 找出有实数解的点
    valid_idx = discriminant >= 0;
    
    % 初始化所有点都为暴露状态
    is_obscured = false(n_samples, 1);
    
    % 只处理有实数解的点
    if any(valid_idx)
        a_valid = a(valid_idx);
        b_valid = b(valid_idx);
        discriminant_valid = discriminant(valid_idx);
        
        % 计算解
        s1 = (-b_valid + sqrt(discriminant_valid)) ./ (2 * a_valid);
        s2 = (-b_valid - sqrt(discriminant_valid)) ./ (2 * a_valid);
        
        % 检查解是否在线段 [0,1] 上（添加数值容差）
        obscured_mask = (s1 >= -1e-6 & s1 <= 1+1e-6) | (s2 >= -1e-6 & s2 <= 1+1e-6);
        
        % 更新遮挡状态
        is_obscured(valid_idx) = obscured_mask;
    end
    
    % 只要有一个点没有被遮挡，圆柱就暴露
    is_exposed = any(~is_obscured);
end
