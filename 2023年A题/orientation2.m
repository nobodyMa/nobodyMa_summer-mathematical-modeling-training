function results = orientation2(params)
% 计算定日镜场性能
% 输入：params - 参数结构体，必须包含mirror_positions字段
% 输出：results - 结果结构体

% 检查必需的输入参数
if ~isfield(params, 'mirror_positions')
    error('参数结构体必须包含mirror_positions字段');
end

%% 1. 计算太阳位置
[sun_alpha, sun_gamma] = calculate_sun_position(params);

%% 2. 使用输入的镜子位置
mirror_config = process_mirror_config(params);

%% 3. 计算法向量和余弦效率
[orientations, cosine_efficiencies] = calculate_mirror_orientations(...
    mirror_config.mirror_positions, sun_alpha, sun_gamma, params);

%% 4. 计算性能指标
performance = calculate_performance_metrics(...
    mirror_config, cosine_efficiencies, params);

%% 5. 整理结果
results = struct();
results.sun_alpha = sun_alpha;
results.sun_gamma = sun_gamma;
results.mirror_config = mirror_config;
results.orientations = orientations;
results.cosine_efficiencies = cosine_efficiencies;
results.performance = performance;

end

%% 子函数：计算太阳位置
function [alpha_s_results, gamma_s_results] = calculate_sun_position(params)
% 计算每个时刻的太阳高度角和方位角

D_list = params.D_list;
times = params.times;
phi = params.phi;

alpha_s_results = zeros(length(D_list), length(times));
gamma_s_results = zeros(length(D_list), length(times));

for m = 1:length(D_list)
    D = D_list(m);
    for t_idx = 1:length(times)
        ST = times(t_idx);
        
        % 计算太阳赤纬角
        sin_delta = sin(2*pi*D/365) * sin(deg2rad(23.45));
        delta = asin(sin_delta);
        
        % 计算太阳时角
        omega = (pi/12) * (ST - 12);
        
        % 计算太阳高度角
        sin_alpha_s = cos(delta)*cos(phi)*cos(omega) + sin(delta)*sin(phi);
        alpha_s = asin(sin_alpha_s);
        
        % 计算太阳方位角
        cos_gamma_s = (sin(delta) - sin(alpha_s)*sin(phi)) / (cos(alpha_s)*cos(phi));
        cos_gamma_s = max(-1, min(1, cos_gamma_s)); % 限制范围
        gamma_s = acos(cos_gamma_s);
        
        % 根据时角调整方位角
        if omega > 0
            gamma_s = 2*pi - gamma_s;
        end
        
        alpha_s_results(m, t_idx) = alpha_s;
        gamma_s_results(m, t_idx) = gamma_s;
    end
end
end

%% 子函数：处理镜子配置
function mirror_config = process_mirror_config(params)
% 处理输入的镜子配置信息

mirror_positions = params.mirror_positions;
num_mirrors = size(mirror_positions, 1);

% 如果提供了镜子尺寸，使用提供的尺寸
if isfield(params, 'mirror_width') && isfield(params, 'mirror_height')
    mirror_width = params.mirror_width;
    mirror_height = params.mirror_height;
else
    % 默认尺寸（如果没有提供）
    mirror_width = 6;
    mirror_height = 6;
    fprintf('警告：未提供镜子尺寸，使用默认尺寸 %.1f×%.1fm\n', mirror_width, mirror_height);
end

% 计算总面积
total_area = num_mirrors * mirror_width * mirror_height;

% 创建配置结构
mirror_config = struct();
mirror_config.mirror_width = mirror_width;
mirror_config.mirror_height = mirror_height;
mirror_config.mirror_positions = mirror_positions;
mirror_config.num_mirrors = num_mirrors;
mirror_config.total_area = total_area;

fprintf('镜子数量: %d, 总面积: %.1f m²\n', num_mirrors, total_area);
end

%% 子函数：计算镜子法向量和余弦效率
function [orientations, cosine_efficiencies] = calculate_mirror_orientations(...
    mirror_positions, sun_alpha, sun_gamma, params)

num_mirrors = size(mirror_positions, 1);
num_months = size(sun_alpha, 1);
num_times = size(sun_alpha, 2);
collector_center = params.collector_center;

orientations = zeros(num_months, num_times, num_mirrors, 3);
cosine_efficiencies = zeros(num_months, num_times, num_mirrors);

for m = 1:num_months
    for t_idx = 1:num_times
        alpha_s = sun_alpha(m, t_idx);
        gamma_s = sun_gamma(m, t_idx);
        
        % 太阳方向向量
        sun_direction = -[sin(gamma_s) * cos(alpha_s), ...
                         cos(gamma_s) * cos(alpha_s), ...
                         sin(alpha_s)];
        
        for i = 1:num_mirrors
            % 镜子到集热器向量
            mirror_to_collector = collector_center - mirror_positions(i, :);
            mirror_to_collector = mirror_to_collector / norm(mirror_to_collector);
            
            % 入射光线方向
            incident_direction = sun_direction / norm(sun_direction);
            
            % 反射光线方向
            reflection_direction = mirror_to_collector;
            
            % 计算法向量
            normal_vector = reflection_direction - incident_direction;
            normal_vector = normal_vector / norm(normal_vector);
            
            if normal_vector(3) < 0
                normal_vector = -normal_vector;
            end
            
            orientations(m, t_idx, i, :) = normal_vector;
            
            % 计算余弦效率
            cosine_efficiency = dot(normal_vector, -incident_direction);
            cosine_efficiency = max(0, min(1, cosine_efficiency));
            cosine_efficiencies(m, t_idx, i) = cosine_efficiency;
        end
    end
end
end

%% 子函数：计算性能指标
function performance = calculate_performance_metrics(...
    config, cosine_efficiencies, params)

num_mirrors = config.num_mirrors;
mirror_width = config.mirror_width;
mirror_height = config.mirror_height;

% 计算年平均余弦效率
annual_cosine_efficiency = zeros(num_mirrors, 1);
for i = 1:num_mirrors
    annual_cosine_efficiency(i) = mean(cosine_efficiencies(:, :, i), 'all');
end

% 计算性能指标
total_mirror_area = num_mirrors * mirror_width * mirror_height;
average_annual_efficiency = mean(annual_cosine_efficiency);
annual_effective_area = total_mirror_area * average_annual_efficiency;

performance = struct();
performance.total_mirror_area = total_mirror_area;
performance.annual_cosine_efficiency = annual_cosine_efficiency;
performance.average_annual_efficiency = average_annual_efficiency;
performance.annual_effective_area = annual_effective_area;
performance.efficiency_stats = struct(...
    'min', min(annual_cosine_efficiency), ...
    'max', max(annual_cosine_efficiency), ...
    'mean', mean(annual_cosine_efficiency), ...
    'std', std(annual_cosine_efficiency));
end