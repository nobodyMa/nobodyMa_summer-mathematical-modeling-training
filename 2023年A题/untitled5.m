%% 需要在文件开头添加的全局变量声明（放在最前面）
global mirror_positions collector_center D_list times phi

% 设置全局参数
collector_center = [0, 0, 80];
D_list = 1:12;  % 月份
times = [9, 10.5, 12, 13.5, 15];  % 时间点
phi = deg2rad(39.4);  % 纬度（北京）

% 保存原始镜子位置（用于优化过程中调整安装高度）
mirror_positions = orientation2(params);  % 假设原始数据中的变量名
% 优化参数设置
mirror_width_range = [2, 8];  % 镜面宽度范围
mirror_height_range = [2, 8]; % 镜面高度范围

% 优化选项
options = optimoptions('fmincon', 'Display', 'iter', 'Algorithm', 'sqp', ...
                      'MaxFunctionEvaluations', 100, 'StepTolerance', 1e-3);

% 初始值（取范围中间值）
x0 = [mean(mirror_width_range), mean(mirror_height_range)];

% 变量边界
lb = [2, 2];
ub = [8, 8];

% 线性不等式约束：镜面宽度 >= 镜面高度
A = [-1, 1];  % -width + height <= 0  => width >= height
b = 0;

% 运行优化
[x_opt, fval, exitflag] = fmincon(@objective_function, x0, A, b, [], [], lb, ub, ...
                                 @nonlinear_constraints, options);

% 输出优化结果
fprintf('\n=== 优化结果 ===\n');
fprintf('最优镜面宽度: %.2f m\n', x_opt(1));
fprintf('最优镜面高度: %.2f m\n', x_opt(2));
fprintf('最优安装高度: %.2f m\n', max(0.5*x_opt(2), 2));
fprintf('最大单位面积年平均输出热功率: %.4f kW/m²\n', -fval);
fprintf('优化状态: %d\n', exitflag);

% 用最优参数重新计算详细结果
[avg_power_per_area, avg_total_power] = objective_function(x_opt);
fprintf('年平均输出热功率: %.4f MW\n', avg_total_power);

%% 目标函数

function [avg_power_per_area, avg_total_power] = objective_function(x)
    mirror_width = x(1);
    mirror_height = x(2);
    installation_height = max(0.5 * mirror_height, 2);
    
    fprintf('评估参数: 宽度=%.2fm, 高度=%.2fm, 安装高度=%.2fm\n', ...
            mirror_width, mirror_height, installation_height);
    
    % 更新镜子位置（调整安装高度）
    mirror_positions_updated = mirror_positions;
    mirror_positions_updated(:, 3) = installation_height;
    
    % 设置参数
    params = struct();
    params.mirror_positions = mirror_positions_updated;
    params.mirror_width = mirror_width;
    params.mirror_height = mirror_height;
    params.collector_center = collector_center;
    params.D_list = D_list;
    params.times = times;
    params.phi = phi;
    
    % 调用 orientation2 计算基础参数
    results = orientation2(params);
    
    % 使用 untitled5 的完整计算逻辑
    collector_radius = 3.5;
    collector_height = 8;
    cone_half_angle = 4.65e-3;
    mirror_area = mirror_width * mirror_height;
    sun_ray_height = 8;
    num_mirrors = size(mirror_positions_updated, 1);
    
    % 初始化结果存储数组
    num_months = 12;
    num_times = 5;
    total_power_results = zeros(num_months, num_times);
    total_effective_area_results = zeros(num_months, num_times);
    optical_efficiency_results = zeros(num_months, num_times);
    eta_cos_results = zeros(num_months, num_times);
    eta_sb_results = zeros(num_months, num_times);
    eta_trunc_results = zeros(num_months, num_times);
    
    % 获取太阳位置和法向量
    alpha_s_results = results.sun_alpha;
    gamma_s_results = results.sun_gamma;
    orientations = results.orientations;
    
    % 并行计算所有月份和时间点
    parfor month_idx = 1:num_months
        month_power = zeros(1, num_times);
        month_effective_area = zeros(1, num_times);
        month_optical_eff = zeros(1, num_times);
        month_eta_cos = zeros(1, num_times);
        month_eta_sb = zeros(1, num_times);
        month_eta_trunc = zeros(1, num_times);
        
        for time_idx = 1:num_times
            fprintf('计算月份: %d, 时间: %.1f\n', month_idx, times(time_idx));

            %% 预计算镜子局部坐标系
            mirror_normals = squeeze(orientations(month_idx, time_idx, :, :));
            [u_axes, v_axes] = precompute_mirror_coordinates(mirror_normals);

            %% 获取太阳方向
            alpha_s = alpha_s_results(month_idx, time_idx);
            gamma_s = gamma_s_results(month_idx, time_idx);
            sun_direction = -calculate_sun_direction_corrected(alpha_s, gamma_s);
            sun_to_ground = sun_direction;

            %% 划分镜子到网格小区域（基于太阳方向）
            max_shadow = ceil((mirror_positions_updated(1,3) + 0.5 * mirror_height * cos(alpha_s)) / tan(alpha_s));

            sun_xy_direction = sun_direction(1:2);
            sun_xy_direction = sun_xy_direction / norm(sun_xy_direction);
            perp_sun_direction = [-sun_xy_direction(2), sun_xy_direction(1)];

            mirror_xy = mirror_positions_updated(:, 1:2);
            parallel_coords = mirror_xy * sun_xy_direction';
            perpendicular_coords = mirror_xy * perp_sun_direction';

            parallel_min = min(parallel_coords) - max_shadow;
            parallel_max = max(parallel_coords) + max_shadow;
            perpendicular_min = min(perpendicular_coords) - max_shadow;
            perpendicular_max = max(perpendicular_coords) + max_shadow;

            num_parallel_cells = ceil((parallel_max - parallel_min) / max_shadow);
            num_perpendicular_cells = ceil((perpendicular_max - perpendicular_min) / max_shadow);

            mirror_grid = cell(num_parallel_cells, num_perpendicular_cells);

            for i = 1:size(mirror_positions_updated, 1)
                parallel_coord = parallel_coords(i);
                perpendicular_coord = perpendicular_coords(i);

                parallel_idx = floor((parallel_coord - parallel_min) / max_shadow) + 1;
                perpendicular_idx = floor((perpendicular_coord - perpendicular_min) / max_shadow) + 1;

                parallel_idx = max(1, min(parallel_idx, num_parallel_cells));
                perpendicular_idx = max(1, min(perpendicular_idx, num_perpendicular_cells));

                mirror_grid{parallel_idx, perpendicular_idx} = [mirror_grid{parallel_idx, perpendicular_idx}, i];
            end

            %% 第一阶段：均匀正交网格采样
            grid_size = 700+2*max_shadow;
            grid_resolution = 2;
            x_range = -grid_size/2:grid_resolution:grid_size/2;
            y_range = -grid_size/2:grid_resolution:grid_size/2;
            [X, Y] = meshgrid(x_range, y_range);

            ground_inner_radius = 100-max_shadow;
            ground_outer_radius = 350+max_shadow;

            R = sqrt(X.^2 + Y.^2);
            ring_mask = (R >= ground_inner_radius) & (R <= ground_outer_radius);
            ring_indices = find(ring_mask);
            ring_X = X(ring_mask);
            ring_Y = Y(ring_mask);
            total_rays = numel(ring_X);

            ray_positions = zeros(total_rays, 3);
            ray_directions = repmat(sun_to_ground, total_rays, 1);
            ground_points = zeros(total_rays, 3);
            parallel_coords_precomputed = zeros(total_rays, 1);
            perpendicular_coords_precomputed = zeros(total_rays, 1);
            parallel_indices_precomputed = zeros(total_rays, 1);
            perpendicular_indices_precomputed = zeros(total_rays, 1);

            for ray_idx = 1:total_rays
                ground_x = ring_X(ray_idx);
                ground_y = ring_Y(ray_idx);
                ground_point = [ground_x, ground_y, 0];
                ground_points(ray_idx, :) = ground_point;

                parallel_coord = ground_point(1:2) * sun_xy_direction';
                perpendicular_coord = ground_point(1:2) * perp_sun_direction';
                parallel_coords_precomputed(ray_idx) = parallel_coord;
                perpendicular_coords_precomputed(ray_idx) = perpendicular_coord;

                parallel_idx = floor((parallel_coord - parallel_min) / max_shadow) + 1;
                perpendicular_idx = floor((perpendicular_coord - perpendicular_min) / max_shadow) + 1;
                parallel_indices_precomputed(ray_idx) = max(1, min(parallel_idx, num_parallel_cells));
                perpendicular_indices_precomputed(ray_idx) = max(1, min(perpendicular_idx, num_perpendicular_cells));

                if abs(sun_to_ground(3)) > 1e-6
                    t = (0 - sun_ray_height) / sun_to_ground(3);
                    ray_pos = ground_point - t * sun_to_ground;
                    ray_pos(3) = sun_ray_height;
                else
                    ray_pos = ground_point;
                end

                ray_positions(ray_idx, :) = ray_pos;
            end

            ray_valid = false(total_rays, 1);
            ideal_ray_possible_mirrors = cell(total_rays, 1);
            ray_hit_mirror = zeros(total_rays, 1);

            for ray_idx = 1:total_rays
                ray_pos = ray_positions(ray_idx, :);
                ray_dir = ray_directions(ray_idx, :);

                parallel_idx = parallel_indices_precomputed(ray_idx);
                perpendicular_idx = perpendicular_indices_precomputed(ray_idx);

                mirrors_to_check = [];
                for dp = -1:1
                    for dperp = -1:1
                        np = parallel_idx + dp;
                        nperp = perpendicular_idx + dperp;
                        if np >= 1 && np <= num_parallel_cells && nperp >= 1 && nperp <= num_perpendicular_cells
                            mirrors_to_check = [mirrors_to_check, mirror_grid{np, nperp}];
                        end
                    end
                end

                possible_mirrors = [];
                closest_mirror = 0;
                closest_distance = inf;

                for mirror_idx = mirrors_to_check
                    mirror_center = mirror_positions_updated(mirror_idx, :);
                    normal_vector = mirror_normals(mirror_idx, :);

                    [intersects, point] = ray_plane_intersection(ray_pos, ray_dir, mirror_center, normal_vector);

                    if intersects
                        if is_point_in_rectangle_fast(point, mirror_center, u_axes(mirror_idx, :), v_axes(mirror_idx, :), mirror_width, mirror_height)
                            distance = norm(point - ray_pos);
                            possible_mirrors = [possible_mirrors, mirror_idx];

                            if distance < closest_distance
                                closest_distance = distance;
                                closest_mirror = mirror_idx;
                            end
                        end
                    end
                end

                ideal_ray_possible_mirrors{ray_idx} = possible_mirrors;

                if closest_mirror > 0
                    ray_hit_mirror(ray_idx) = closest_mirror;
                    ray_valid(ray_idx) = true;
                end
            end

            ideal_rays_per_mirror = zeros(num_mirrors, 1);
            for ray_idx = 1:total_rays
                possible_mirrors = ideal_ray_possible_mirrors{ray_idx};
                for mirror_idx = possible_mirrors
                    ideal_rays_per_mirror(mirror_idx) = ideal_rays_per_mirror(mirror_idx) + 1;
                end
            end

            actual_rays_per_mirror = zeros(num_mirrors, 1);
            for i = 1:num_mirrors
                actual_rays_per_mirror(i) = sum(ray_hit_mirror == i);
            end

            eta_cos_mirror = zeros(num_mirrors, 1);
            for i = 1:num_mirrors
                if ideal_rays_per_mirror(i) > 0
                    normal_vector = mirror_normals(i, :);
                    eta_cos_mirror(i) = abs(dot(normal_vector, sun_direction));
                else
                    eta_cos_mirror(i) = 0;
                end
            end

            point_area = grid_resolution^2;
            cos_sun_ground_angle = dot([0, 0, 1], sun_direction);
            total_ground_projected_area = point_area * total_rays * cos_sun_ground_angle;

            effective_area_mirror = zeros(num_mirrors, 1);
            for i = 1:num_mirrors
                if ideal_rays_per_mirror(i) > 0
                    effective_area_mirror(i) = mirror_area * (actual_rays_per_mirror(i) / ideal_rays_per_mirror(i));
                else
                    effective_area_mirror(i) = 0;
                end
            end

            valid_mirrors = ideal_rays_per_mirror > 0;
            if ~any(valid_mirrors)
                continue;
            end

            %% 第二阶段：确定性均匀网格反射光线追迹
            eta_sb_mirror = zeros(num_mirrors, 1);
            eta_trunc_mirror = zeros(num_mirrors, 1);
            optical_efficiency_mirror = zeros(num_mirrors, 1);
            power_output_mirror = zeros(num_mirrors, 1);

            for mirror_idx = 1:num_mirrors
                if actual_rays_per_mirror(mirror_idx) == 0
                    continue;
                end

                mirror_pos = mirror_positions_updated(mirror_idx, :);
                normal_vector = mirror_normals(mirror_idx, :);

                distance = norm(collector_center - mirror_pos);
                eta_at = 0.99321 - 0.0001176 * distance + 1.97e-8 * distance^2;

                ideal_reflection = sun_direction - 2 * dot(normal_vector, sun_direction) * normal_vector;
                ideal_reflection = ideal_reflection / norm(ideal_reflection);

                hit_count = 0;
                total_reflection_rays = 0;
                unblocked_axis_count = 0;

                ray_indices = find(ray_hit_mirror == mirror_idx);

                for ray_idx = ray_indices'
                    incident_point = calculate_intersection_point(ray_positions(ray_idx, :), ...
                                                                 ray_directions(ray_idx, :), ...
                                                                 mirror_pos, normal_vector);

                    is_axis_blocked = check_axis_blocked(incident_point, ideal_reflection, mirror_idx, ...
                                                        mirror_positions_updated, mirror_normals, u_axes, v_axes, ...
                                                        mirror_width, mirror_height, mirror_grid, ...
                                                        parallel_min, perpendicular_min, max_shadow, ...
                                                        sun_xy_direction, perp_sun_direction, ...
                                                        num_parallel_cells, num_perpendicular_cells);

                    if ~is_axis_blocked
                        unblocked_axis_count = unblocked_axis_count + 1;

                        if check_collector_hit(incident_point, ideal_reflection, collector_center, ...
                                              collector_radius, collector_height)
                            hit_count = hit_count + 1;
                        end
                        total_reflection_rays = total_reflection_rays + 1;
                    end
                end

                if total_reflection_rays > 0
                    eta_sb_mirror(mirror_idx) = unblocked_axis_count / total_reflection_rays;

                    if unblocked_axis_count > 0
                        eta_trunc_mirror(mirror_idx) = hit_count / unblocked_axis_count;
                    else
                        eta_trunc_mirror(mirror_idx) = 0;
                    end
                else
                    eta_sb_mirror(mirror_idx) = 0;
                    eta_trunc_mirror(mirror_idx) = 0;
                end

                optical_efficiency_mirror(mirror_idx) = eta_cos_mirror(mirror_idx) * eta_at * eta_sb_mirror(mirror_idx) * eta_trunc_mirror(mirror_idx) * 0.92;
                power_output_mirror(mirror_idx) = calculate_DNI(alpha_s, 3.0) * effective_area_mirror(mirror_idx) * optical_efficiency_mirror(mirror_idx);
            end

            %% 存储结果
            month_power(time_idx) = sum(power_output_mirror);
            month_effective_area(time_idx) = sum(effective_area_mirror);

            valid_optical = optical_efficiency_mirror(optical_efficiency_mirror > 0);
            valid_eta_cos = eta_cos_mirror(eta_cos_mirror > 0);
            valid_eta_sb = eta_sb_mirror(eta_sb_mirror > 0);
            valid_eta_trunc = eta_trunc_mirror(eta_trunc_mirror > 0);

            if ~isempty(valid_optical)
                month_optical_eff(time_idx) = mean(valid_optical);
                month_eta_cos(time_idx) = mean(valid_eta_cos);
                month_eta_sb(time_idx) = mean(valid_eta_sb);
                month_eta_trunc(time_idx) = mean(valid_eta_trunc);
            end
        end
        
        total_power_results(month_idx, :) = month_power;
        total_effective_area_results(month_idx, :) = month_effective_area;
        optical_efficiency_results(month_idx, :) = month_optical_eff;
        eta_cos_results(month_idx, :) = month_eta_cos;
        eta_sb_results(month_idx, :) = month_eta_sb;
        eta_trunc_results(month_idx, :) = month_eta_trunc;
    end
    
    % 计算年平均指标
    total_mirror_area = num_mirrors * mirror_area;
    avg_total_power = mean(total_power_results(:)) / 1e6; % MW
    avg_power_per_area = avg_total_power / total_mirror_area * 1e3; % kW/m²
    
    % 目标是最小化负的功率密度（即最大化功率密度）
    avg_power_per_area = -avg_power_per_area;
end

%% 非线性约束函数
function [c, ceq] = nonlinear_constraints(x)
    mirror_width = x(1);
    mirror_height = x(2);
    installation_height = max(0.5 * mirror_height, 2);
    
    % 更新镜子位置
    mirror_positions_updated = mirror_positions;
    mirror_positions_updated(:, 3) = installation_height;
    
    % 设置参数
    params = struct();
    params.mirror_positions = mirror_positions_updated;
    params.mirror_width = mirror_width;
    params.mirror_height = mirror_height;
    params.collector_center = collector_center;
    params.D_list = D_list;
    params.times = times;
    params.phi = phi;
    
    % 调用 orientation2 计算
    results = orientation2(params);
    
    % 估算年平均输出热功率（简化计算）
    total_mirror_area = size(mirror_positions_updated, 1) * mirror_width * mirror_height;
    avg_cosine_efficiency = mean(results.cosine_efficiencies(:));
    avg_power_estimate = total_mirror_area * avg_cosine_efficiency * 0.7 * 800 / 1e6; % MW
    
    % 不等式约束：年平均输出热功率 > 60MW
    c = 60 - avg_power_estimate; % c <= 0 满足约束
    
    % 等式约束（无）
    ceq = [];
end


