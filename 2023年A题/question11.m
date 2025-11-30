% 加载预计算数据
load('orientation1.mat');
fprintf('orientation1.mat数据加载完成，维度：%d个月份 × %d个时刻 × %d个镜子\n', ...
        size(orientations, 1), size(orientations, 2), size(orientations, 3));

% 参数设置
collector_center = [0, 0, 80];          % 集热器中心坐标
collector_radius = 3.5;                 % 集热器半径 (直径7m)
collector_height = 8;                   % 集热器高度
cone_half_angle = 4.65e-3;              % 锥形半角 4.65 mrad
mirror_width = 6;                       % 镜面宽度
mirror_height = 6;                      % 镜面高度
mirror_area = mirror_width * mirror_height; % 单镜面积
sun_ray_height = 8;                     % 太阳光线起点高度
num_mirrors = size(mirror_positions, 1);

% 初始化结果存储数组
num_months = 12;
num_times = 5;
total_power_results = zeros(num_months, num_times);
total_effective_area_results = zeros(num_months, num_times);
optical_efficiency_results = zeros(num_months, num_times);
eta_cos_results = zeros(num_months, num_times);
eta_sb_results = zeros(num_months, num_times);
eta_trunc_results = zeros(num_months, num_times);

% 预计算均匀锥形采样方向（55条光线：中心光轴+54条）
[cone_directions, center_direction, cone_theta, cone_phi] = uniform_cone_sampling_55rays(cone_half_angle);

% 并行计算所有月份和时间点
parfor month_idx = 1:num_months
    for time_idx = 1:num_times
        fprintf('计算月份: %s, 时间: %.1f\n', months{month_idx}, times(time_idx));

        %% 预计算镜子局部坐标系
        mirror_normals = squeeze(orientations(month_idx, time_idx, :, :));
        [u_axes, v_axes] = precompute_mirror_coordinates(mirror_normals);

        %% 获取太阳方向
        alpha_s = alpha_s_results(month_idx, time_idx);
        gamma_s = gamma_s_results(month_idx, time_idx);
        sun_direction = -calculate_sun_direction_corrected(alpha_s, gamma_s);
        sun_to_ground = sun_direction;  % 太阳到地面的方向

        %% 划分镜子到网格小区域（基于太阳方向）
        % 计算max_shadow（阴影最大长度）
        max_shadow = ceil((mirror_positions(1,3) + 0.5 * mirror_height * cos(alpha_s)) / tan(alpha_s));

        % 计算太阳方向的单位向量（在xy平面）
        sun_xy_direction = sun_direction(1:2);
        sun_xy_direction = sun_xy_direction / norm(sun_xy_direction);

        % 计算与太阳方向垂直的单位向量
        perp_sun_direction = [-sun_xy_direction(2), sun_xy_direction(1)];

        % 获取所有镜子的xy坐标
        mirror_xy = mirror_positions(:, 1:2);

        % 将镜子坐标投影到与太阳方向平行和垂直的坐标系
        parallel_coords = mirror_xy * sun_xy_direction';
        perpendicular_coords = mirror_xy * perp_sun_direction';

        % 确定网格范围（覆盖所有镜子投影坐标）
        parallel_min = min(parallel_coords) - max_shadow;
        parallel_max = max(parallel_coords) + max_shadow;
        perpendicular_min = min(perpendicular_coords) - max_shadow;
        perpendicular_max = max(perpendicular_coords) + max_shadow;

        % 计算网格数量
        num_parallel_cells = ceil((parallel_max - parallel_min) / max_shadow);
        num_perpendicular_cells = ceil((perpendicular_max - perpendicular_min) / max_shadow);

        % 初始化网格：每个单元格存储该区域内的镜子索引
        mirror_grid = cell(num_parallel_cells, num_perpendicular_cells);

        % 将每个镜子分配到对应的网格单元格
        for i = 1:size(mirror_positions, 1)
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
        grid_resolution = 0.4;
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

        % 初始化光线位置和方向数组
        ray_positions = zeros(total_rays, 3);
        ray_directions = repmat(sun_to_ground, total_rays, 1);

        % 预计算地面点、投影坐标和网格索引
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

        % 初始化计数数组
        ray_valid = false(total_rays, 1);
        ideal_ray_possible_mirrors = cell(total_rays, 1);
        ray_hit_mirror = zeros(total_rays, 1);

        % 对每条光线进行检测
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
                mirror_center = mirror_positions(mirror_idx, :);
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

        % 计算每个镜子的理想接收光线数（不考虑遮挡）
        ideal_rays_per_mirror = zeros(num_mirrors, 1);
        for ray_idx = 1:total_rays
            possible_mirrors = ideal_ray_possible_mirrors{ray_idx};
            for mirror_idx = possible_mirrors
                ideal_rays_per_mirror(mirror_idx) = ideal_rays_per_mirror(mirror_idx) + 1;
            end
        end

        % 计算每个镜子的实际接收光线数（考虑遮挡）
        actual_rays_per_mirror = zeros(num_mirrors, 1);
        for i = 1:num_mirrors
            actual_rays_per_mirror(i) = sum(ray_hit_mirror == i);
        end

        % 计算每个镜子的余弦效率
        eta_cos = zeros(num_mirrors, 1);
        for i = 1:num_mirrors
            if ideal_rays_per_mirror(i) > 0
                normal_vector = mirror_normals(i, :);
                eta_cos(i) = abs(dot(normal_vector, sun_direction));
            else
                eta_cos(i) = 0;
            end
        end

        % 计算每个网格点的面积权重
        point_area = grid_resolution^2;
        cos_sun_ground_angle = dot([0, 0, 1], sun_direction);
        total_ground_projected_area = point_area * total_rays * cos_sun_ground_angle;

        % 计算有效采光面积
        effective_area = zeros(num_mirrors, 1);
        for i = 1:num_mirrors
            if ideal_rays_per_mirror(i) > 0
                effective_area(i) = mirror_area * (actual_rays_per_mirror(i) / ideal_rays_per_mirror(i));
            else
                effective_area(i) = 0;
            end
        end

        % 统计结果
        valid_mirrors = ideal_rays_per_mirror > 0;
        if ~any(valid_mirrors)
            continue;
        end

        %% 第二阶段：确定性均匀网格反射光线追迹（考虑光轴遮挡）
        eta_sb = zeros(num_mirrors, 1);
        eta_trunc = zeros(num_mirrors, 1);
        optical_efficiency = zeros(num_mirrors, 1);
        power_output = zeros(num_mirrors, 1);

        for mirror_idx = 1:num_mirrors
            if actual_rays_per_mirror(mirror_idx) == 0
                continue;
            end

            mirror_pos = mirror_positions(mirror_idx, :);
            normal_vector = mirror_normals(mirror_idx, :);

            % 计算大气透射率
            distance = norm(collector_center - mirror_pos);
            eta_at = 0.99321 - 0.0001176 * distance + 1.97e-8 * distance^2;

            % 计算理想反射方向
            ideal_reflection = sun_direction - 2 * dot(normal_vector, sun_direction) * normal_vector;
            ideal_reflection = ideal_reflection / norm(ideal_reflection);

            % 初始化计数
            hit_count = 0;
            total_reflection_rays = 0;
            unblocked_axis_count = 0;

            % 对实际照射到这个镜子的每条入射光线
            ray_indices = find(ray_hit_mirror == mirror_idx);

            for ray_idx = ray_indices'
                incident_point = calculate_intersection_point(ray_positions(ray_idx, :), ...
                                                             ray_directions(ray_idx, :), ...
                                                             mirror_pos, normal_vector);

                % 检查光轴方向是否被其他镜子遮挡
                is_axis_blocked = check_axis_blocked(incident_point, ideal_reflection, mirror_idx, ...
                                                    mirror_positions, mirror_normals, u_axes, v_axes, ...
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

                    for ref_idx = 1:size(cone_directions, 1)
                        local_reflected_dir = cone_directions(ref_idx, :);
                        reflected_dir = transform_local_to_world(local_reflected_dir, normal_vector, sun_direction);

                        if check_collector_hit(incident_point, reflected_dir, collector_center, ...
                                              collector_radius, collector_height)
                            hit_count = hit_count + 1;
                        end
                        total_reflection_rays = total_reflection_rays + 1;
                    end
                end
            end

            if total_reflection_rays > 0
                eta_sb(mirror_idx) = unblocked_axis_count * 55 / total_reflection_rays;

                if unblocked_axis_count > 0
                    eta_trunc(mirror_idx) = hit_count / (unblocked_axis_count * 55);
                else
                    eta_trunc(mirror_idx) = 0;
                end
            else
                eta_sb(mirror_idx) = 0;
                eta_trunc(mirror_idx) = 0;
            end

            optical_efficiency(mirror_idx) = eta_cos(mirror_idx) * eta_at * eta_sb(mirror_idx) * eta_trunc(mirror_idx) * 0.92;
            power_output(mirror_idx) = calculate_DNI(alpha_s, 3.0) * effective_area(mirror_idx) * optical_efficiency(mirror_idx);
        end

        %% 存储结果
        total_power_results(month_idx, time_idx) = sum(power_output);
        total_effective_area_results(month_idx, time_idx) = sum(effective_area);

        % 计算平均效率
        valid_optical = optical_efficiency(optical_efficiency > 0);
        valid_eta_cos = eta_cos(eta_cos > 0);
        valid_eta_sb = eta_sb(eta_sb > 0);
        valid_eta_trunc = eta_trunc(eta_trunc > 0);

        if ~isempty(valid_optical)
            optical_efficiency_results(month_idx, time_idx) = mean(valid_optical);
            eta_cos_results(month_idx, time_idx) = mean(valid_eta_cos);
            eta_sb_results(month_idx, time_idx) = mean(valid_eta_sb);
            eta_trunc_results(month_idx, time_idx) = mean(valid_eta_trunc);
        end
    end
end

%% 计算年平均指标
total_mirror_area = num_mirrors * mirror_area;

avg_total_power = mean(total_power_results(:)) / 1e3; % MW
avg_total_effective_area = mean(total_effective_area_results(:));
avg_optical_efficiency = mean(optical_efficiency_results(optical_efficiency_results > 0));
avg_eta_cos = mean(eta_cos_results(eta_cos_results > 0));
avg_eta_sb = mean(eta_sb_results(eta_sb_results > 0));
avg_eta_trunc = mean(eta_trunc_results(eta_trunc_results > 0));
avg_power_per_area = avg_total_power/ total_mirror_area*1e3; % kW/m²

%% 输出年平均结果
fprintf('\n=== 年平均计算结果 ===\n');
fprintf('年平均输出热功率: %.4f MW\n', avg_total_power);
fprintf('年平均总有效采光面积: %.2f m²\n', avg_total_effective_area);
fprintf('年平均光学效率: %.4f\n', avg_optical_efficiency);
fprintf('年平均余弦效率: %.4f\n', avg_eta_cos);
fprintf('年平均阴影遮挡效率: %.4f\n', avg_eta_sb);
fprintf('年平均集热器截断效率: %.4f\n', avg_eta_trunc);
fprintf('单位面积镜面年平均输出热功率: %.4f kW/m²\n', avg_power_per_area);


%% 计算每月平均指标
month_names = {'1月', '2月', '3月', '4月', '5月', '6月', '7月', '8月', '9月', '10月', '11月', '12月'};
monthly_avg_power = mean(total_power_results, 2) / 1e3; % MW
monthly_avg_effective_area = mean(total_effective_area_results, 2);
monthly_avg_optical_efficiency = mean(optical_efficiency_results, 2);
monthly_avg_eta_cos = mean(eta_cos_results, 2);
monthly_avg_eta_sb = mean(eta_sb_results, 2);
monthly_avg_eta_trunc = mean(eta_trunc_results, 2);
monthly_avg_power_per_area = 1e3*monthly_avg_power ./ total_mirror_area; % kW/m²

%% 可视化曲线
% 各项效率对比
figure;
hold on;
plot(1:12, monthly_avg_optical_efficiency, 'r-p', 'LineWidth', 2, 'MarkerSize', 6, 'DisplayName', '光学效率');
plot(1:12, monthly_avg_eta_cos, 'g- .', 'MarkerSize', 20, 'DisplayName', '余弦效率');
plot(1:12, monthly_avg_eta_sb, 'c- .', 'MarkerSize', 20, 'DisplayName', '阴影遮挡效率');
plot(1:12, monthly_avg_eta_trunc, 'b- .', 'MarkerSize', 20, 'DisplayName', '截断效率');
xlabel('月份');
ylabel('效率');
title('每月各项效率对比');
legend('show', 'Location', 'southeast');
grid on;
set(gca, 'XTick', 1:12, 'XTickLabel', month_names);
ylim([0, 1]);

% 功率和面积对比
figure;
yyaxis left;
plot(1:12, monthly_avg_power, 'b- .', 'MarkerSize', 20);
ylabel('每月平均输出热功率 (MW)');
yyaxis right;
plot(1:12, monthly_avg_effective_area, 'r- .', 'MarkerSize', 20);
ylabel('每月平均采光面积 (m²)');
xlabel('月份');
title('输出热功率与采光面积对比');
legend('输出功率', '有效面积', 'Location', 'northeast');
grid on;
set(gca, 'XTick', 1:12, 'XTickLabel', month_names);

%% 输出汇总表格
fprintf('\n=== 每月平均计算结果 ===\n');
fprintf('月份\t功率(MW)\t采光面积(m²)\t光学效率\t余弦效率\t阴影遮挡效率\t截断效率\t单位功率(kW/m²)\n');
for month = 1:12
    fprintf('%s\t%.4f\t%.1f\t%.4f\t%.4f\t%.4f\t%.4f\t%.4f\n', ...
            month_names{month}, ...
            monthly_avg_power(month), ...
            monthly_avg_effective_area(month), ...
            monthly_avg_optical_efficiency(month), ...
            monthly_avg_eta_cos(month), ...
            monthly_avg_eta_sb(month), ...
            monthly_avg_eta_trunc(month), ...
            monthly_avg_power_per_area(month));
end

%% 辅助函数

function is_blocked = check_axis_blocked(incident_point, ideal_reflection, current_mirror_idx, ...
                                        mirror_positions, mirror_normals, u_axes, v_axes, width, height, ...
                                        mirror_grid, parallel_min, perpendicular_min, max_shadow, ...
                                        sun_xy_direction, perp_sun_direction, num_parallel_cells, num_perpendicular_cells)
    % 检查光轴方向是否被其他镜子遮挡    
    is_blocked = false;
    tolerance = 1e-4;
    search_radius = 60;  % 60m×60m搜索范围
    
    % 获取当前镜子的位置
    current_mirror_pos = mirror_positions(current_mirror_idx, :);
    
    % 计算搜索范围的网格索引
    [parallel_coord, perpendicular_coord] = project_to_sun_coords(current_mirror_pos(1:2), sun_xy_direction, perp_sun_direction);
    
    parallel_min_search = parallel_coord - search_radius/2;
    parallel_max_search = parallel_coord + search_radius/2;
    perpendicular_min_search = perpendicular_coord - search_radius/2;
    perpendicular_max_search = perpendicular_coord + search_radius/2;
    
    % 转换为网格索引范围
    parallel_idx_min = max(1, floor((parallel_min_search - parallel_min) / max_shadow) + 1);
    parallel_idx_max = min(num_parallel_cells, floor((parallel_max_search - parallel_min) / max_shadow) + 1);
    perpendicular_idx_min = max(1, floor((perpendicular_min_search - perpendicular_min) / max_shadow) + 1);
    perpendicular_idx_max = min(num_perpendicular_cells, floor((perpendicular_max_search - perpendicular_min) / max_shadow) + 1);
    
    % 收集需要检查的镜子索引
    mirrors_to_check = [];
    for p_idx = parallel_idx_min:parallel_idx_max
        for perp_idx = perpendicular_idx_min:perpendicular_idx_max
            mirrors_to_check = [mirrors_to_check, mirror_grid{p_idx, perp_idx}];
        end
    end
    
    % 去除重复和当前镜子
    mirrors_to_check = unique(mirrors_to_check);
    mirrors_to_check(mirrors_to_check == current_mirror_idx) = [];
    
    if isempty(mirrors_to_check)
        return;
    end
    
    % 检查这些镜子是否遮挡
    for i = 1:length(mirrors_to_check)
        mirror_idx = mirrors_to_check(i);
        
        mirror_center = mirror_positions(mirror_idx, :);
        normal_vector = mirror_normals(mirror_idx, :);
        
        % 计算光线与镜面的交点参数t
        denom = dot(normal_vector, ideal_reflection);
        if abs(denom) < tolerance
            continue;  % 光线与镜面平行
        end
        
        t = dot(mirror_center - incident_point, normal_vector) / denom;
        
        % 关键修改：检查交点是否在光线正方向且在镜面范围内
        if t > tolerance  % 交点在光线正方向上
            intersection_point = incident_point + t * ideal_reflection;
            
            % 检查交点是否在镜子范围内
            if is_point_in_rectangle_fast(intersection_point, mirror_center, u_axes(mirror_idx, :), v_axes(mirror_idx, :), width, height)
                is_blocked = true;
                return;
            end
        end
    end
end

function [parallel_coord, perpendicular_coord] = project_to_sun_coords(xy_point, sun_xy_direction, perp_sun_direction)
    % 将点投影到太阳方向的坐标系
    parallel_coord = dot(xy_point, sun_xy_direction);
    perpendicular_coord = dot(xy_point, perp_sun_direction);
end

function [u_axes, v_axes] = precompute_mirror_coordinates(mirror_normals)
    num_mirrors = size(mirror_normals, 1);
    u_axes = zeros(num_mirrors, 3);
    v_axes = zeros(num_mirrors, 3);
    
    for i = 1:num_mirrors
        normal = mirror_normals(i, :);
        
        % 确定u轴方向（镜子的width方向）
        if abs(normal(3)) > 0.9  % 如果法向量接近垂直
            u_axes(i, :) = [1, 0, 0];
        else
            u_axes(i, :) = cross(normal, [0, 0, 1]);
            u_axes(i, :) = u_axes(i, :) / norm(u_axes(i, :));
        end
        
        % v轴与法向量和u轴垂直（镜子的height方向）
        v_axes(i, :) = cross(normal, u_axes(i, :));
        v_axes(i, :) = v_axes(i, :) / norm(v_axes(i, :));
    end
end

function inside = is_point_in_rectangle_fast(point, center, u_axis, v_axis, width, height)
    local_vector = point - center;
    local_u = dot(local_vector, u_axis);
    local_v = dot(local_vector, v_axis);
    
    inside = (abs(local_u) <= width/2) && (abs(local_v) <= height/2);
end

function sun_dir = calculate_sun_direction_corrected(alpha_s, gamma_s)
    % alpha_s: 太阳高度角（与水平面的夹角）
    % gamma_s: 太阳方位角（从y轴顺时针）
    
    % 转换为与z轴的夹角
    theta_z = pi/2 - alpha_s;  % 天顶角
    
    % 太阳方向向量（球坐标转直角坐标）
    sun_dir = [sin(gamma_s) * sin(theta_z), ...  % x分量
               cos(gamma_s) * sin(theta_z), ...  % y分量  
               cos(theta_z)];                    % z分量
    
    sun_dir = sun_dir / norm(sun_dir);  % 单位化
end

function [directions, center_dir, theta, phi] = uniform_cone_sampling_55rays(theta_max)
    % 在锥形光束中均匀采样55条光线 (中心光轴 + 3环 × 18扇区)
    
    n_rings = 3;          % 3个极角环
    n_sectors = 18;       % 18个方位角扇区
    num_rays = n_rings * n_sectors;
    
    fprintf('圆锥半角展宽: %.4f mrad\n', theta_max*1000);
    fprintf('锥形反射光束采样: 中心光轴 + %d 环 × %d 扇区 = %d 条光线\n', n_rings, n_sectors, num_rays + 1);
    
    directions = zeros(num_rays, 3);
    center_dir = [0, 0, 1];  % 中心光轴方向（局部坐标系）
    theta = zeros(num_rays, 1);
    phi = zeros(num_rays, 1);
    
    % 计算每个环的cosθ中心值（确保立体角均匀）
    cos_theta_edges = linspace(cos(theta_max), 1, n_rings + 1);
    cos_theta_centers = (cos_theta_edges(1:end-1) + cos_theta_edges(2:end)) / 2;
    
    % 计算每个扇区的方位角中心值
    phi_edges = linspace(0, 2*pi, n_sectors + 1);
    phi_centers = (phi_edges(1:end-1) + phi_edges(2:end)) / 2;
    
    % 生成网格采样点
    point_index = 1;
    for ring_idx = 1:n_rings
        current_cos_theta = cos_theta_centers(ring_idx);
        current_sin_theta = sqrt(1 - current_cos_theta^2);
        current_theta = acos(current_cos_theta);
        
        for sector_idx = 1:n_sectors
            current_phi = phi_centers(sector_idx);
            
            % 计算方向向量（局部坐标系，z轴为理想反射方向）
            directions(point_index, :) = [...
                current_sin_theta * cos(current_phi), ...
                current_sin_theta * sin(current_phi), ...
                current_cos_theta];
            
            theta(point_index) = current_theta;
            phi(point_index) = current_phi;
            
            point_index = point_index + 1;
        end
    end
end

function world_dir = transform_local_to_world(local_dir, normal_vector, sun_direction)
    % 将局部坐标系中的方向转换到世界坐标系
    
    % 计算理想反射方向（z轴）
    ideal_reflection0 = sun_direction - 2 * dot(normal_vector, sun_direction) * normal_vector;
    ideal_reflection = ideal_reflection0 / norm(ideal_reflection0);
    
    % 构建局部坐标系到世界坐标系的旋转矩阵
    if abs(ideal_reflection(3)) > 0.999
        % 避免数值不稳定（接近垂直方向）
        x_axis = [1, 0, 0];
        y_axis = [0, 1, 0];
    else
        z_axis = ideal_reflection;
        x_axis = cross([0, 0, 1], z_axis);
        x_axis = x_axis / norm(x_axis);
        y_axis = cross(z_axis, x_axis);
    end
    
    % 构建旋转矩阵
    rotation_matrix = [x_axis; y_axis; ideal_reflection]';
    
    % 转换方向向量
    world_dir = (rotation_matrix * local_dir')';
    world_dir = world_dir / norm(world_dir);
end

function point = calculate_intersection_point(ray_origin, ray_dir, mirror_center, normal_vector)
    [intersects, point] = ray_plane_intersection(ray_origin, ray_dir, mirror_center, normal_vector);
    if ~intersects
        t = (mirror_center(3) - ray_origin(3)) / ray_dir(3);
        point = ray_origin + t * ray_dir;
    end
end

function [intersects, point] = ray_plane_intersection(ray_origin, ray_dir, plane_point, plane_normal)
    denom = dot(plane_normal, ray_dir);
    intersects = false;
    point = [0, 0, 0];
    
    if abs(denom) > 1e-6
        t = dot(plane_point - ray_origin, plane_normal) / denom;
        if t >= 0
            point = ray_origin + t * ray_dir;
            intersects = true;
        end
    end
end

function hits = check_collector_hit(origin, direction, collector_center, radius, height)
    hits = false;
    
    a = direction(1)^2 + direction(2)^2;
    b = 2*(direction(1)*(origin(1)-collector_center(1)) + direction(2)*(origin(2)-collector_center(2)));
    c = (origin(1)-collector_center(1))^2 + (origin(2)-collector_center(2))^2 - radius^2;
    
    discriminant = b^2 - 4*a*c;
    
    if discriminant >= 0
        t1 = (-b - sqrt(discriminant)) / (2*a);
        t2 = (-b + sqrt(discriminant)) / (2*a);
        
        for t = [t1, t2]
            if t > 0
                hit_point = origin + t * direction;
                z_min = collector_center(3) - height/2;
                z_max = collector_center(3) + height/2;
                
                if hit_point(3) >= z_min && hit_point(3) <= z_max
                    hits = true;
                    return;
                end
            end
        end
    end
end

function dni = calculate_DNI(alpha_s, altitude)
    a = 0.4237 - 0.00821*(6 - altitude)^2;
    b = 0.5055 + 0.00595*(6.5 - altitude)^2;
    c = 0.2711 + 0.01858*(2.5 - altitude)^2;
    dni = 1.366 * (a + b * exp(-c / max(0.01, sin(alpha_s))));
end

