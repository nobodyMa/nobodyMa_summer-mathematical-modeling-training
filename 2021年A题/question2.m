clear;

% 加载数据
data = load('network_topology.mat');
G = data.G;

% 提取节点信息
node_info = data.node_info;
movement_info = data.movement_info;
node_ids = node_info.NodeID;
initial_positions = vertcat(node_info.Position);
movement_vectors = vertcat(movement_info.Direction);

% 参数设置
threshold_xy = 248;
max_move_dist = 0.6;
max_neighbor_dist_change = 0.0007;

%% ========== 计算 light_mask（距离空间直线 ≤ 150.6 的节点） ==========
% 定义空间直线：方向向量 v 和直线上一点 P0
theta_y = deg2rad(90 - 78.169); % 绕 y 轴顺时针旋转 11.831°
theta_z = deg2rad(36.795);      % 绕 z 轴逆时针旋转 36.795°

% 旋转矩阵（注意方向）
Ry = [ cos(theta_y),  0, sin(theta_y);
       0,             1,           0;
      -sin(theta_y),  0, cos(theta_y)]; % 绕 y 轴顺时针旋转

Rz = [cos(theta_z), -sin(theta_z), 0;
      sin(theta_z),  cos(theta_z), 0;
      0,            0,            1]; % 绕 z 轴逆时针旋转

% 初始方向向量（竖直直线，指向 z 轴正方向）
v0 = [0; 0; 1]; 

% 旋转后的方向向量 v = Rz * Ry * v0
v = Rz * Ry * v0; 
v = v'; % 转为行向量方便后续计算

% 直线上的一点（假设为原点）
P0 = [0, 0, 0]; 

% 计算所有节点到直线的距离
P0P = initial_positions - P0; % 向量 P0 -> P
crossProd = cross(P0P, repmat(v, size(initial_positions, 1), 1)); % 叉积 P0P × v
distances = sqrt(sum(crossProd.^2, 2)) / norm(v); % 距离公式 ||P0P × v|| / ||v||

% 生成 light_mask（距离 ≤ 150.6 的节点）
light_mask = distances <= 150.6;
light_indices = find(light_mask);
fprintf('有 %d 个节点到空间直线的距离 ≤ 150.6\n', nnz(light_mask));

% 识别需移动的节点（约束1保持原样）
move_mask = (initial_positions(:,1).^2 + initial_positions(:,2).^2) > threshold_xy^2;
move_indices = find(move_mask);
num_nodes = numel(node_ids);

% 图的边列表转换（仅保留至少一个端点在 light_mask 中的边）
edges = G.Edges.EndNodes;
[~, edges_idx1] = ismember(edges(:,1), node_ids);
[~, edges_idx2] = ismember(edges(:,2), node_ids);
valid_edges = ismember(edges_idx1, light_indices) | ismember(edges_idx2, light_indices);
edges = [edges_idx1(valid_edges), edges_idx2(valid_edges)];

% 定义参数搜索范围
a_values = linspace(0.00175, 0.00185, 3);
b_values = linspace(-301, -299.4, 5);
[A_grid, B_grid] = meshgrid(a_values, b_values);
param_pairs = [A_grid(:), B_grid(:)];

% 预分配结果结构体数组
results(numel(param_pairs(:,1))) = struct('a', [], 'b', [], 'x_opt', [], 'fval', [], 'exitflag', []);

for k = 1:numel(param_pairs(:,1))
    a = param_pairs(k,1);
    b = param_pairs(k,2);

    % 初始猜测和边界
    x0 = [a; b; zeros(num_nodes,1)];
    lb = [-Inf; -Inf; -max_move_dist*ones(num_nodes,1)];
    ub = [Inf; Inf; max_move_dist*ones(num_nodes,1)];

    % 优化配置
    options = optimoptions('fmincon', ...
        'Algorithm', 'interior-point', ...
        'EnableFeasibilityMode', false, ...
        'MaxFunctionEvaluations', 200000,...
        'Display', 'iter-detailed', ...
        'ConstraintTolerance', 1e-4);

    % 运行优化
    [x_opt1, ~, exitflag1] = fmincon(...
        @(x) 0, ... 
        x0, [], [], [], [], lb, ub, ...
        @(x) combined_constraints(x, move_indices, initial_positions, ...
             movement_vectors, edges, max_neighbor_dist_change, light_indices), ... 
        options);

    % 运行优化
    [x_opt, fval, exitflag] = fmincon(...
        @(x) objective_function_light(x, initial_positions, edges, movement_vectors, light_indices), ... 
        x0, [], [], [], [], lb, ub, ...
        @(x) combined_constraints(x, move_indices, initial_positions, ...
             movement_vectors, edges, max_neighbor_dist_change, light_indices), ... 
        options);

    % 存储结果
    results(k).a = a;
    results(k).b = b;
    results(k).x_opt = x_opt;
    results(k).fval = fval;
    results(k).exitflag = exitflag;
end

% 找出最优结果
[~, best_idx] = min([results.fval]);
best_result = results(best_idx);

% 输出结果
fprintf('最优解:\n');
fprintf('  a = %.3e\n', best_result.x_opt(1));
fprintf('  b = %.3e\n', best_result.x_opt(2));
fprintf(' 相邻节点距离变化总和 = %.3e\n', best_result.fval);

%% ===== 目标函数：仅 light_mask 节点的相邻距离变化总和 =====

function total_dist_change = objective_function_light(x, initial_positions, edges, movement_vectors, light_indices)
    t_expanded = x(3:end);
    new_positions = initial_positions + t_expanded .* movement_vectors;
    
    % 仅筛选涉及 light_mask 节点的边
    light_edges_mask = ismember(edges(:,1), light_indices) | ismember(edges(:,2), light_indices);
    light_edges = edges(light_edges_mask, :);
    
    % 计算这些边的距离变化
    original_dists = vecnorm(initial_positions(light_edges(:,1),:) - initial_positions(light_edges(:,2),:), 2, 2);
    new_dists = vecnorm(new_positions(light_edges(:,1),:) - new_positions(light_edges(:,2),:), 2, 2);
    total_dist_change = sum(abs(new_dists - original_dists));
end

%% ===== 约束函数 =====
function [c, ceq] = combined_constraints(x, move_indices, initial_positions, ...
    movement_vectors, edges, max_change, light_indices)
    a = x(1);
    b = x(2);
    t_expanded = x(3:end);
    new_positions = initial_positions + t_expanded .* movement_vectors;

    % === 约束1：外侧节点移动距离 ≤ 0.6（保持原样） ===
    moved_initial = initial_positions(move_indices,:);
    moved_new = new_positions(move_indices,:);
    distances = vecnorm(moved_new - moved_initial, 2, 2);
    c_move_nodes = distances - 0.6;

    % === 约束2：仅 light_mask 节点在抛物面上 ===
    xyz_light = new_positions(light_indices,:);
    ceq_light_nodes = abs(xyz_light(:,3) - (a*(xyz_light(:,1).^2 + xyz_light(:,2).^2) + b))-1;

    % === 约束3：仅 light_mask 相关的邻居距离变化比例 ≤ max_change ===
    original_dists = vecnorm(initial_positions(edges(:,1),:) - initial_positions(edges(:,2),:), 2, 2);
    new_dists = vecnorm(new_positions(edges(:,1),:) - new_positions(edges(:,2),:), 2, 2);
    c_dist_change = (abs(new_dists - original_dists)./original_dists) - max_change;

    % 合并约束
    ceq = []; 
    c = [c_move_nodes; ceq_light_nodes; c_dist_change]; 
end
