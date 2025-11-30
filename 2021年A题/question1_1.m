clc;close all;
    % 加载数据（需要先运行topology.mlx）
    data = load('network_topology.mat');
    
    % 调用拓扑结构
    G = data.G;
    
    % 已知参数
    max_move_dist = 0.6;     % 约束1：最大移动距离
    max_neighbor_dist_change = 0.0007; % 约束2：邻近节点距离变化 ≤ 0.07%
    
    % 提取节点信息
    node_ids = data.node_info.NodeID;
    num_nodes = length(node_ids);
    initial_positions = vertcat(data.node_info.Position);  % N×3数值矩阵
    movement_vectors = vertcat(data.movement_info.Direction);  % N×3数值矩阵
    
    v = [0,0,1]; % 行向量方便后续计算
    P0 = [0, 0, 0]; % 直线上的一点（假设为原点）
    
    % 计算所有节点到直线的距离
    P0P = initial_positions - P0; % 向量 P0 -> P
    crossProd = cross(P0P, repmat(v, size(initial_positions, 1), 1)); % 叉积 P0P × v
    distances = sqrt(sum(crossProd.^2, 2)) / norm(v); % 距离公式 ||P0P × v|| / ||v||
    
    % 生成 light_mask（距离 ≤ 150.6 的节点）
    light_mask = distances <= 150.6;
    light_indices = find(light_mask);
    fprintf('有 %d 个节点到空间直线的距离 ≤ 150.6\n', nnz(light_mask));
    
    % 属于light_mask的外侧节点 (149 ≤ 距离直线 ≤ 150.6)
    move_mask = (initial_positions(:,1).^2 + initial_positions(:,2).^2 > 148^2) & light_mask;
    move_indices = find(move_mask);
    num_move_nodes = length(move_indices);
    fprintf('需检查径向移动的节点数：%d\n',num_move_nodes);
    
    % 图的边列表转换（仅保留至少一个端点在 light_mask 中的边）
    edges = G.Edges.EndNodes;
    [~, edges_idx1] = ismember(edges(:,1), node_ids);
    [~, edges_idx2] = ismember(edges(:,2), node_ids);
    edges = [edges_idx1, edges_idx2]; % 转换为数值矩阵
    
    % 找出所有与light_mask节点相连的边（预处理）
    light_edges_mask = ismember(edges_idx1, light_indices) & ismember(edges_idx2, light_indices);
    light_edges = [edges_idx1(light_edges_mask), edges_idx2(light_edges_mask)];
    light_original_dists = vecnorm(initial_positions(light_edges(:,1),:) - initial_positions(light_edges(:,2),:), 2, 2);
    
    % 创建优化变量
    vars = [
        optimizableVariable('a', [0.0015, 0.025], 'Transform', 'none'),  % 抛物面开口参数
        optimizableVariable('b', [-300.6, -299.4], 'Transform', 'none')       % 抛物面偏移参数
    ];
    
    % 创建函数句柄，传递必要参数
    objfun = @(x) combined_objective_constraint(x, move_indices, initial_positions, ...
        movement_vectors, light_edges, max_neighbor_dist_change, light_indices, light_original_dists);
    
    rng(27);  % 固定随机种子
    % 定义初始点
    initial_points = table(0.0177, -300.3, 'VariableNames', {'a', 'b'});

    % 运行约束贝叶斯优化
    results = bayesopt(objfun, vars, ...
        'Verbose', 1, ...
        'InitialX', initial_points, ...
        'MaxObjectiveEvaluations', 500, ...
        'IsObjectiveDeterministic', true, ...
        'AcquisitionFunctionName', 'lower-confidence-bound', ...
        'PlotFcn', {@plotObjectiveModel, @plotMinObjective}, ...
        'UseParallel', false);
    
    % 提取最优解
    x_opt_final = [results.XAtMinObjective.a, results.XAtMinObjective.b];
    fval_final = results.MinObjective;
    
    % 显示结果
    fprintf('最优解:\n');
    fprintf('a = %.6f\n', x_opt_final(1));
    fprintf('b = %.6f\n', x_opt_final(2));
    fprintf('最小总移动距离 = %.6f\n', fval_final);
    
%% 组合目标函数和约束函数

function [objective, constraints] = combined_objective_constraint(x, move_indices, initial_positions, ...
    movement_vectors, light_edges, max_change, light_indices, light_original_dists)
    
    % 计算目标函数值
    objective = compute_objective(x, initial_positions, movement_vectors, light_indices);
    
    % 计算约束违反量
    constraints = compute_constraints(x, move_indices, initial_positions, ...
        movement_vectors, light_edges, max_change, light_indices, light_original_dists);
end

%% 目标函数计算
function total_t = compute_objective(x, initial_positions, movement_vectors, light_indices)
    % 计算t_expanded（确保light_mask节点在抛物面上）
    a = x.a;
    b = x.b;
    t_expanded = zeros(length(light_indices), 1);
    
    for i = 1:length(light_indices)
        idx = light_indices(i);
        pos0 = initial_positions(idx, :);
        dir = movement_vectors(idx, :);
        
        % 解二次方程求t
        A = a * (dir(1)^2 + dir(2)^2);
        B = 2 * a * (pos0(1)*dir(1) + pos0(2)*dir(2)) - dir(3);
        C = a * (pos0(1)^2 + pos0(2)^2) + b - pos0(3);
        
        t_sol = roots([A, B, C]);
        t_real = t_sol(imag(t_sol) == 0 & t_sol >= 0);
        if isempty(t_real)
            t_expanded(i) = Inf; % 无解时惩罚
        else
            t_expanded(i) = min(t_real);
        end
    end
    
    % 计算总移动距离（目标函数）
    total_t = sum(t_expanded);
end

%% 约束计算
function constraints = compute_constraints(x, move_indices, initial_positions, ...
    movement_vectors, light_edges, max_change, light_indices, light_original_dists)
    
    % 计算t_expanded
    t_expanded = compute_t_values(x, move_indices, initial_positions, movement_vectors, light_indices);
    
    % 构造完整的t向量（非light_mask节点t=0）
    t_all = zeros(size(initial_positions, 1), 1);
    t_all(light_indices) = t_expanded;
    
    % 计算新位置
    new_positions = initial_positions + t_all .* movement_vectors;
    
    a = x.a;
    b = x.b;
    
    % === 约束1：外侧节点移动距离 ≤ 0.6 ===
    moved_initial = initial_positions(move_indices, :);
    moved_new = new_positions(move_indices, :);
    distances = vecnorm(moved_new - moved_initial, 2, 2);
    c_move_nodes = distances - 0.6; % c ≤ 0 表示距离 ≤ 0.6
    
    % === 约束2：light_mask节点的邻居距离变化比例 ≤ max_change ===
    new_dists = vecnorm(new_positions(light_edges(:, 1), :) - new_positions(light_edges(:, 2), :), 2, 2);
    c_dist_change = abs(new_dists - light_original_dists) - max_change .* light_original_dists;
    
    % === 约束3：反射光必须在目标圆盘内（半径0.5m）===
    pt_edge = [150, 0, a*(150^2 + 0^2) + b];
    normal = [-2*a*pt_edge(1), -2*a*pt_edge(2), 1];
    normal = normal / norm(normal);
    v_inc = [0, 0, -1];
    v_reflect = v_inc - 2 * dot(v_inc, normal) * normal;
    target_z = -160.4136;
    t_intersect = (target_z - pt_edge(3)) / v_reflect(3);
    hit_point = pt_edge + t_intersect * v_reflect;
    c_reflection = (hit_point(1)^2 + hit_point(2)^2) - 0.5^2;
    
    % === 合并所有约束 ===
    constraints = [c_move_nodes; c_dist_change; c_reflection];
end

%% 辅助函数：计算t值
function t_expanded = compute_t_values(x, move_indices, initial_positions, movement_vectors, light_indices)
    a = x.a;
    b = x.b;
    t_expanded = zeros(length(light_indices), 1);
    
    for i = 1:length(light_indices)
        idx = light_indices(i);
        pos0 = initial_positions(idx, :);
        dir = movement_vectors(idx, :);
        
        % 解二次方程求t
        A = a * (dir(1)^2 + dir(2)^2);
        B = 2 * a * (pos0(1)*dir(1) + pos0(2)*dir(2)) - dir(3);
        C = a * (pos0(1)^2 + pos0(2)^2) + b - pos0(3);
        
        t_sol = roots([A, B, C]);
        t_real = t_sol(imag(t_sol) == 0 & t_sol >= 0);
        if isempty(t_real)
            t_expanded(i) = Inf; % 无解时惩罚
        else
            t_expanded(i) = min(t_real);
        end
    end
end

