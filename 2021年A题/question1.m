% 最优解:
%   a = 1.777858e-03
%   b = -3.007312e+02
%  目标函数值 = 1.352178e+02
%  退出标志 = 2
%  抛物面方程z=562.475(x^2+y^2)-300.731
% 
clc;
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

% 属于light_maskd的外侧节点 (149 ≤ 距离直线 ≤ 150.6)
move_mask = (initial_positions(:,1).^2 + initial_positions(:,2).^2 > 148^2) & light_mask;
move_indices = find(move_mask);
num_move_nodes = length(move_indices);

% 验证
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

% 定义参数搜索范围
a_values = linspace(0.0016, 0.0019, 1201);
b_values = linspace(-301, -299.4, 3);
[A_grid, B_grid] = meshgrid(a_values, b_values);
param_pairs = [A_grid(:), B_grid(:)];
lb = [-Inf; -Inf; -max_move_dist*ones(num_nodes,1)];
ub = [Inf; Inf; max_move_dist*ones(num_nodes,1)];

% 第一阶段：粗搜索（2000次函数评估）
phase1_results(numel(param_pairs(:,1))) = struct('a', [], 'b', [], 'x_opt', [], 'fval', [], 'exitflag', []);
options1 = optimoptions('fmincon', ...
    'Algorithm', 'interior-point', ...
    'MaxFunctionEvaluations', 2000, ...
    'Display', 'none', ...
    'StepTolerance', 1e-6, ...
    'ConstraintTolerance', 1e-5);

parfor k = 1:numel(param_pairs(:,1))
    a = param_pairs(k,1);
    b = param_pairs(k,2);
    x0 = [a; b; zeros(num_nodes,1)];

    [x_opt, fval] = fmincon(...
        @(x) parabolic_distance_objective(x, initial_positions, movement_vectors, light_indices), ...
        x0, [], [], [], [], lb, ub, ...
        @(x) combined_constraints(x, move_indices, initial_positions, ...
            movement_vectors, light_edges, max_neighbor_dist_change, light_indices, light_original_dists), ...
        options1);

    phase1_results(k).x_opt = x_opt;
    phase1_results(k).fval = fval;
end

% 选择第一阶段前18个最佳结果
[~, sorted_idx] = sort([phase1_results.fval]);
top18_idx = sorted_idx(1:min(18, length(sorted_idx)));

% 第二阶段：精细搜索
phase2_results = struct('a', [], 'b', [], 'x_opt', [], 'fval', [], 'exitflag', []);
options2 = optimoptions('fmincon', ...
    'Algorithm', 'sqp', ...
    'MaxFunctionEvaluations',50000,...
    'Display', 'iter', ...
    'StepTolerance', 1e-11, ...
    'ConstraintTolerance', 1e-2);

for k = 1:length(top18_idx)
    idx = top18_idx(k);
    x1 = phase1_results(idx).x_opt; % 使用第一阶段结果作为初始点


    [x_opt, fval, exitflag] = fmincon(...
        @(x) minimal_constraint_violation(x, move_indices, initial_positions, ...
    movement_vectors, light_edges, max_neighbor_dist_change, light_indices, light_original_dists), ...
        x1, [], [], [], [], lb, ub, ...
        @(x) all_combined_constraints(x, move_indices, initial_positions, ...
            movement_vectors, light_edges, max_neighbor_dist_change, light_indices, light_original_dists), ...
        options2);

    phase2_results(k).a = x_opt(1);
    phase2_results(k).b = x_opt(2);
    phase2_results(k).x_opt = x_opt;
    phase2_results(k).fval = fval;
    phase2_results(k).exitflag = exitflag;
end

% 选择第二阶段最佳结果（考虑收敛性和约束满足度）
valid_results = phase2_results([phase2_results.exitflag] > 0); % 只考虑成功收敛的解

if ~isempty(valid_results)
    % 计算每个解的约束违反量
    constraint_violation = zeros(size(valid_results));
    for k = 1:length(valid_results)
        [c, ceq] = all_combined_constraints(valid_results(k).x_opt, move_indices, initial_positions, ...
        movement_vectors, light_edges, max_neighbor_dist_change, light_indices, light_original_dists);
        constraint_violation(k) = sum(max(0, c).^2) + sum(ceq.^2);
    end

    % 综合评估（目标函数值+约束违反惩罚）
    combined_score = [valid_results.fval] + 1e2*constraint_violation; 

    % 选择综合最优解
    [~, best_idx] = min(combined_score);
    best_phase2 = valid_results(best_idx);
else
    warning('没有找到有效解，使用原始选择方法');
    [~, best_phase2_idx] = min([phase2_results.fval]);
    best_phase2 = phase2_results(best_phase2_idx);
end
% 第三阶段：最终优化
options3 = optimoptions('fmincon', ...
    'Algorithm', 'interior-point', ...
    'Display', 'iter-detailed', ...
    'MaxFunctionEvaluations',5e5, ...
    'EnableFeasibilityMode',true,...
    'StepTolerance', 1e-13, ...
    'ConstraintTolerance', 1e-2);

x0_final = best_phase2.x_opt;
[x_opt_final, fval_final, exitflag_final] = fmincon(...
    @(x) sum(abs(x(3:end))), ...
    x0_final, [], [], [], [], lb, ub, ...
    @(x) all_combined_constraints(x, move_indices, initial_positions, ...
        movement_vectors, light_edges, max_neighbor_dist_change, light_indices, light_original_dists), ...
    options3);

% 输出最终结果
fprintf('最优解:\n');
fprintf('  a = %.6e\n', x_opt_final(1));
fprintf('  b = %.6e\n', x_opt_final(2));
fprintf(' 目标函数值 = %.6e\n', fval_final);
fprintf(' 退出标志 = %d\n', exitflag_final);
fprintf(' 抛物面方程z=%.3f(x^2+y^2)%.3f\n', 1/x_opt_final(1),x_opt_final(2));
% 保存所有结果
final_result = struct();
final_result.phase1 = phase1_results;
final_result.phase2 = phase2_results;
final_result.final_x = x_opt_final;
final_result.final_fval = fval_final;
final_result.exitflag = exitflag_final;

%% ===== 第一二阶段的目标函数 =====
function total_distance = parabolic_distance_objective(x, initial_positions, movement_vectors, light_indices)
    a = x(1);
    b = x(2);
    t_expanded = x(3:end);
    
    % 计算新位置
    new_positions = initial_positions + t_expanded .* movement_vectors;

    % 提取light_mask节点坐标
    xyz_light = new_positions(light_indices,:);

    % 计算到抛物面的垂直距离（近似公式）
    z_parabola = a*xyz_light(:,1).^2 + a*xyz_light(:,2).^2 + b;
    total_distance = sum(abs(xyz_light(:,3) - z_parabola));
end

function violation = minimal_constraint_violation(x, move_indices, initial_positions, ...
    movement_vectors, light_edges, max_change, light_indices, light_original_dists)
    % 计算所有约束违反量
    [c, ceq] = combined_constraints(x, move_indices, initial_positions, ...
        movement_vectors, light_edges, max_change, light_indices, light_original_dists);
    
    % 将不等式约束违反量转换为正值惩罚
    inequality_violation = sum(max(0, c).^2);  % 只惩罚c>0的部分
    
    % 等式约束违反量直接平方和（ceq应等于0）
    equality_violation = sum(ceq.^2);
    
    % 总违反量
    violation = inequality_violation + equality_violation;
end


%% ===== 约束函数 =====
function [c, ceq] = combined_constraints(x, move_indices, initial_positions, ...
    movement_vectors, light_edges, max_change, light_indices, light_original_dists)
    a = x(1);
    b = x(2);
    t_expanded = x(3:end);
    new_positions = initial_positions + t_expanded .* movement_vectors;

    % === 约束1：外侧节点移动距离 ≤ 0.6 ===
    moved_initial = initial_positions(move_indices,:);
    moved_new = new_positions(move_indices,:);
    distances = vecnorm(moved_new - moved_initial, 2, 2);
    c_move_nodes = distances - 0.6*ones(length(distances),1);

    % === 约束2：light_mask节点的邻居距离变化比例 ≤ max_change ===
    new_dists = vecnorm(new_positions(light_edges(:,1),:) - new_positions(light_edges(:,2),:), 2, 2);
    c_dist_change = abs(new_dists - light_original_dists) - max_change.*light_original_dists;

    % === 约束3：反射光必须在目标圆盘内 === 
    % 选择抛物面边缘的测试点（这里取x=150,y=0的点）
    pt = [150, 0, a*(150^2 + 0^2) + b]; 

    % 计算法向量（抛物面z = a(x²+y²)+b的梯度）
    n = [-2*a*pt(1), -2*a*pt(2), 1];  % 法向量
    n = n/norm(n);  % 单位化

    % 计算反射方向（入射方向[0,0,-1]）
    v_inc = [0, 0, -1];  % 假设垂直入射
    v_ref = v_inc - 2*dot(v_inc,n)*n;  % 反射定律

    % 计算与目标平面的交点（z = -160.4136）
    target_z = -160.4136;  % 目标平面位置
    t = (target_z - pt(3))/v_ref(3);  % 计算传播参数
    hit_pt = pt + t*v_ref;  % 交点坐标

    % 约束：交点必须在半径0.5m的圆内
    c_reflection = (hit_pt(1)^2 + hit_pt(2)^2) - 0.5^2;  % >0表示超出范围

    % 合并所有约束
    ceq = []; 
    c = [c_move_nodes;c_dist_change;c_reflection];

end

function [c, ceq] = all_combined_constraints(x, move_indices, initial_positions, ...
    movement_vectors, light_edges, max_change, light_indices, light_original_dists)
    a = x(1);
    b = x(2);
    t_expanded = x(3:end);
    new_positions = initial_positions + t_expanded .* movement_vectors;

    % === 约束1：外侧节点移动距离 ≤ 0.6 ===
    moved_initial = initial_positions(move_indices,:);
    moved_new = new_positions(move_indices,:);
    distances = vecnorm(moved_new - moved_initial, 2, 2);
    c_move_nodes = distances - 0.6*ones(length(distances),1);

    % === 约束2：light_mask节点的邻居距离变化比例 ≤ max_change ===
    new_dists = vecnorm(new_positions(light_edges(:,1),:) - new_positions(light_edges(:,2),:), 2, 2);
    c_dist_change = abs(new_dists - light_original_dists) - max_change.*light_original_dists;

    % === 约束3：反射光必须在目标圆盘内 === 
    % 选择抛物面边缘的测试点（这里取x=150,y=0的点）
    pt = [150, 0, a*(150^2 + 0^2) + b]; 

    % 计算法向量（抛物面z = a(x²+y²)+b的梯度）
    n = [-2*a*pt(1), -2*a*pt(2), 1];  % 法向量
    n = n/norm(n);  % 单位化

    % 计算反射方向（入射方向[0,0,-1]）
    v_inc = [0, 0, -1];  % 假设垂直入射
    v_ref = v_inc - 2*dot(v_inc,n)*n;  % 反射定律

    % 计算与目标平面的交点（z = -160.4136）
    target_z = -160.4136;  % 目标平面位置
    t = (target_z - pt(3))/v_ref(3);  % 计算传播参数
    hit_pt = pt + t*v_ref;  % 交点坐标

    % 约束：交点必须在半径0.5m的圆内
    c_reflection = (hit_pt(1)^2 + hit_pt(2)^2) - 0.5^2;  % >0表示超出范围

    % === 约束2：仅 light_mask 节点在抛物面上 ===
    xyz_light = new_positions(light_indices,:);
    ceq_light_nodes = xyz_light(:,3) - (a*(xyz_light(:,1).^2 + xyz_light(:,2).^2) + b);

    % 合并所有约束
    ceq = [ceq_light_nodes]; 
    c = [c_move_nodes;c_dist_change;c_reflection];

end


