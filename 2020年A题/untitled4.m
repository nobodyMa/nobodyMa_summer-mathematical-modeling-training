%% 基于优化参数的温度场模拟
clc; clear; close all;

%% 1. 加载优化参数
alpha = [3.122e-04, 2.232e-03, 2.698e-03, 8.305e-03, 9.694e-02, 8.969e-06]; % 热扩散系数 [m^2/s]
h = [4.225e-03, 5.795e-04, 6.716e-04, 1.931e-04, 6.185e-06, 9.790e-03];       % 对流系数 [W/(m^2·K)]

%% 2. 设置新参数
params = struct();
params.v = 0.78/60;          % 新细线速度 [m/s]
params.L = 7.5e-5;           % 细条半厚度 [m]
params.T0 = 25;              % 初始温度 [°C]

% 新温区定义 [起始位置，结束位置] (单位：m)
params.zones = {[0.25,1.975], [2.025,2.33], [2.38,2.685],...
               [2.735,3.395], [3.455,4.105]};
params.temps = [173, 198, 230, 257, 25]; % 新设定温度 [°C]
params.gaps = [0.05, 0.05, 0.05, 0.05]; % 温区间隔长度 [m]

%% 3. 空间和时间网格设置
Nz = 50;                    % 空间网格点数
z = linspace(0, params.L, Nz); % 空间网格 (0到L)

% 计算总时间 (覆盖整个加热炉长度)
total_length = params.zones{end}(2) + 0.25; % 炉后延伸0.25m
total_time = total_length / params.v;      % 总时间 [s]
t = (0:0.05:total_time);           % 时间网格

%% 4. 求解PDE
sol = pdepe(0, @(z,t,u,DuDz) heatpde(z,t,u,DuDz,params,alpha,h),...
            @(z) heatic(z,params),...
            @(zl,ul,zr,ur,t) heatbc(zl,ul,zr,ur,t,params,alpha,h),...
            z, t);

%% 5. 提取温度场数据
T = sol(:,:,1); % 温度场 (时间×空间)

% 创建对称温度场 (y轴从-L到L)
z_sym = [-fliplr(z(2:end)), z];
T_sym = [fliplr(T(:,2:end)), T];

% 创建位置坐标
x_pos = params.v * t'; % 位置坐标 [m]

%% 6. 绘制三维温度场（改进版双坐标显示）
figure;

% 主三维曲面图
surf(t, z_sym*1e6, T_sym', 'EdgeColor', 'none');
colormap('jet');
colorbar;
xlabel('时间 (s)', 'FontSize', 12);
ylabel('厚度方向位置 (μm)', 'FontSize', 12);
zlabel('焊接区域温度 (°C)', 'FontSize', 12);
title('焊接区域温度分布三维图', 'FontSize', 14);

grid on;

% 标记温区边界（时间坐标）- 使用平面标记
zone_times = cellfun(@(x) x(1)/params.v, params.zones); % 温区起始时间
zone_times = [zone_times, total_time]; % 添加最后一个时间点

% 获取当前坐标轴的Y轴范围
current_ylim = ylim;

% 创建半透明平面标记各温区
for i = 1:length(zone_times)-1
    % 计算当前温区的时间范围
    t_start = zone_times(i);
    t_end = zone_times(i+1);
    
    % 创建平面顶点数据 - 使用获取的Y轴范围
    x_plane = [t_start t_start t_end t_end];
    y_plane = [current_ylim(1) current_ylim(2) current_ylim(2) current_ylim(1)];
    z_plane = [260 260 260 260];
    
    % 绘制半透明平面
    patch(x_plane, y_plane, z_plane, 'k',...
          'FaceAlpha', 0.1, 'EdgeColor', 'none',...
          'DisplayName', sprintf('温区%d', i));
    
    % 在平面中心添加温区标签
    text(mean([t_start t_end]), mean(current_ylim), 265,...
         sprintf('温区%d\n%.0f°C', i, params.temps(i)),...
         'HorizontalAlignment', 'center',...
         'FontSize', 9, 'Color', 'k');
end

% 添加温区边界线
for i = 1:length(zone_times)
    line([zone_times(i) zone_times(i)], current_ylim, [260 260],...
         'Color', 'k', 'LineStyle', '-', 'LineWidth', 1,...
         'HandleVisibility', 'off');
end
view([-26 34])
hold off;

view([-33 34])

%% 7. 绘制表面温度随时间变化曲线
figure;
plot(t, T(:,1), 'LineWidth', 2);
hold on;

% 标记各温区边界
for i = 1:5
    for j = 1:2
    xline(params.zones{i}(j)/params.v, 'k--', 'HandleVisibility', 'off');
    end
end

xlabel('时间 (s)', 'FontSize', 12);
ylabel('焊接区域中心温度 (°C)', 'FontSize', 12);
title('炉温曲线', 'FontSize', 14);
grid on;

% 添加温区标注
text((params.zones{1}(1)+params.zones{1}(2))/(2*params.v)-10, 150, '温区1', 'FontSize', 8);
text((params.zones{2}(1))/(params.v), 150, '温区2', 'FontSize', 8);
text((params.zones{3}(1))/(params.v), 150, '温区3', 'FontSize', 8);
text((params.zones{4}(1)+params.zones{4}(2))/(2*params.v)-10, 150, '温区4', 'FontSize', 8);
text((params.zones{5}(1)+params.zones{5}(2))/(2*params.v)-10, 150, '温区5', 'FontSize', 8);


% 获取中心温度 (z=0处)
center_temp = T(:,1); % 第一列对应z=0处的温度

%% 计算指定位置的温度
% 定义需要查询的位置 [m]
query_positions = [1.1125, 2.1775, 2.5325, 3.04]; 

% 计算对应的时间点 
query_times = query_positions / params.v;

% 插值获取这些时间点的中心温度
query_temps = interp1(t, center_temp, query_times, 'spline');

% 显示结果
fprintf('特定位置中心温度结果:\n');
fprintf('---------------------------------\n');
fprintf('位置(m) | 时间(s) | 温度(°C)\n');
fprintf('---------------------------------\n');
for i = 1:length(query_positions)
    fprintf('%-7.4f | %-7.2f | %-7.2f\n', ...
            query_positions(i), query_times(i), query_temps(i));
end
fprintf('---------------------------------\n');

%% 保存每隔0.5秒的中心温度到CSV文件
output_time = (0:0.5:total_time)';
output_temp = interp1(t, center_temp, output_time, 'spline');

% 创建表格
result_table = table(output_time, output_temp, ...
                    'VariableNames', {'Time_s', 'CenterTemp_C'});

% 写入CSV文件
writetable(result_table, 'result.csv');

fprintf('已成功将每隔0.5秒的中心温度数据保存到result.csv文件\n');


%% 辅助函数 ====================================

function [c,f,s] = heatpde(z,t,u,DuDz,params,alpha,h)
    x = params.v * t;
    [current_alpha, current_h, current_Tw] = get_zone_params(x, alpha, h, params);
    
    c = 1/current_alpha;
    f = DuDz;
    s = 0;
end

function u0 = heatic(z,params)
    u0 = params.T0;
end

function [pl,ql,pr,qr] = heatbc(zl,ul,zr,ur,t,params,alpha,h)
    x = params.v * t;
    [current_alpha, current_h, current_Tw] = get_zone_params(x, alpha, h, params);
    
    pl = 0; ql = 1;         % 左边界: 绝热
    pr = current_h*(ur - current_Tw); qr = 1; % 右边界: 对流
end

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

    if x > params.zones{4}(2) && x < 3.495
        left_x = params.zones{4}(2);
        right_x = params.zones{5}(1);
        
        % 计算插值因子
        frac = (x - left_x) / (right_x - left_x);
        
        % 温度线性插值
        current_alpha = alpha(6);
        current_h = h(6);
        current_Tw = params.temps(4) + frac * (params.temps(5) - params.temps(4));
        return;
    end 
end
