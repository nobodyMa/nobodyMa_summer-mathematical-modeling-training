clear; clc; close all;
% 参数定义
p = struct('m_f',4866, 'm_v',2433, 'm_a',1335.535, 'k1',80000, 'lambda_w1',656.3616, ...
           'lambda_1',10000,'lambda_2',10000, 'rho',1025, 'g',9.8, 'r_f',1, 'f',6250, 'omega',1.4005);
p.Sc = pi * p.r_f^2;

% 求解1—1的ODE
[t1,Y1] = ode45(@(t,y) [
                      y(2); 
                      (p.f*cos(p.omega*t) - p.rho*p.g*p.Sc*y(1) - p.lambda_w1*y(2) + ...
                       p.k1*(y(3)-y(1)) + p.lambda_1*(y(4)-y(2))) / (p.m_f + p.m_a);
                      y(4);
                      (-p.k1*(y(3)-y(1)) - p.lambda_1*(y(4)-y(2))) / p.m_v], ...
                      [0 250], [0;0;0;0]);

% 求解1-2的ODE
[t,Y] = ode45(@(t, y) [
    y(2);  
    (p.f * cos(p.omega * t) - p.rho * p.g * p.Sc * y(1) - p.lambda_w1 * y(2) ...
     + p.k1 *(y(4) - y(2))* sqrt(abs(y(4) - y(2)))  + p.lambda_2 * (y(4) - y(2))) / (p.m_f + p.m_a);
    y(4);  
    (-p.k1 *(y(4) - y(2))* sqrt(abs(y(4) - y(2))) - p.lambda_2 * (y(4) - y(2))) / p.m_v],...
    [0 250], [0;0;0;0]);

z_f1 = Y1(:, 1);dz_f1 = Y1(:, 2);z_v1 = Y1(:, 3);dz_v1 = Y1(:, 4);
z_f = Y(:, 1);dz_f = Y(:, 2);z_v = Y(:, 3);dz_v = Y(:, 4);