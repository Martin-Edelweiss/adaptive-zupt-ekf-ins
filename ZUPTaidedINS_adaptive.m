%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%> @file ZUPTaidedINS_adaptive.m
%> @brief Адаптивная ИНС с коррекцией по нулевой скорости (Adaptive ZUPT-EKF).
%>
%> Расширенная версия алгоритма ZUPTaidedINS с динамической адаптацией 
%> матрицы шумов измерений R на основе скользящего окна дисперсии 
%> ускорений и динамического ускорения платформы.
%>
%> @param DATA Матрица измерений [9 x N] (акселерометр, гироскоп, магнитометр)
%> @return x_h Вектор оценки состояния [9 x N] (позиция, скорость, углы)
%> @return hor_dist Пройденное горизонтальное расстояние [1 x N], м
%> @return debug Структура с диагностическими параметрами (alpha, variance)
%>
%> @authors Pavel Marinushkin
%> @copyright Copyright (c) 2014 WTF Instruments, BSD License (open source)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [x_h, hor_dist, debug] = ZUPTaidedINS_adaptive(DATA)
global SET;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Инициализация фильтра                     %%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
N = size(DATA, 2);

pitch = -asin(DATA(1,1) / SET.g);
roll  = atan2(DATA(2,1), DATA(3,1));
yaw   = SET.init_heading;

attitude = [roll; pitch; yaw];

Rb2n = [cos(pitch)*cos(yaw), (sin(roll)*sin(pitch)*cos(yaw))-(cos(roll)*sin(yaw)), (cos(roll)*sin(pitch)*cos(yaw))+(sin(roll)*sin(yaw));
        cos(pitch)*sin(yaw), (sin(roll)*sin(pitch)*sin(yaw))+(cos(roll)*cos(yaw)), (cos(roll)*sin(pitch)*sin(yaw))-(sin(roll)*cos(yaw));
        -sin(pitch),          sin(roll)*cos(pitch),                                 cos(roll)*cos(pitch)];
Rb2n_prev = Rb2n;

heading = zeros(1, N);
heading(1) = SET.init_heading;

f_t = zeros(3, N);
f_t(:,1) = Rb2n * DATA(1:3,1);

P = zeros(9);

x_h = zeros(9, N);
x_h(1:3,1) = SET.init_pos;
x_h(7:9,1) = attitude;

hor_dist = zeros(1, N);

if strcmp(SET.mode, '1')
    H = zeros(4, 9);
    H(1, 9) = 1;
    H(2:4, 4:6) = eye(3);
else
    H = [zeros(3), eye(3), zeros(3)];
end

R = diag(SET.sigma_vel.^2);
Q = diag([0 0 0 SET.sigma_acc SET.sigma_acc SET.sigma_acc ...
          SET.sigma_gyro SET.sigma_gyro SET.sigma_gyro] * SET.Ts).^2;

% Параметры адаптивного скользящего окна
W = 100;
Buffer = [];
debug.alpha = zeros(1, N);
debug.variance = [];

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Основной цикл фильтрации                  %%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
for k = 2:N
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Этап прогноза (Time Update)    %
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    gyro_s1 = (DATA(4:6,k) - SET.gyro_bias) * SET.GyroGain;
    
    OMEGA = [ 0,          -gyro_s1(3),  gyro_s1(2);
              gyro_s1(3),  0,          -gyro_s1(1);
             -gyro_s1(2),  gyro_s1(1),  0];
         
    Rb2n = Rb2n_prev * (2*eye(3) + OMEGA*SET.Ts) / (2*eye(3) - OMEGA*SET.Ts);
    f_t(:,k) = 0.5 * (Rb2n + Rb2n_prev) * DATA(1:3,k);
    
    g_vec = [0; 0; SET.g];
    x_h(4:6,k) = x_h(4:6,k-1) + ((f_t(:,k) - g_vec) + (f_t(:,k-1) - g_vec)) * SET.Ts / 2;
    x_h(1:3,k) = x_h(1:3,k-1) + (x_h(4:6,k) + x_h(4:6,k-1)) * SET.Ts / 2;
    
    St = [ 0,        -f_t(3,k),  f_t(2,k);
           f_t(3,k),  0,        -f_t(1,k);
          -f_t(2,k),  f_t(1,k),  0];
      
    F = [eye(3),   SET.Ts*eye(3), zeros(3,3);
         zeros(3), eye(3),        -SET.Ts*St;
         zeros(3), zeros(3),      eye(3)];
     
    P = F * P * F' + Q;
    P = (P + P') / 2;
    
    if isfield(SET, 'mA') && isfield(SET, 'mb')
        mag_cal = SET.mA \ (DATA(7:9,k) - SET.mb');
    else
        mag_cal = DATA(7:9,k);
    end
    Bn = 0.5 * (Rb2n + Rb2n_prev) * mag_cal;
    heading(k) = MAG(Bn);
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Адаптация матрицы R            %
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    dynacc = abs(DATA(1:3,k-1) - g_vec);
    alpha = norm(dynacc);
    debug.alpha(k) = alpha;
    
    if size(Buffer, 2) == W
        Buffer(:, 1) = [];
    end
    Buffer = [Buffer, DATA(1:3,k)];
    
    if size(Buffer, 2) == W
        gAbs = vecnorm(Buffer, 2, 1);
        variance = std(gAbs, 1);
        debug.variance = [debug.variance, variance];
        
        r_vel = 0.00002 * alpha + 0.00005 * variance;
        if strcmp(SET.mode, '1')
            r_head = 0.045 * alpha + 0.045 * variance;
            R = diag([r_head, r_vel, r_vel, r_vel]);
        else
            R = diag([r_vel, r_vel, r_vel]);
        end
    end
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Этап коррекции (ZUPT)          %
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    if norm(gyro_s1) < SET.gyro_threshold
        K = (P * H') / (H * P * H' + R);
        
        if strcmp(SET.mode, '1')
            z = [heading(k) - x_h(9,k); -x_h(4:6,k)];
        else
            z = -x_h(4:6,k);
        end
        
        dx = K * z;
        P = (eye(9) - K * H) * P;
        P = (P + P') / 2;
        
        x_h(1:3,k) = x_h(1:3,k) + dx(1:3);
        x_h(4:6,k) = x_h(4:6,k) + dx(4:6);
        
        epsilon = dx(7:9);
        THETA = [ 0,          -epsilon(3),  epsilon(2);
                  epsilon(3),  0,          -epsilon(1);
                 -epsilon(2),  epsilon(1),  0];
        Rb2n = (2*eye(3) + THETA) / (2*eye(3) - THETA) * Rb2n;
        
        x_h(7,k) = atan2(Rb2n(3,2), Rb2n(3,3));
        x_h(8,k) = -atan(Rb2n(3,1) / sqrt(1 - Rb2n(3,1)^2));
        x_h(9,k) = atan2(Rb2n(2,1), Rb2n(1,1));
    end
    
    Rb2n_prev = Rb2n;
    hor_dist(k) = hor_dist(k-1) + hypot(x_h(1,k) - x_h(1,k-1), x_h(2,k) - x_h(2,k-1));
end
end
