%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%> @file ZUPTaidedINS.m
%> @brief Инерциальная навигационная система с коррекцией по нулевой 
%>        скорости (ZUPT) на базе расширенного фильтра Калмана (EKF).
%>
%> Функция выполняет счисление координат, скоростей и углов ориентации по 
%> данным БИНС (акселерометр, гироскоп, магнитометр) с периодическим 
%> обнулением накопленных ошибок в моменты неподвижности объекта.
%>
%> @param DATA Матрица измерений [9 x N]:
%>             1:3 - показания акселерометра (м/с^2)
%>             4:6 - показания гироскопа (рад/с или ед. АЦП с учетом GyroGain)
%>             7:9 - показания магнитометра
%> @return x_h Вектор оценки состояния [9 x N]:
%>             1:3 - координаты (x, y, z), м
%>             4:6 - скорости (vx, vy, vz), м/с
%>             7:9 - углы ориентации (roll, pitch, yaw), рад
%> @return hor_dist Пройденное горизонтальное расстояние [1 x N], м
%>
%> @authors Pavel Marinushkin
%> @copyright Copyright (c) 2014 WTF Instruments, BSD License (open source)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [x_h, hor_dist] = ZUPTaidedINS(DATA)
global SET;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Инициализация фильтра                     %%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
N = size(DATA, 2);

% Начальная ориентация по акселерометрам (предполагается неподвижность)
pitch = -asin(DATA(1,1) / SET.g);
roll  = atan2(DATA(2,1), DATA(3,1));
yaw   = SET.init_heading;

attitude = [roll; pitch; yaw];

% Начальная матрица направляющих косинусов (из связанной СК в навигационную)
Rb2n = [cos(pitch)*cos(yaw), (sin(roll)*sin(pitch)*cos(yaw))-(cos(roll)*sin(yaw)), (cos(roll)*sin(pitch)*cos(yaw))+(sin(roll)*sin(yaw));
        cos(pitch)*sin(yaw), (sin(roll)*sin(pitch)*sin(yaw))+(cos(roll)*cos(yaw)), (cos(roll)*sin(pitch)*sin(yaw))-(sin(roll)*cos(yaw));
        -sin(pitch),          sin(roll)*cos(pitch),                                 cos(roll)*cos(pitch)];
Rb2n_prev = Rb2n;

heading = zeros(1, N);
heading(1) = SET.init_heading;

% Ускорения в навигационной системе координат
f_t = zeros(3, N);
f_t(:,1) = Rb2n * DATA(1:3,1);

% Начальная ковариационная матрица ошибок
P = zeros(9);

% Вектор состояния: [позиция; скорость; ориентация]
x_h = zeros(9, N);
x_h(1:3,1) = SET.init_pos;
x_h(7:9,1) = attitude;

% Пройденное горизонтальное расстояние
hor_dist = zeros(1, N);

% Настройка матрицы наблюдений H
if strcmp(SET.mode, '1')
    % Режим: ZUPT + Магнитный компас
    H = zeros(4, 9);
    H(1, 9) = 1;
    H(2:4, 4:6) = eye(3);
else
    % Режим: Только ZUPT
    H = [zeros(3), eye(3), zeros(3)];
end

% Матрица ковариации шумов измерений R
R = diag(SET.sigma_vel.^2);

% Матрица ковариации шумов процесса Q
Q = diag([0 0 0 SET.sigma_acc SET.sigma_acc SET.sigma_acc ...
          SET.sigma_gyro SET.sigma_gyro SET.sigma_gyro] * SET.Ts).^2;

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Основной цикл фильтрации                  %%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
for k = 2:N
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Этап прогноза (Time Update)    %
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    
    % Компенсация смещения нуля и масштаба гироскопов
    gyro_s1 = (DATA(4:6,k) - SET.gyro_bias) * SET.GyroGain;
    
    % Кососимметрическая матрица угловых скоростей
    OMEGA = [ 0,          -gyro_s1(3),  gyro_s1(2);
              gyro_s1(3),  0,          -gyro_s1(1);
             -gyro_s1(2),  gyro_s1(1),  0];
         
    % Обновление матрицы ориентации (аппроксимация Паде)
    Rb2n = Rb2n_prev * (2*eye(3) + OMEGA*SET.Ts) / (2*eye(3) - OMEGA*SET.Ts);
    
    % Пересчет удельной силы в навигационную СК
    f_t(:,k) = 0.5 * (Rb2n + Rb2n_prev) * DATA(1:3,k);
    
    % Интегрирование скорости и координат методом трапеций
    g_vec = [0; 0; SET.g];
    x_h(4:6,k) = x_h(4:6,k-1) + ((f_t(:,k) - g_vec) + (f_t(:,k-1) - g_vec)) * SET.Ts / 2;
    x_h(1:3,k) = x_h(1:3,k-1) + (x_h(4:6,k) + x_h(4:6,k-1)) * SET.Ts / 2;
    
    % Кососимметрическая матрица удельной силы
    St = [ 0,        -f_t(3,k),  f_t(2,k);
           f_t(3,k),  0,        -f_t(1,k);
          -f_t(2,k),  f_t(1,k),  0];
      
    % Матрица перехода состояний F
    F = [eye(3),   SET.Ts*eye(3), zeros(3,3);
         zeros(3), eye(3),        -SET.Ts*St;
         zeros(3), zeros(3),      eye(3)];
     
    % Прогноз ковариационной матрицы ошибок
    P = F * P * F' + Q;
    P = (P + P') / 2;
    
    % Перевод показаний магнитометра в навигационную СК и расчет курса
    if isfield(SET, 'mA') && isfield(SET, 'mb')
        mag_cal = SET.mA \ (DATA(7:9,k) - SET.mb');
    else
        mag_cal = DATA(7:9,k);
    end
    Bn = 0.5 * (Rb2n + Rb2n_prev) * mag_cal;
    heading(k) = MAG(Bn);
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Этап коррекции (ZUPT)          %
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    if norm(gyro_s1) < SET.gyro_threshold
        % Коэффициент усиления Калмана
        K = (P * H') / (H * P * H' + R);
        
        % Вектор невязки измерений
        if strcmp(SET.mode, '1')
            z = [heading(k) - x_h(9,k); -x_h(4:6,k)];
        else
            z = -x_h(4:6,k);
        end
        
        % Оценка вектора ошибок
        dx = K * z;
        
        % Обновление ковариационной матрицы
        P = (eye(9) - K * H) * P;
        P = (P + P') / 2;
        
        % Коррекция координат и скоростей
        x_h(1:3,k) = x_h(1:3,k) + dx(1:3);
        x_h(4:6,k) = x_h(4:6,k) + dx(4:6);
        
        % Коррекция матрицы ориентации
        epsilon = dx(7:9);
        THETA = [ 0,          -epsilon(3),  epsilon(2);
                  epsilon(3),  0,          -epsilon(1);
                 -epsilon(2),  epsilon(1),  0];
        Rb2n = (2*eye(3) + THETA) / (2*eye(3) - THETA) * Rb2n;
        
        % Извлечение скорректированных углов Эйлера
        x_h(7,k) = atan2(Rb2n(3,2), Rb2n(3,3));
        x_h(8,k) = -atan(Rb2n(3,1) / sqrt(1 - Rb2n(3,1)^2));
        x_h(9,k) = atan2(Rb2n(2,1), Rb2n(1,1));
    end
    
    Rb2n_prev = Rb2n;
    
    % Расчет пройденного горизонтального пути
    hor_dist(k) = hor_dist(k-1) + hypot(x_h(1,k) - x_h(1,k-1), x_h(2,k) - x_h(2,k-1));
end
end
