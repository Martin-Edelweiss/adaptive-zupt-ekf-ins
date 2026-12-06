%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%> @file view_data.m  
%> @brief Скрипт визуализации исходных показаний датчиков (IMU) и 
%>        результатов навигационного решения.
%>
%> Скрипт строит 4 окна с графиками:
%>   1. Сырые/калиброванные показания акселерометра, гироскопа и магнитометра.
%>   2. Оценка траектории движения в горизонтальной плоскости (XY).
%>   3. Профиль высоты в зависимости от пройденного расстояния.
%>   4. Модуль линейной скорости во времени.
%>
%> @authors Pavel Marinushkin
%> @copyright Copyright (c) 2014 WTF Instruments, BSD License (open source)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

global SET;

% Формирование временной шкалы
N = size(DATA, 2);
t = 0:SET.Ts:(N-1)*SET.Ts;

%% 1. Графики показаний инерциальных датчиков и магнитометра
figure('Name', 'Показания датчиков (IMU + Mag)', 'NumberTitle', 'off');
clf;

% Акселерометр
subplot(3, 1, 1);
plot(t, DATA(1:3, :)');
xlabel('Время [с]');
ylabel('Удельная сила [м/с^2]');
title('Показания акселерометра');
legend('Ось X', 'Ось Y', 'Ось Z', 'Location', 'best');
box on;
grid on;

% Гироскоп (с учетом компенсации смещения нуля и масштаба)
subplot(3, 1, 2);
gyro_deg = ((DATA(4:6, :) - SET.gyro_bias) * SET.GyroGain)' * 180 / pi;
plot(t, gyro_deg);
xlabel('Время [с]');
ylabel('Угловая скорость [град/с]');
title('Показания гироскопа');
legend('Ось X', 'Ось Y', 'Ось Z', 'Location', 'best');
box on;
grid on;

% Магнитометр
subplot(3, 1, 3);
plot(t, DATA(7:9, :)');
xlabel('Время [с]');
ylabel('Магнитное поле [мГс]');
title('Показания магнитометра');
legend('Ось X', 'Ось Y', 'Ось Z', 'Location', 'best');
box on;
grid on;

%% 2. Траектория движения в горизонтальной плоскости
figure('Name', 'Горизонтальная траектория', 'NumberTitle', 'off');
clf;

% Угол поворота графика для наглядного отображения траектории [град]
angle = 180; 
rotation_matrix = [cosd(angle), -sind(angle);
                   sind(angle),  cosd(angle)];
pos_r = rotation_matrix * x_h(1:2, :);

plot(pos_r(1, :), pos_r(2, :), '-b', 'LineWidth', 2);
hold on;
h_start = plot(pos_r(1, 1),   pos_r(2, 1),   'ro', 'LineWidth', 2, 'MarkerSize', 8);
h_end   = plot(pos_r(1, end), pos_r(2, end), 'r^', 'LineWidth', 2, 'MarkerSize', 8);
hold off;

title('Траектория движения');
legend([h_start, h_end], 'Исходная точка', 'Конечная точка', 'Location', 'best');
xlabel('X [м]');
ylabel('Y [м]');
axis equal;
grid on;
box on;

%% 3. Профиль высоты
figure('Name', 'Профиль высоты', 'NumberTitle', 'off');
clf;

plot(hor_dist, x_h(3, :), '-b', 'LineWidth', 2);
title('Оценка высоты');
xlabel('Пройденное расстояние [м]');
ylabel('Высота Z [м]');
grid on;
box on;

%% 4. Модуль линейной скорости
figure('Name', 'Скорость движения', 'NumberTitle', 'off');
clf;

speed = sqrt(sum(x_h(4:6, :).^2, 1));
plot(t, speed, '-b', 'LineWidth', 1.5);
title('Модуль линейной скорости');
xlabel('Время [с]');
ylabel('|V| [м/с]');
grid on;
box on;
