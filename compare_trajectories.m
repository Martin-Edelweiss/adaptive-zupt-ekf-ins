%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%> @file compare_trajectories.m
%> @brief Сравнение оценок траектории для трех конфигураций навигационного 
%>        фильтра: EKF-ZUPT, EKF-ZUPT+MAG и AEKF-ZUPT+MAG.
%>
%> Скрипт последовательно запускает базовый и адаптивный фильтры Калмана 
%> в режимах с коррекцией по магнитному курсу и без нее, после чего 
%> отображает полученные горизонтальные траектории на одном графике.
%>
%> @authors Pavel Marinushkin
%> @copyright Copyright (c) 2014 WTF Instruments, BSD License (open source)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear; clc; close all;

global SET;

%% 1. Загрузка данных и запуск всех трех режимов фильтрации
DATA = load_settings();

% Режим 1: EKF-ZUPT (только коррекция по нулевой скорости)
SET.mode = '0';
SET.sigma_vel = [0.01, 0.01, 0.01];
[x_h, ~] = ZUPTaidedINS(DATA);

% Режим 2: EKF-ZUPT+MAG (коррекция по нулевой скорости + магнитометр)
SET.mode = '1';
SET.sigma_vel = [0.5, 0.01, 0.01, 0.01];
[x_h2, ~] = ZUPTaidedINS(DATA);

% Режим 3: AEKF-ZUPT+MAG (адаптивный фильтр + магнитометр)
[x_h3, ~, ~] = ZUPTaidedINS_adaptive(DATA);

%% 2. Построение сравнительного графика траекторий
figure('Name', 'Сравнение алгоритмов фильтрации', 'NumberTitle', 'off');
clf; hold on;

angle = 180; % Угол поворота графика для наглядного отображения [град]

pos1 = rotate_xy(x_h(1:2, :),  angle);
pos2 = rotate_xy(x_h2(1:2, :), angle);
pos3 = rotate_xy(x_h3(1:2, :), angle);

% Отрисовка траекторий
h_zupt     = plot(pos1(1, :), pos1(2, :), '-r',  'LineWidth', 2);
h_zupt_mag = plot(pos2(1, :), pos2(2, :), '--g', 'LineWidth', 2);
h_aekf     = plot(pos3(1, :), pos3(2, :), '-b',  'LineWidth', 2);

% Маркеры начала и конца каждой траектории
plot(pos1(1, 1), pos1(2, 1), 'ro', 'LineWidth', 1.5);
plot(pos1(1, end), pos1(2, end), 'r^', 'LineWidth', 1.5);

plot(pos2(1, 1), pos2(2, 1), 'go', 'LineWidth', 1.5);
plot(pos2(1, end), pos2(2, end), 'g^', 'LineWidth', 1.5);

h_start = plot(pos3(1, 1),   pos3(2, 1),   'bo', 'LineWidth', 2, 'MarkerSize', 8);
h_end   = plot(pos3(1, end), pos3(2, end), 'b^', 'LineWidth', 2, 'MarkerSize', 8);

hold off;

title('Сравнение траекторий движения');
legend([h_start, h_end, h_zupt, h_zupt_mag, h_aekf], ...
       'Исходная точка', 'Конечная точка', ...
       'EKF-ZUPT', 'EKF-ZUPT+MAG', 'AEKF-ZUPT+MAG', ...
       'Location', 'best');
xlabel('X [м]');
ylabel('Y [м]');

axis equal;
grid on;
box on;
% xlim([-25, 47.5]); ylim([-32.5, 20]);

%% Вспомогательная функция поворота координат
function pos_rot = rotate_xy(pos, angle_deg)
    R = [cosd(angle_deg), -sind(angle_deg);
         sind(angle_deg),  cosd(angle_deg)];
    pos_rot = R * pos;
end
