close all; clear; clc; format default;

fc = (8:1/10000:18)*1e9;
step = spurs.fm / 2;
dist = abs(fc - step * round(fc / step));
bad  = dist < 40e6 / 2;
mask = dist == 0;

% figure;
% plot(fc, dist, 'LineWidth', 1.5)
% xlabel('f_c (GHz)'); ylabel('spur dist');
fc(mask)/1e9
fc(bad)/1e9
