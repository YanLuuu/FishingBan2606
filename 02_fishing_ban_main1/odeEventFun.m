function [value,isterminal,direction] = odeEventFun(t,B,TimeLength,timeend)
% odeEventFun
% 1. TimeLength
% 2. 1e-5 /

extinction_threshold = 1e-5;

time_value = t + timeend - TimeLength;

extinction_value = min(B) - extinction_threshold;

value = [time_value; extinction_value];

isterminal = [1; 1];

% 0 0
direction = [1; -1];

