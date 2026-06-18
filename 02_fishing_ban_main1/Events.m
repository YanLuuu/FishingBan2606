function [value, isterminal, direction] = Events(~,y)
    % when value (i) is equal to 0, event i is triggered
    % check for extinction event
     value = 1 + 0*y;
     y = (y<1e-5);
     idx = find(y==1);
     value(idx) = 0;
    isterminal = 1 + 0*y; % terminate after the first event
    direction = 0 + 0.*y;  % get all the zeros   
end   