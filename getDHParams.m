function DH = getDHParams(q)
if numel(q) ~= 6
    error('input is error');
end
DH = [ q(1), 0.089159, 0,      pi/2;
       q(2), 0,        -0.42500,  0;
       q(3), 0,        -0.39225, 0;
       q(4), 0.10915,  0,       pi/2;
       q(5), 0.09465,  0,      -pi/2;
       q(6), 0.08230,  0,       0];
end