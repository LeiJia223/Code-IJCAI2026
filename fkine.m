function [T_all, o_all] = fkine(q, DH)
n = size(DH,1);
T_all = cell(1, n);
o_all = cell(1, n);
T_prev = eye(4);
for i = 1:n
    theta = q(i);
    d = DH(i,2);
    a = DH(i,3);
    alpha = DH(i,4);
    T_i = DH2T(theta, d, a, alpha);
    T_prev = T_prev * T_i;
    T_all{i} = T_prev;
    o_all{i} = T_prev(1:3,4);
end
end