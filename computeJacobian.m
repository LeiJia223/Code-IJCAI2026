function J = computeJacobian(q, DH)
n = size(DH,1);       
T = eye(4);
o_all = zeros(3, n+1);  
z_all = zeros(3, n+1);  
o_all(:,1) = [0; 0; 0];
z_all(:,1) = [0; 0; 1];

for i = 1:n
    theta = q(i);         
    d = DH(i,2);
    a = DH(i,3);
    alpha = DH(i,4);
    T_i = DH2T(theta, d, a, alpha);
    T = T * T_i;
    o_all(:, i+1) = T(1:3,4);  
    z_all(:, i+1) = T(1:3,3);  
end

o_n = o_all(:, end);

J = zeros(3, n);
for i = 1:n
    J(:, i) = cross(z_all(:, i), (o_n - o_all(:, i)));
end

end
