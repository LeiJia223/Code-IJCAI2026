function [pc, Jc] = ur5_nearest_pc_jc(base_pos, joints, obs, T_all)
P = [base_pos, joints];    
po = obs;

z = zeros(3,6); o = zeros(3,6);
for j = 1:6
    R0j    = T_all{j}(1:3,1:3);
    z(:,j) = R0j(:,3);
    o(:,j) = base_pos + T_all{j}(1:3,4);
end
JP = zeros(3,6,7); 
for k = 1:7
    pk = P(:,k);
    for j = 1:6
        if j <= k-1
            JP(:,j,k) = cross(z(:,j), pk - o(:,j));
        else
            JP(:,j,k) = [0;0;0];
        end
    end
end
target_k = 4; 
a  = P(:, target_k-1);   
b  = P(:, target_k);     
Ja = JP(:,:, target_k-1);
Jb = JP(:,:, target_k);   
v  = b - a;
den = max(v.'*v, 1e-12); 
num = (po - a).' * v;
tsraw = num / den;
ts    = min(1, max(0, tsraw));
pc = a + ts * v;
if ts <= 1e-6
    Jc = Ja;
elseif ts >= 1 - 1e-6
    Jc = Jb;
else
    Jc = (1 - ts) * Ja + ts * Jb;
end
end