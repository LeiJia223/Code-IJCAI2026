function [pc,Jc] = obcompared(base_pos, joints, obs, T_all, q, p_s)
P  = [base_pos, joints];  
po = obs;
z = zeros(3,6);  o = zeros(3,6);

use_identified = (nargin >= 6) && ~isempty(q) && ~isempty(p_s);
if use_identified
    a  = [0,          -p_s(1), -p_s(2), 0,        0,        0       ];
    al = [pi/2,        0,       0,      pi/2,    -pi/2,     0       ];
    d  = [p_s(3),      0,       0,      p_s(4),   p_s(5),   p_s(6)  ];
    th = q(:).';
    T = eye(4);
    for j = 1:6
        T = T * dh_T(a(j), al(j), d(j), th(j));
        R0j     = T(1:3,1:3);
        z(:,j)  = R0j(:,3);
        o(:,j)  = base_pos + T(1:3,4);
    end
else
    for j = 1:6
        R0j     = T_all{j}(1:3,1:3);
        z(:,j)  = R0j(:,3);
        o(:,j)  = base_pos + T_all{j}(1:3,4);
    end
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
aP = P(:, target_k-1);  
bP = P(:, target_k);   
v  = bP - aP;

Ja = JP(:,:, target_k-1);
Jb = JP(:,:, target_k);

den   = max(v.'*v, 1e-12);
num   = (po - aP).' * v;
tsraw = num / den;
ts    = min(1, max(0, tsraw));

pc = aP + ts * v;

if ts <= 1e-6
    Jc = Ja;
elseif ts >= 1 - 1e-6
    Jc = Jb;
else
    Jc = (1 - ts) * Ja + ts * Jb;
end

end

function T = dh_T(a, alpha, d, theta)
ca = cos(alpha);  sa = sin(alpha);
ct = cos(theta);  st = sin(theta);
T = [ ct, -st*ca,  st*sa, a*ct;
      st,  ct*ca, -ct*sa, a*st;
       0,     sa,     ca,    d;
       0,      0,      0,    1 ];
end