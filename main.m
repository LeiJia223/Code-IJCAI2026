clear; clc; close all;
tf = 20; 
dt = 0.0001; 
time = 0:dt:tf;
num_steps = length(time);

base_pos = [0; 0; 0];

theta1 = 0;
theta2 = -pi/2;
theta3 = -pi/2;
theta4 = 0;
theta5 = pi/2;
theta6 = pi/2;

q = [theta1; theta2; theta3; theta4; theta5; theta6];
DH_params = getDHParams(q);
J_ = computeJacobian(q, DH_params);
J_history = zeros(3,6,num_steps);

T_traj = 20;                 
omega  = 2.17*pi / T_traj;     
theta  = omega * time;
radius = 0.12;              
center = [0.42, -0.12, 0.61];
R = 4;                      
r = 1;                       
d = 3;                     
th_tmp = linspace(0, 2*pi, 4000);
k = (R - r)/r;
y_tmp = (R - r)*cos(th_tmp) + d*cos(k*th_tmp);
z_tmp = (R - r)*sin(th_tmp) - d*sin(k*th_tmp);
rho_max = max(sqrt(y_tmp.^2 + z_tmp.^2));
s = radius / rho_max;
x_h = 0 * time;
y0 = s * ( (R - r)*cos(theta) + d*cos(k*theta) );
z0 = s * ( (R - r)*sin(theta) - d*sin(k*theta) );
phi = deg2rad(90); 
y_h =  cos(phi)*y0 - sin(phi)*z0;
z_h =  sin(phi)*y0 + cos(phi)*z0;
rd = [ center(1) + x_h;
       center(2) + y_h;
       center(3) + z_h ];
r_d_dot_x = 0 * time;
y0_dot = s * ( -(R - r)*omega*sin(theta) - d*(k*omega)*sin(k*theta) );
z0_dot = s * (  (R - r)*omega*cos(theta) - d*(k*omega)*cos(k*theta) );
r_d_dot_y =  cos(phi)*y0_dot - sin(phi)*z0_dot;
r_d_dot_z =  sin(phi)*y0_dot + cos(phi)*z0_dot;
rd_dot0 = [r_d_dot_x; r_d_dot_y; r_d_dot_z];
r_d_ddot_x = 0 * time;
y0_ddot = s * ( -(R - r)*(omega^2)*cos(theta) - d*(k*omega)^2*cos(k*theta) );
z0_ddot = s * ( -(R - r)*(omega^2)*sin(theta) + d*(k*omega)^2*sin(k*theta) );
r_d_ddot_y =  cos(phi)*y0_ddot - sin(phi)*z0_ddot;
r_d_ddot_z =  sin(phi)*y0_ddot + cos(phi)*z0_ddot;
rd_ddot0 = [r_d_ddot_x; r_d_ddot_y; r_d_ddot_z];

[T_all, o_all] = fkine(q, DH_params);
joint1 = base_pos + o_all{1};
joint2 = base_pos + o_all{2};
joint3 = base_pos + o_all{3};
joint4 = base_pos + o_all{4};
joint5 = base_pos + o_all{5};
joint6 = base_pos + o_all{6};
end_effector = joint6;
r_t = end_effector; 
joints = [joint1, joint2, joint3, joint4, joint5, r_t];

x = zeros(6,1);
thetadd_history = zeros(6,num_steps);

u = zeros(6, 1);
lambda = zeros(3, 1); 
lam2 = zeros(3,1);
J_dot_= computeJacobianDot(q, u, DH_params);
J_dot = J_dot_(1:3,:);


u_min = [-0.6; -0.6; -0.6; -0.6; -0.6; -0.6]; 
u_max = [0.6; 0.6; 0.6; 0.6; 0.6; 0.6]; 

x_min = [-2; -2; -2; -2; -2; -2];
x_max = [2; 2; 2; 2; 2; 2];

lambda_min = [-15;-15;-15];
lambda_max = [15;15;15];

r_t_history = zeros(3, num_steps);
joint1_history = zeros(3, num_steps);
joint2_history = zeros(3, num_steps);
joint3_history = zeros(3, num_steps);
joint4_history = zeros(3, num_steps);
joint5_history = zeros(3, num_steps);
rd_history = zeros(3, num_steps); 
obsBBox = ur5_to_box(DH_params,dt);
p_s =  [0.41500;0.33225;0.084159;0.11915;0.07465;0.06230];
d1 = 0.04; 
d2 = 0.08; 
[pc, Jc] = ur5_nearest_pc_jc(base_pos, joints, obsBBox, T_all);
[pces,Jces] = obcompared(base_pos, joints, obsBBox, T_all,q, p_s);
r_oc = sign(pc - obsBBox);
Jo = -[ r_oc(1) * Jces(1,:);
r_oc(2) * Jces(2,:);
r_oc(3) * Jces(3,:)];
p_srea = [0.42500;0.39225;0.089159;0.10915;0.09465;0.08230];
[phis, phi, H] = JacoPhi(q);
ulef = [u.', zeros(1, 12);  
      zeros(1, 6), u.', zeros(1, 6); 
      zeros(1, 12), u.']; 

J_cc = zeros(3,6);
rd_t = rd(:, 1);
rd_dot = rd_dot0(:, 1);
error_ = r_t - rd_t;

r_tdot = J_ * u;
r_tddot = J_dot * u  + J_ * x;

prev_dist = norm(pc-obsBBox);
v_snapshot = 0;

for t_idx = 1:num_steps
    t = time(t_idx);
    theta_history(:,t_idx) = [theta1;theta2;theta3;theta4;theta5;theta6];
    thetadot_history(:,t_idx) = u; 
    r_tdot_history(:,t_idx) = r_tdot;
    endspeed_history(:,t_idx) = J_ * u;
    rd_history(:, t_idx) = rd_t;
    r_t_history(:, t_idx) = r_t;
    thetadd_history(:,t_idx)= x;
    error_his(:,t_idx) = error_;
    pc_history(:,t_idx) = pc;
    p_history(:,t_idx) = p_s;
    prea_history(:,t_idx) = p_srea;
    obsBBox_history(:,t_idx) = obsBBox; 
    dist_history(:,t_idx) = norm(pc - obsBBox) ;
    Jcc_history(:, :, t_idx) = J_cc;
    J_history(:, :, t_idx) = J_;
    Jces_history(:, :, t_idx) = Jces;
    Jc_history(:, :, t_idx) = Jc;
    joint1_history(:, t_idx) = joint1; 
    joint2_history(:, t_idx) = joint2; 
    joint3_history(:, t_idx) = joint3; 
    joint4_history(:, t_idx) = joint4; 
    joint5_history(:, t_idx) = joint5; 
    rd_t = rd(:, t_idx);
    rd_dot = rd_dot0(:, t_idx); 
    DH_params = getDHParams(q);
    J_ = computeJacobian(q, DH_params);
    [T_all, o_all] = fkine(q, DH_params);
    joint1 = base_pos + o_all{1};
    joint2 = base_pos + o_all{2};
    joint3 = base_pos + o_all{3};
    joint4 = base_pos + o_all{4};
    joint5 = base_pos + o_all{5};
    joint6 = base_pos + o_all{6};
    end_effector = joint6;    
    r_t = end_effector; 
    r_tdot = J_ * u;

    [phis, phi, H] = JacoPhi(q);
    ulef = [u.', zeros(1, 12); 
          zeros(1, 6), u.', zeros(1, 6); 
          zeros(1, 12), u.'];
    p_s = p_s + dt * 4000 * ((2.5 * phis'*(ulef'*ulef)*phis + 4 * (H' * H) + 5e-5*eye(6)) \ (phis' * ulef' * 2.5 * (r_tdot - ulef * phis * p_s) + 4 * H' * (r_t - H * p_s)));
    J_phi = phis * p_s;
    J_cc = [J_phi(1:6)';J_phi(7:12)';J_phi(13:18)'];

    joints = [joint1, joint2, joint3, joint4, joint5, r_t];
    obsBBox = ur5_to_box(DH_params,dt);
    [pc, Jc] = ur5_nearest_pc_jc(base_pos, joints, obsBBox, T_all);
    [pces,Jces] = obcompared(base_pos, joints, obsBBox, T_all, q, p_s);
    diff_vec = pc - obsBBox;
    dist = norm(diff_vec);
    if dist > 1e-6
        r_oc = diff_vec / dist;
    else
        r_oc = zeros(3,1);
    end
    Jo = -[ r_oc(1) * Jces(1,:);
            r_oc(2) * Jces(2,:);
            r_oc(3) * Jces(3,:)];
    proj_u = eye(6) * u + J_cc' * lambda + Jo' * lam2;
    proj_x = -u + max(u_min, min(u_max, (u - proj_u)));
    x = max(x_min, min(x_max, 6666 * proj_x));
    proj_lambda = J_cc * u - rd_dot + 2 * (r_t - rd_t);
    lambda_dot = max(lambda_min,min(lambda_max, 6666 * proj_lambda));
 
    if (prev_dist >= d2) && (dist < d2)
       v_snapshot = max(Jo*u,0);
    end
    if dist <= d1
        Sd = 0;
    elseif dist < d2
        term = (pi/2) * (dist - d1) / (d2 - d1);  
        Sd   = (sin(term))^2;
    else
        Sd = 1;
    end
    Sd = max(0, min(1, Sd));
    nu = Sd * v_snapshot;  
    obs_violation = max(Jo*u - nu + lam2, 0); 
    k_lam   = 10000;  
    k_decay = 0;     
    if dist >= d2
        lam2_dot = k_decay * lam2;                
    else
        lam2_dot = k_lam * (obs_violation - 1 * lam2); 
    end

    u = u + dt * x;
    lambda = lambda + dt * lambda_dot;
    lam2 = lam2 + dt * lam2_dot;
    theta1 = theta1 + dt * u(1);
    theta2 = theta2 + dt * u(2);
    theta3 = theta3 + dt * u(3);
    theta4 = theta4 + dt * u(4);
    theta5 = theta5 + dt * u(5);
    theta6 = theta6 + dt * u(6);
    q = [theta1; theta2; theta3; theta4; theta5; theta6];
    error_ = r_t - rd_t;
    prev_dist = dist;
end


lineStyles = {'-s',':','-','-.','-o','--'};

figure;
plot(time, error_his(1,:), '-.','LineWidth',2); hold on;
plot(time, error_his(2,:), '--','LineWidth',2);
plot(time, error_his(3,:), ':','LineWidth',2);
hold off;
legend('e_x','e_y','e_z','Location','best');
xlabel('time (s)');
ylabel('$\|\mathbf{e}(t)\|_{F}$', 'Interpreter','latex');
grid on;


figure;
hold on;
plot( time, theta_history(1,:), ...
      lineStyles{1}, ...              
      'LineWidth'    , 0.1, ...
      'MarkerIndices', 1:6000:num_steps, ...
      'MarkerSize'   , 6);
plot(time, theta_history(2,:), lineStyles{2}, 'LineWidth', 2);
plot(time, theta_history(3,:), lineStyles{3}, 'LineWidth', 2);
plot(time, theta_history(4,:), lineStyles{4}, 'LineWidth', 2);
plot( time, theta_history(5,:), ...
      lineStyles{5}, ...           
      'LineWidth'    , 0.1, ...
      'MarkerIndices', 1:6000:num_steps, ...
      'MarkerSize'   , 6);
plot(time, theta_history(6,:), lineStyles{6}, 'LineWidth', 2);
hold off;
grid on;
xlabel('time (s)');
ylabel('$\boldsymbol{\theta}\;\mathrm{(rad)}$','Interpreter','latex');
legend( {...
    '$\theta_1$','$\theta_2$','$\theta_3$', ...
    '$\theta_4$','$\theta_5$','$\theta_6$' }, ...
    'Interpreter','latex','Location','best');


figure;
hold on;
plot(time, thetadot_history(1,:), ...
      lineStyles{1}, ...            
      'LineWidth'    , 0.1, ...
      'MarkerIndices', 1:6000:num_steps, ...
      'MarkerSize'   , 6);
plot(time, thetadot_history(2,:), lineStyles{2}, 'LineWidth', 2);
plot(time, thetadot_history(3,:), lineStyles{3}, 'LineWidth', 2);
plot(time, thetadot_history(4,:), lineStyles{4}, 'LineWidth', 2);
plot(time, thetadot_history(5,:), ...
      lineStyles{5}, ...             
      'LineWidth'    , 0.1, ...
      'MarkerIndices', 1:6000:num_steps, ...
      'MarkerSize'   , 6);
plot(time, thetadot_history(6,:), lineStyles{6}, 'LineWidth', 2);
plot([time(1), time(end)], [0.6, 0.6], 'r--', 'LineWidth', 1.5);
plot([time(1), time(end)], [-0.6, -0.6], 'r--', 'LineWidth', 1.5);
hold off;
grid on;
ylim([-0.65 0.65]);
xlabel('t (s)','Interpreter','latex');
ylabel('$\dot\theta\;(rad/s)$','Interpreter','latex');
legend( {...
    '$\dot\theta_1$','$\dot\theta_2$','$\dot\theta_3$', ...
    '$\dot\theta_4$','$\dot\theta_5$','$\dot\theta_6$' }, ...
    'Interpreter','latex','Location','best');

figure;
hold on;
lineStyles = {'-s',':','-','-.','-o','--'};
plot(time, thetadd_history(1,:), ...
      lineStyles{1}, ...             
      'LineWidth'    , 0.1, ...
      'MarkerIndices', 1:6000:num_steps, ...
      'MarkerSize'   , 6);
plot(time, thetadd_history(2,:), lineStyles{2}, 'LineWidth', 2);
plot(time, thetadd_history(3,:), lineStyles{3}, 'LineWidth', 2);
plot(time, thetadd_history(4,:), lineStyles{4}, 'LineWidth', 2);
plot(time, thetadd_history(5,:),  ...
      lineStyles{5}, ...           
      'LineWidth'    , 0.1, ...
      'MarkerIndices', 1:6000:num_steps, ...
      'MarkerSize'   , 6);
plot(time, thetadd_history(6,:), lineStyles{6}, 'LineWidth', 2);
plot([time(1), time(end)], [2, 2], 'r--', 'LineWidth', 1.5);
plot([time(1), time(end)], [-2, -2], 'r--', 'LineWidth', 1.5);
hold off;
grid on;
ylim([-2.1 2.1]);
xlabel('$t\;\mathrm{(s)}$','Interpreter','latex');
ylabel('$\ddot{\theta}\;(\mathrm{rad/s^2})$','Interpreter','latex');
legend( {...
    '$\ddot{\theta}_1$', '$\ddot{\theta}_2$', '$\ddot{\theta}_3$', ...
    '$\ddot{\theta}_4$', '$\ddot{\theta}_5$', '$\ddot{\theta}_6$' }, ...
    'Interpreter','latex','Location','best' );





Jacobian_error = sqrt(sum((p_history - prea_history).^2, 1)); 
figure;
plot(time, Jacobian_error, 'b-', 'LineWidth', 1.5);
xlabel('time (s)');
ylabel('physical parameter error');
grid on;


figure;
hold on;
plot( time, p_history(1,:), ...
      lineStyles{1}, ...             
      'LineWidth'    , 0.1, ...
      'MarkerIndices', 1:6000:num_steps, ...
      'MarkerSize'   , 6);
plot(time, p_history(2,:), lineStyles{2}, 'LineWidth', 2);
plot(time, p_history(3,:), lineStyles{3}, 'LineWidth', 2);
plot(time, p_history(4,:), lineStyles{4}, 'LineWidth', 2);
plot( time, p_history(5,:), ...
      lineStyles{5}, ...              
      'LineWidth'    , 0.1, ...
      'MarkerIndices', 1:6000:num_steps, ...
      'MarkerSize'   , 6);
plot(time, p_history(6,:), lineStyles{6}, 'LineWidth', 2);
hold off;
grid on;
xlabel('time (s)');
ylabel('physical parameter estimation');
legend( {...
    'phy_1','phy_2','phy_3', ...
    'phy_4','phy_5','phy_6' }, ...
    'Interpreter','latex','Location','best');


dischange = dist_history; 

figure;
hold on;

plot(time, dischange, '-', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5, ...
     'DisplayName', 'distance');

plot([time(1), time(end)], [d2, d2], 'r--', 'LineWidth', 1.5, ...
     'DisplayName', 'd2');

plot([time(1), time(end)], [d1, d1], 'r-', 'LineWidth', 1.5, ...
     'DisplayName', 'd1');
xlabel('time (s)');
ylabel('distance with obs and mani (m)');
grid on;
legend('Location','northeast');   
hold off;


Jacoobs_error = squeeze(sqrt(sum(sum((Jces_history - Jc_history).^2, 1), 2)));

figure;
plot(time, Jacoobs_error, '-','Color', [0 0.3250 0.0980], 'LineWidth', 1.5);
xlabel('time (s)');
ylabel('obs Jacobian error');
grid on;


Jacoend_error = squeeze(sqrt(sum(sum((Jcc_history - J_history).^2, 1), 2)));
figure;
plot(time, Jacoend_error, '-','Color', [0 0.4470 0.7410], 'LineWidth', 1.5);
xlabel('time (s)');
ylabel('end Jacobian error');
grid on;


eJ = Jacoend_error(:);
if exist('time','var') && numel(time)==numel(eJ)
    t = time(:);
else
    t = (0:numel(eJ)-1)';   
end
minPos = min(eJ(eJ>0));
if isempty(minPos), minPos = 1e-16; end
eJ(eJ<=0) = 0.5*minPos;
figure;
semilogy(t, eJ, 'LineWidth', 1.8);
grid on;
xlabel('t');
ylabel('||J_{cc} - J||_F');
title('Jacobian identification error (log scale)');
ax = gca;
ax.YScale = 'log';
ax.YAxis.Exponent = 0;   
ytickformat('10^{%d}');  



trajectory_error = sqrt(sum((r_t_history - rd_history).^2, 1));
figure;
plot(time, trajectory_error, '-','Color', [0 0 0.5], 'LineWidth', 1.5);
xlabel('time (s)');
ylabel('trajectory error (m)');
grid on;



figure;
hold on;
grid on;
axis equal;
xlabel('X');
ylabel('Y');
zlabel('Z');
plot3(rd(1, :), rd(2, :), rd(3, :), 'b--', 'LineWidth', 1.5, 'DisplayName', 'actual trajectories');
plot3(r_t_history(1, :), r_t_history(2, :), r_t_history(3, :), 'r-', 'LineWidth', 1.5, 'DisplayName', 'predetermined trajectories');
legend;
view(3); 


figure;
hold on;
axis equal;
grid on;
title('UR5 Obstacle Avoidance');
xlabel('X');
ylabel('Y');
zlabel('Z');
xlim([-1, 1]);
ylim([-1, 1]);
zlim([0, 1]);
view(3);

x0 = 0.14;     
y0 = -0.085;  
L  = 0.02;     
z1 = 0;        
z2 = 0.65;    
y1 = y0 - L/2;
y2 = y0 + L/2;

h  = (sqrt(3)/2) * L;
ym = y0;  
V = [ ...
    x0,     y1, z1;   
    x0,     y2, z1;   
    x0 + h, ym, z1;  
    x0,     y1, z2;   
    x0,     y2, z2;   
    x0 + h, ym, z2];  
F = [ ...
    1 2 3;        
    4 6 5;        
    1 2 5;  1 5 4; 
    2 3 6;  2 6 5;  
    3 1 4;  3 4 6]; 
patch('Vertices', V, 'Faces', F, ...
      'FaceColor', [0.6 0.8 1.0], ...
      'EdgeColor', 'k');

plot3(rd(1, :), rd(2, :),rd(3,:) ,'--r', 'LineWidth', 1.5); 


pc_plot = plot3(pc(1),pc(2),pc(3),'r.','MarkerSize',15);

obsBBox_plot = plot3(obsBBox(1), obsBBox(2), obsBBox(3), 'k.','MarkerSize', 10);


base_plot = plot3(base_pos(1), base_pos(2),base_pos(3),  'ks', 'MarkerSize', 10, 'MarkerFaceColor', 'k');
joint1_plot = plot3(joint1(1), joint1(2),joint1(3), 'bo', 'MarkerSize', 5, 'MarkerFaceColor', 'k'); 
joint2_plot = plot3(joint2(1), joint2(2),joint2(3),  'go', 'MarkerSize', 5, 'MarkerFaceColor', 'k'); 
joint3_plot = plot3(joint3(1), joint3(2),joint3(3),  'go', 'MarkerSize', 5, 'MarkerFaceColor', 'k'); 
joint4_plot = plot3(joint4(1), joint4(2),joint4(3),  'go', 'MarkerSize', 5, 'MarkerFaceColor', 'k'); 
joint5_plot = plot3(joint5(1), joint5(2),joint5(3),  'go', 'MarkerSize', 5, 'MarkerFaceColor', 'k'); 
end_effector_plot = plot3(r_t(1), r_t(2), r_t(3),'ro', 'MarkerSize', 5, 'MarkerFaceColor', 'b'); 
arm1_line = plot3([base_pos(1), joint1_history(1, 1)], [base_pos(2), joint1_history(2, 1)],[base_pos(3),joint1_history(3, 1)] ,'g-', 'LineWidth', 2); 
arm2_line = plot3([joint1_history(1, 1), joint2_history(1, 1)], [joint1_history(2, 1), joint2_history(2, 1)],[joint1_history(3, 1), joint2_history(3, 1)], 'g-', 'LineWidth', 2); 
arm3_line = plot3([joint2_history(1, 1), joint3_history(1, 1)], [joint2_history(2, 1), joint3_history(2, 1)],[joint2_history(3, 1), joint3_history(3, 1)], 'g-', 'LineWidth', 2); 
arm4_line = plot3([joint3_history(1, 1), joint4_history(1, 1)], [joint3_history(2, 1), joint4_history(2, 1)],[joint3_history(3, 1), joint4_history(3, 1)], 'g-', 'LineWidth', 2); 
arm5_line = plot3([joint4_history(1, 1), joint5_history(1, 1)], [joint4_history(2, 1), joint5_history(2, 1)],[joint4_history(3, 1), joint5_history(3, 1)], 'g-', 'LineWidth', 2); 
arm6_line = plot3([joint5_history(1, 1), r_t_history(1, 1)], [joint5_history(2, 1), r_t_history(2, 1)],[joint5_history(3, 1), r_t_history(3, 1)], 'g-', 'LineWidth', 2); 


trajectory_plot = plot(r_t_history(1, 1), r_t_history(2, 1), 'b.', 'MarkerSize', 2);


for t_idx = 1:num_steps
    joint1_pos = joint1_history(:, t_idx); 
    joint2_pos = joint2_history(:, t_idx); 
    joint3_pos = joint3_history(:, t_idx); 
    joint4_pos = joint4_history(:, t_idx); 
    joint5_pos = joint5_history(:, t_idx); 
    end_effector_pos = r_t_history(:, t_idx); 
    pc_pos = pc_history(:, t_idx);
    obsBBox_pos = obsBBox_history(:, t_idx);

    set(obsBBox_plot, 'XData', obsBBox_pos(1), 'YData', obsBBox_pos(2), 'ZData', obsBBox_pos(3)); 
    set(pc_plot, 'XData', pc_pos(1), 'YData', pc_pos(2), 'ZData', pc_pos(3));
    set(joint1_plot, 'XData', joint1_pos(1), 'YData', joint1_pos(2), 'ZData', joint1_pos(3)); 
    set(joint2_plot, 'XData', joint2_pos(1), 'YData', joint2_pos(2), 'ZData', joint2_pos(3)); 
    set(joint3_plot, 'XData', joint3_pos(1), 'YData', joint3_pos(2), 'ZData', joint3_pos(3)); 
    set(joint4_plot, 'XData', joint4_pos(1), 'YData', joint4_pos(2), 'ZData', joint4_pos(3)); 
    set(joint5_plot, 'XData', joint5_pos(1), 'YData', joint5_pos(2), 'ZData', joint5_pos(3)); 
    set(end_effector_plot, 'XData', end_effector_pos(1), 'YData', end_effector_pos(2), 'ZData', end_effector_pos(3)); 
    set(arm1_line, 'XData', [base_pos(1), joint1_pos(1)], 'YData', [base_pos(2), joint1_pos(2)], 'ZData', [base_pos(3), joint1_pos(3)]);
    set(arm2_line, 'XData', [joint1_pos(1), joint2_pos(1)], 'YData', [joint1_pos(2), joint2_pos(2)], 'ZData', [joint1_pos(3), joint2_pos(3)]);
    set(arm3_line, 'XData', [joint2_pos(1), joint3_pos(1)], 'YData', [joint2_pos(2), joint3_pos(2)], 'ZData', [joint2_pos(3), joint3_pos(3)]);
    set(arm4_line, 'XData', [joint3_pos(1), joint4_pos(1)], 'YData', [joint3_pos(2), joint4_pos(2)], 'ZData', [joint3_pos(3), joint4_pos(3)]);
    set(arm5_line, 'XData', [joint4_pos(1), joint5_pos(1)], 'YData', [joint4_pos(2), joint5_pos(2)], 'ZData', [joint4_pos(3), joint5_pos(3)]);
    set(arm6_line, 'XData', [joint5_pos(1), end_effector_pos(1)], 'YData', [joint5_pos(2), end_effector_pos(2)], 'ZData', [joint5_pos(3), end_effector_pos(3)]);
    set(trajectory_plot, 'XData', r_t_history(1, 1:t_idx), 'YData', r_t_history(2, 1:t_idx), 'ZData', r_t_history(3, 1:t_idx)); 
    pause(0.000000000000000001);
end
hold off;



