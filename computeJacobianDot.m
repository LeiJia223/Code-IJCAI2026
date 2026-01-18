function J_dot_ = computeJacobianDot(q, u, DH_params)

    delta = 1e-5;  
    n = length(q); 
    q_plus = q + delta*u;
    T = eye(4);
    p_plus = zeros(3, n+1);
    z_plus = zeros(3, n+1);
    p_plus(:,1) = [0;0;0];
    z_plus(:,1) = [0;0;1];

    for i = 1:n
        theta = q_plus(i);
        d     = DH_params(i,2);  
        a     = DH_params(i,3);  
        if size(DH_params,2) < 4
            alpha = 0;
        else
            alpha = DH_params(i,4); 
        end

        A = [ cos(theta), -sin(theta)*cos(alpha),  sin(theta)*sin(alpha),  a*cos(theta);
              sin(theta),  cos(theta)*cos(alpha), -cos(theta)*sin(alpha),  a*sin(theta);
              0,           sin(alpha),             cos(alpha),             d;
              0,           0,                      0,                      1];
        T = T * A;
        p_plus(:, i+1) = T(1:3,4);
        z_plus(:, i+1) = T(1:3,3);
    end

    p_e_plus = p_plus(:,end);
    J_plus = zeros(6, n);
    for i = 1:n
        Jp = cross(z_plus(:, i), p_e_plus - p_plus(:, i));
        Jo = z_plus(:, i);
        J_plus(:, i) = [Jp; Jo];
    end
    q_minus = q - delta*u;
    T = eye(4);
    p_minus = zeros(3, n+1);
    z_minus = zeros(3, n+1);
    p_minus(:,1) = [0;0;0];
    z_minus(:,1) = [0;0;1];

    for i = 1:n
        theta = q_minus(i);

        d     = DH_params(i,2);
        a     = DH_params(i,3);
        if size(DH_params,2) < 4
            alpha = 0;
        else
            alpha = DH_params(i,4);
        end

        A = [ cos(theta), -sin(theta)*cos(alpha),  sin(theta)*sin(alpha),  a*cos(theta);
              sin(theta),  cos(theta)*cos(alpha), -cos(theta)*sin(alpha),  a*sin(theta);
              0,           sin(alpha),             cos(alpha),             d;
              0,           0,                      0,                     1];
        T = T * A;
        p_minus(:, i+1) = T(1:3,4);
        z_minus(:, i+1) = T(1:3,3);
    end

    p_e_minus = p_minus(:,end);
    J_minus = zeros(6, n);
    for i = 1:n
        Jp = cross(z_minus(:, i), p_e_minus - p_minus(:, i));
        Jo = z_minus(:, i);
        J_minus(:, i) = [Jp; Jo];
    end

    J_dot_ = (J_plus - J_minus) / (2*delta);
end
