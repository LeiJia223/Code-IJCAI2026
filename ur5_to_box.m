function obs = ur5_to_box(DH, dt)
  box_min = [0.14; -0.075; 0.00];
  box_max = [0.14;  -0.075; 0.65];

  if nargin < 2 || isempty(dt), dt = 0.001; end

  n = size(DH,1);
  T = eye(4);
  P = zeros(3, n+1);        
  P(:,1) = T(1:3,4);         
  for i = 1:n
      th = DH(i,1); di = DH(i,2); ai =+ DH(i,3); al = DH(i,4);
      ca = cos(al); sa = sin(al); ct = cos(th); st = sin(th);
      A = [ ct, -st*ca,  st*sa, ai*ct;
            st,  ct*ca, -ct*sa, ai*st;
             0,     sa,     ca,    di;
             0,      0,      0,     1 ];
      T = T * A;
      P(:,i+1) = T(1:3,4);
  end

  best_d2 = inf;
  obs = P(:,1);   
  target_k = 4; 
  for k = target_k:target_k
      a = P(:,k-1); b = P(:,k);
      v = b - a;   if v.'*v < 1e-14, continue; end

      for t = 0:dt:1
          p = a + t*v;                        
          q = min(max(p, box_min), box_max);  
          inside = all(p >= box_min & p <= box_max);
          if inside
              dx = [p(1)-box_min(1), box_max(1)-p(1)];
              dy = [p(2)-box_min(2), box_max(2)-p(2)];
              dz = [p(3)-box_min(3), box_max(3)-p(3)];
              [~,idx] = min([dx dy dz]);
              if     idx==1, q(1)=box_min(1);
              elseif idx==2, q(1)=box_max(1);
              elseif idx==3, q(2)=box_min(2);
              elseif idx==4, q(2)=box_max(2);
              elseif idx==5, q(3)=box_min(3);
              else           q(3)=box_max(3);
              end
          end

          d2 = sum((p - q).^2);
          if d2 < best_d2
              best_d2 = d2;
              obs = q;                        
          end
      end
  end
end

