
function [r1,v1,k_r,k_v] = RK4_central_body(r0,v0,h,mu)
    format long; 
     k_r = [];
     k_v =[];
     r = r0;
     v = v0;
     for i = 1:2
         r_norm = norm(r);
         a = -mu/(r_norm^3) * r;
         ra = r0 + (.5*h)*v;
         ra_dot = v0 + (.5*h)*a;
         k_r = [k_r;v];
         k_v = [k_v;a];
         r = ra;
         v = ra_dot;
     end
     r_norm = norm(r);
     a = -mu/(r_norm^3) * r;
     ra = r0 + (h)*v; %slide 48
     ra_dot = v0 + (h)*a; %slide 48
     k_r = [k_r;v];
     k_v = [k_v;a];
     r = ra;
     v = ra_dot;
     k_r = [k_r; v];
     r_norm = norm(r);
     a = -mu/(r_norm^3) * r;
     k_v = [k_v; a];

     r1 = r0 + h*((k_r(1,:)/6)+(k_r(2,:)/3)+(k_r(3,:)/3)+(k_r(4,:)/6));
     v1 = v0 + h*((k_v(1,:)/6)+(k_v(2,:)/3)+(k_v(3,:)/3)+(k_v(4,:)/6));
end