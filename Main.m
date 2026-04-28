
clear;
format long;
%part 1
FilePath = "/filepathhere";                                     %Set this value equal to the file path you would like the output csv to go
mu = 398600441800000;
We = 72.921151467e-6;
f = 1/298.257223563;
e2 = 2*f - f^2;
Re = 6378137;
%POGO lat lon alt
GS = [76.515 ,291.400,132.000];                                 %Change this to the geodedic coordinates of the ground station of your choosing
r1 = [-12211757.775959 , 9429062.442371, -21428647.221756];     %1st Satellite position vector 
v1 = [-2036.625445, -3312.346224, -247.989882];                 %1st Satellite Velocity vector 
r2 = [-15365447.628128 , 13189062.630639, -17181708.494580];    %2nd Satellite position vector 
v2 = [-3150.030141, -1134.516168, 1949.677579];                 %2nd Satellite velocity vector 
input_date = [4, 20, 2012, 0, 0, 0];                            %Epoch MM, DD, YY, HH, MM, SS
stepcount = 216;                                                %Number of Steps

sinlat = sind(GS(1));
coslat = cosd(GS(1));
sinlon = sind(GS(2));
coslon = cosd(GS(2));
S = sqrt(1-e2*sinlat^2);

ECEF_GS = [(Re/S + (GS(3)))*coslat*coslon, (Re/S + GS(3))*coslat*sinlon, ((Re*(1-e2))/S + GS(3))*sinlat];
T = Topocentric(GS(1),GS(2));
fprintf("GS ECEF Position Vector (m) : %.10f, %.10f, %.10f \n",ECEF_GS(1),ECEF_GS(2),ECEF_GS(3));


f1 = fopen(FilePath,'wt');
fprintf(f1, 'Step, t (s), S1 x(m), S1 y(m), S1 z(m), S1 xdot(m/s), S1 ydot(m/s), S1 zdot(m/s),  S2 x(m), S2 y(m), S2 z(m), S2 xdot(m/s), S2 ydot(m/s), S2 zdot(m/s), S1 El(deg), S1 Az(deg) , S2 El(deg), S2 Az(deg), Ang sep(deg)\n');

h = 200;
t=0;

fprintf(f1,'0, %5.1f, %16.6f, %16.6f, %16.6f, %16.6f, %16.6f, %16.6f, %16.6f, %16.6f, %16.6f, %16.6f, %16.6f, %16.6f\n', t, r1(1), r1(2), r1(3), v1(1), v1(2), v1(3),r2(1), r2(2), r2(3), v2(1), v2(2), v2(3));

for i=1:stepcount
    
    t = t+h;
    input_date = update_date(input_date,h);
    [r1,v1] = RK4_central_body(r1,v1,h,mu);
    [r2,v2] = RK4_central_body(r2,v2,h,mu);
    [ECEF_pos1, Lat_lon1, alt1] = Compute_ECEF_Geo_lat_lon_alt(input_date,r1,We);
    [ECEF_pos2, Lat_lon2, alt2] = Compute_ECEF_Geo_lat_lon_alt(input_date,r2,We);
    distance1 = [ECEF_pos1(1) -  ECEF_GS(1), ECEF_pos1(2) -  ECEF_GS(2) , ECEF_pos1(3) -  ECEF_GS(3)];
    distance2 = [ECEF_pos2(1) -  ECEF_GS(1), ECEF_pos2(2) -  ECEF_GS(2) , ECEF_pos2(3) -  ECEF_GS(3)];
    topo_Distance1 = T * transpose(distance1);
    topo_Distance2 = T * transpose(distance2);
    % Calculate the elevation angle of the satellite from the ground station
    
    elevationAngle1 = atan(topo_Distance1(3)/sqrt(topo_Distance1(1)^2 + topo_Distance1(2)^2));
    elevationAngle2 = atan(topo_Distance2(3)/sqrt(topo_Distance2(1)^2 + topo_Distance2(2)^2));

    if(elevationAngle1>-0.015708||elevationAngle2>-.015708)%.9 in radians
        %fprintf("Elevation Angle (degrees): %.10f \n", elevationAngle*180/pi);
        if(elevationAngle1>-0.015708&&elevationAngle2<-.015708) %only sat 1 in view
            azimuth1 = atan2(topo_Distance1(1)/sqrt(topo_Distance1(1)^2 + topo_Distance1(2)^2),topo_Distance1(2)/sqrt(topo_Distance1(1)^2 + topo_Distance1(2)^2));
            sepangle = acosd(dot(topo_Distance1,topo_Distance2)/(norm(topo_Distance1)*norm(topo_Distance2)));
            fprintf(f1,'%3i, %5.1f, %16.6f, %16.6f, %16.6f, %16.6f, %16.6f,%16.6f,%16.6f, %16.6f, %16.6f,%16.6f, %16.6f, %16.6f, %16.6f, %16.6f, , ,%16.6f\n', i,t, r1(1), r1(2), r1(3), v1(1), v1(2), v1(3),r2(1), r2(2), r2(3), v2(1), v2(2), v2(3), elevationAngle1*180/pi,azimuth1*180/pi,sepangle);
        elseif  (elevationAngle1>-0.015708&&elevationAngle2>-.015708) %both sats in view
            azimuth1 = atan2(topo_Distance1(1)/sqrt(topo_Distance1(1)^2 + topo_Distance1(2)^2),topo_Distance1(2)/sqrt(topo_Distance1(1)^2 + topo_Distance1(2)^2));
            azimuth2 = atan2(topo_Distance2(1)/sqrt(topo_Distance2(1)^2 + topo_Distance2(2)^2),topo_Distance2(2)/sqrt(topo_Distance2(1)^2 + topo_Distance2(2)^2));
            sepangle = acosd(dot(topo_Distance1,topo_Distance2)/(norm(topo_Distance1)*norm(topo_Distance2)));
            fprintf(f1,'%3i, %5.1f, %16.6f, %16.6f, %16.6f, %16.6f, %16.6f,%16.6f,%16.6f, %16.6f, %16.6f,%16.6f, %16.6f, %16.6f, %16.6f, %16.6f, %16.6f, %16.6f ,%16.6f\n', i,t, r1(1), r1(2), r1(3), v1(1), v1(2), v1(3),r2(1), r2(2), r2(3), v2(1), v2(2), v2(3), elevationAngle1*180/pi,azimuth1*180/pi,elevationAngle2*180/pi,azimuth2*180/pi,sepangle);
        else %only sat 2 in view
            azimuth2 = atan2(topo_Distance2(1)/sqrt(topo_Distance2(1)^2 + topo_Distance2(2)^2),topo_Distance2(2)/sqrt(topo_Distance2(1)^2 + topo_Distance2(2)^2));
            sepangle = acosd(dot(topo_Distance1,topo_Distance2)/(norm(topo_Distance1)*norm(topo_Distance2)));
            fprintf(f1,'%3i, %5.1f, %16.6f, %16.6f, %16.6f, %16.6f, %16.6f,%16.6f,%16.6f, %16.6f, %16.6f,%16.6f, %16.6f, %16.6f, , , %16.6f, %16.6f,%16.6f\n', i,t, r1(1), r1(2), r1(3), v1(1), v1(2), v1(3),r2(1), r2(2), r2(3), v2(1), v2(2), v2(3), elevationAngle2*180/pi,azimuth2*180/pi,sepangle);
        end
    else
        fprintf(f1,'%3i, %5.1f, %16.6f, %16.6f, %16.6f, %16.6f, %16.6f,%16.6f,%16.6f, %16.6f, %16.6f,%16.6f, %16.6f, %16.6f \n', i,t, r1(1), r1(2), r1(3), v1(1), v1(2), v1(3),r2(1), r2(2), r2(3), v2(1), v2(2), v2(3));
    end


end
fclose(f1);

function [input_date] = update_date(input_date,h)
    t_increase_min = fix(h/60);
    t_increase_sec = h - t_increase_min*60;
    input_date(5) = input_date(5) + t_increase_min;
    input_date(6) = input_date(6) + t_increase_sec;
    while input_date(6)>=60
        input_date(5) = input_date(5)+1;
        input_date(6) = input_date(6) - 60;
    end
    while input_date(5)>=60
        input_date(4) = input_date(4)+1;
        input_date(5) = input_date(5) - 60;
    end
   input_date(6) = fix(input_date(6));
end

function [T] = Topocentric (lat,lon)
    T = [-sind(lon), cosd(lon),0; -sind(lat)*cosd(lon), -sind(lat)*sind(lon), cosd(lat); cosd(lat)*cosd(lon), cosd(lat)*sind(lon), sind(lat)];
end