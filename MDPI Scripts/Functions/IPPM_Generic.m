function [RPM_out] = IPPM_Generic(T_N,AOI,V_ms,rho,delta_RPM,Xvec)

% inputs
% T_N: demanded thrust per propeller (N)
% V_ms: velocity normal to disk (m/s)
% rho: air density (kg/m3)
% delta_RPM: additive correction to inverse model RPM
% Xvec: poly33 fit polynomials from the RSE fits

% outputs
% RPM: predicted RPM to achieve demanded thrust

% using the angle of indicence of the flow, determine the velocity
% of the incoming flow normal to the disk (V)
% V_norm = V*cosd(AOI), where AOI is the angle of the tilting propeller
V = V_ms*cosd(AOI);

% execute the response surface equation
RPM_rse =   Xvec(1) +...
            Xvec(2).*T_N +...
            Xvec(3).*V +...
            Xvec(4).*T_N.^2 +...
            Xvec(5).*T_N.*V +...
            Xvec(6).*V.^2 +...
            Xvec(7).*T_N.^3 +...
            Xvec(8).*T_N.^2.*V +...
            Xvec(9).*T_N.*V.^2 +...
            Xvec(10).*V.^3;

% correct for air density
sigma = rho/1.225;
RPM_corr = RPM_rse/sqrt(sigma);

% add RPM correction
RPM_out = RPM_corr + delta_RPM;

end