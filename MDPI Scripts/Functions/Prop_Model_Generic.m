function [X_out] = Prop_Model_Generic(N,AOI,V_ms,rho,delta_X,Xvec)

% inputs
% N: propeller RPM
% V_ms: velocity normal to disk (m/s)
% rho: air density (kg/m3)
% delta_X: additive correction to the model itself
% Xvec: poly33 fit polynomials from the RSE fits

% outputs
% X_out: predicted [thrust, torque, or power] in SI units

% using the angle of indicence of the flow, determine the velocity
% of the incoming flow normal to the disk (V)
% V_norm = V*cosd(AOI), where AOI is the angle of the tilting propeller
V = V_ms*cosd(AOI);

% execute the response surface equation
X_rse =     Xvec(1) +...
            Xvec(2).*N +...
            Xvec(3).*V +...
            Xvec(4).*N.^2 +...
            Xvec(5).*N.*V +...
            Xvec(6).*V.^2 +...
            Xvec(7).*N.^3 +...
            Xvec(8).*N.^2.*V +...
            Xvec(9).*N.*V.^2 +...
            Xvec(10).*V.^3;

% correct for air density
sigma = rho/1.225;
X_corr = X_rse*sigma;

% add RPM correction
X_out = X_corr + delta_X;

end