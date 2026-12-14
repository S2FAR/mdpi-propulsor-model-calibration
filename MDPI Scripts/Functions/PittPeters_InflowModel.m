function [Xi_dot,Xi_ss,AddlOutputs] = PittPeters_InflowModel(X_inflow,Vhub_IN,Om_IN,Rotor_Coeff,N,R)
% PittPeters_InflowModel - dynamic inflow model with wake skew effects 
%
% REFERENCES: 
% [1] Zhao, Jinggen
% Dynamic Wake Distortion Model for Helicopter Maneuvering Flight
% Georgia Institute of Technology
% 2005
%
% DESCRIPTION: 
%   This function contains a 7-state Pitt-Peters dynamic inflow model with
%   wake skew effects (3 PP + 4 WS) states based on (Ref. 1).
%
% INPUTS: 
%   X_inflow - incoming inflow velocity states [7 x n]
%   Vhub_IN - hub-axis velocities [m/s] 
%   Om_IN - hub-axis rotations [rad/s]
%   Rotor_Coeff - rotor coefficients from (Ref. [1]) [-]
%   N - propeller RPMs
%   R - prop radii
%
% OUTPUTS:
%   Xi_dot - inflow state derivatives [-]
%   Xi_ss - inflow steady-state values [-]
%   
%
% WRITTEN BY:
%   Anthony M. Comer
%   Oklahoma State University
%   Simulation to Flight Applied Research Laboratory (S2FAR)
%   Email: anthony.comer@okstate.edu
%
% HISTORY:
%   10 JAN 2025 - created and debugged, AMC
%   06 JUN 2025 - refined and commented, AMC
%   20 OCT 2025 - refined, commented, and referenced, AMC
%
% ***FOR INTERNAL S2FAR USE ONLY***
%
%%
% R = radius;        % rotor radius (m)
nRotor = length(N);
Om = abs(N)'; %reshape(abs(N),[1,nRotor]);       % angular velocity (rad/s) 
AddlOutputs = [];

% rotor states
Vi0 = X_inflow(1,:);        % uniform component of inflow velocity
V1s = X_inflow(2,:);        % sine-varying component of inflow velocity
V1c = X_inflow(3,:);        % cosine-varying component of inflow velocity
X =   X_inflow(4,:);        % wake skew
S =   X_inflow(5,:);        % wake spacing
kc =  X_inflow(6,:);        % longitudinal wake curvature
ks =  X_inflow(7,:);        % lateral wake curvature

% operating state
% Vfwd = Vhub_IN(1,:); %reshape(Vhub_IN(1,1,:),[1,nRotor]);             % forward velocity (m/s)
% VV = - Vhub_IN(3,:); %reshape(Vhub_IN(3,1,:),[1,nRotor]);             % climb velocity (m/s)
Vfwd = reshape(Vhub_IN(1,1,:),[1,nRotor]);             % forward velocity (m/s)
VV = - reshape(Vhub_IN(3,1,:),[1,nRotor]);             % climb velocity (m/s)

% Note: these were both /(2*Om) prior to my change based on Eqs. 2.29c-d
% and the definition of the non-dimensional rates qbar and pbar from the
% nomenclature section defined as q/Om and p/Om, respectively.
pndm = Om_IN(1,:)./(Om);     % non-dimensional roll rate      % Eq. 2.29c
qndm = Om_IN(2,:)./(Om);     % non-dimensional pitch rate     % Eq. 2.29d

CT = Rotor_Coeff(1,:);          % thrust coefficient
Croll = Rotor_Coeff(2,:);       % rolling moment coefficient
Cpitch = Rotor_Coeff(3,:);      % pitching moment coefficient
 
% constant
KRe = 1;            % wake curvature parameter (calibration)

% calculate non-dimensional velocities
lam0 = Vi0./(Om.*R);    % lambda_i
mu = Vfwd./(Om.*R);     % mu_x
Vc = VV./(Om.*R);       % mu_z

% mass flow parameter associated with mean inflow
Vm = sqrt(mu.^2 + (lam0 + Vc).^2 + 0.0000000000001);
% mass flow parameter associated with higher harmonics of inflow
Vbar = (mu.^2 + (lam0 + Vc).*(2*lam0 + Vc))./Vm + 0.00000000001;
      
% Time constants for rotor dynamic wake distortion model
% Note: Verify whether these are correct.
TX = 32./(15*pi.*Vbar + 0.0000000000001);
TS = 32./(15*pi.*Vm + 0.0000000000001);
TR = 32./(15*pi.*Vbar + 0.0000000000001);

% quasi-steady wake skew
chi = atan(mu./(lam0 + Vc + 0.0000000000001));
X_qs = tan(chi/2); % Eq. 2.29a

% quasi-steady wake spacing
S_qs = 2*pi*Vm; % Eq. 2.29b

% quasi-steady longitudinal wake curvature (no flapping)
kc_qs = qndm./(lam0 + Vc + 0.0000000000001); % Eq. 2.29c

% quasi-steady lateral wake curvature (no flapping)
ks_qs = pndm./(lam0 + Vc + 0.0000000000001); % Eq. 2.29d

% mass matrix in Pitt-Peters model
M = diag([128/(75*pi), 16/(45*pi), 16/(45*pi)]);            % Eq. 3.17

% Augmented L gain matrix, L = Ltilde + dL1 + dL2 + dL3 |   % Eq. 3.11/3.21
l22 = -(5/2).*kc.*X - (3*mu/2).*ks.*(1+3.*(X.^2)/2);        % Eq. 3.14
l32 = -(5/2).*ks.*X - (3*mu/2).*kc.*(1-3.*(X.^2)/2);        % Eq. 3.14

% Ltilde matrix defintion from Eq. 3.19
% Column 1
L11 = 0.5              + KRe*(0           + 0              + 0              );
L21 =   0              + KRe*(ks/2        +0.75.*ks.*X.^2  + (5/4).*mu.*kc.*X);
L31 = (15*pi/64).*X    + KRe*(kc/2        -0.75.*kc.*X.^2  + (5/4).*mu.*ks.*X);

% Column 2
L12 =   0              + KRe*(0           + 0              + 0              );
L22 = 2*(1+X.^2)       + KRe*(0           + 0              + l22            );
L32 =   0              + KRe*(0           + 0              + l32            );

% Column 3
L13 = -(15*pi/64).*X   + KRe*(0           + 0              + 0              );
L23 =   0              + KRe*(0           + 0              - (5/2).*ks.*X   );
L33 = 2*(1-X.^2)       + KRe*(0           + 0              - (3/10).*kc.*X  );

% TIME CONSTANTS, tau = LM
tau1 = L11.*M(1,1);
tau2 = L22.*M(2,2);
tau3 = L33.*M(3,3);

% steady state values of rotor inflow states, [Vio_ss, V1s_ss, V1c_ss] - unit m/s2
Vi0_ss = (L11.*(CT./Vm) + L12.*(-Croll./Vbar) + L13.*(-Cpitch./Vbar)).*Om.*R;
V1s_ss = (L21.*(CT./Vm) + L22.*(-Croll./Vbar) + L23.*(-Cpitch./Vbar)).*Om.*R;
V1c_ss = (L31.*(CT./Vm) + L32.*(-Croll./Vbar) + L33.*(-Cpitch./Vbar)).*Om.*R;

Vi0_dot = (Vi0_ss - Vi0)./(tau1); % axial (into and out of the rotor z axis)
V1s_dot = (V1s_ss - V1s)./tau2;   % sine component flow (along the x axis flow)
V1c_dot = (V1c_ss - V1c)./tau3;   % cosine component flow (along the y axis flow)

% Time derivative of wake distortion parameters
X_dot  = Om.*(X_qs - X)./TX;
S_dot  = Om.*(S_qs - S)./TS;
kc_dot = Om.*(kc_qs - kc)./TR;
ks_dot = Om.*(ks_qs - ks)./TR;

% time derivatives of states
Xi_dot = [Vi0_dot; V1s_dot; V1c_dot; X_dot; S_dot; kc_dot; ks_dot];

% steady state values of states
Xi_ss = [Vi0_ss; V1s_ss; V1c_ss; X_qs; S_qs; kc_qs; ks_qs];

end