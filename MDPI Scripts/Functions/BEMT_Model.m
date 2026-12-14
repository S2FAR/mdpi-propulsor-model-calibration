function [F_hub,Q_hub,Coeff,Wake_Radial] = BEMT_Model(X_inflow,v_loc_BA,w_loc_BA,beta,sin_PSI_IN,cos_PSI_IN,N,FltCon,Setup,nRotor,PSI,PSIW,WakeExternal)
% BEMT_Model - high incidence angle propeller model for SEARCH 
%
% FILE INFORMATION - COAXIAL COUPLING:
%   Supply WakeExternal explicitly; use [] for isolated operation.
%   Otherwise supply a scalar struct with both fields (velocities in m/s):
%     .Axial      - external air velocity along +z_RA (down through disk).
%     .Tangential - signed external air velocity along +psi, independent of
%                   the receiving rotor's spin direction.
%   Each field may be scalar, [1 x nrad x nRotor], or [npsi x nrad x nRotor].
%   Use a row for a single-rotor radial profile; grids/axes must already match.
%   Wake_Radial is always calculated; callers may omit the output.
%   Fields are [1 x nrad x nRotor]: Radius [m],
%   Axial [m/s] (own induced flow), Tangential [m/s] (own disk-plane swirl),
%   and ValidSwirl (false at zero radius or axial through-flow <= 1e-6 m/s).
%   RotorRadius [m] is the source disk radius. DynamicInflowModel maps the
%   outgoing disk-plane wake to a downstream rotor before calling BEMT.
%   BEMT expects already-mapped velocities on its own grid; no self-swirl
%   feedback is added. Axial remains the rotor's own PP-induced velocity.
%
% DESCRIPTION: 
%   This function contains a high incidence angle propeller model for the
%   SEARCH aircraft. The data used to create the model were from the UIUC
%   propeller database for the Aero-Naut CAM carbon two-bladed 16x8 inch
%   propeller (Ref. [1-2]). The propeller model includes a correction to
%   predict high-incidence angle thrust and torque that was derived from
%   Ref. [3].
%
% INPUTS: 
%   V_fps - freestream airspeed [ft/s]
%   rho_slugpft3 - air density [slug/ft^3] 
%   n_rpm - propeller rotational speed [rpm]
%   ip_deg - propeller incidence angle (Ref. [3]) [deg]
%   spin_dir - propeller spin direction (CW = 1, CCW = -1)
%
% OUTPUTS:
%   Tp_lbf - propeller thrust in the hub frame [lbf]
%   Qp_ftlbf - propeller thrust in the hub frame [ft-lbf]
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
%   11 NOV 2025 - CD21 definition update, AMC
%   27 SEP 2026 - always calculate radial wake, including during convergence, AMC
%   27 SEP 2026 - expose disk radius for downstream hover wake mapping, AMC
%   27 SEP 2026 - use explicit empty wake input; remove validation checks, AMC
%
% ***FOR INTERNAL S2FAR USE ONLY***
%
%%
% Empty input disables the imposed wake.
if isempty(WakeExternal)
    WakeExternal = struct('Axial',0,'Tangential',0);
end

nRotorLocal = length(N);            % count the number of entries of N that have been passed down

vi0 = reshape(X_inflow(1,:),[1,1,nRotorLocal]);
v1s = reshape(X_inflow(2,:),[1,1,nRotorLocal]);
v1c = reshape(X_inflow(3,:),[1,1,nRotorLocal]);

% flight conditions
rho = FltCon.rho;
SpeedOfSound = FltCon.SpeedOfSound;

% inflow velocity
v_in = vi0 + (Setup.R/Setup.RotorRadius).*(v1s.*sin_PSI_IN + v1c.*cos_PSI_IN);

% Compute the tangential velocity (U_T, along BA(2)) and the normal velocity
% (U_P, along BA(3)) seen by the blade elements
vz = zeros(size(Setup.R)) + WakeExternal.Axial;
vt = zeros(size(Setup.R)) + WakeExternal.Tangential;

% blade axis tangential and normal velocities
U_T_ba = abs(N).*Setup.R(:,:,1:nRotorLocal) - (sign(N)).* v_loc_BA - sign(N).*vt;
U_P_ba = w_loc_BA + v_in + vz;

% total sectional velocity
U_tot = sqrt(U_T_ba.^2+U_P_ba.^2);

% Mach numbers and Prandl-Glauert correction factor
Mach = U_tot/SpeedOfSound;
MachEff = min(Mach,0.9);

B = 1./sqrt(1-MachEff.^2);
if imag(B)~=0
    warning('imaginary B')
    B = 1;
end

% Prandtl tip loss function
%lam = v_in./((abs(N))*Setup.RotorRadius)
lam = (Setup.R/Setup.RotorRadius).*abs(U_P_ba./U_T_ba);
%lam = v_inflow./((abs(N))*Setup.RotorRadius);
f = (Setup.nBlades/2).*(1-Setup.R/Setup.RotorRadius)./lam;
F = (2/pi)*acos(exp(-f));
% F = ones(1,1,nRotorLocal);
% calculate the angle PHI
phi = atan(U_P_ba./U_T_ba);

% calculate effective sectional angles of attack
ALPHA = beta + Setup.Pitch(:,:,1:nRotorLocal) - phi;
ALPHADEG = ALPHA*180/pi;

%% Sectional Aerodynamics

% Query sectional lift and drag coefficients
RE = FltCon.rho.*U_tot.*Setup.Chord(:,:,1:nRotorLocal)./FltCon.DynVisc;

% sectional coefficients
CL0 = Setup.PropDef.CL0;
CL_a = Setup.PropDef.CL_a;
CL_min = Setup.PropDef.CL_min;
CL_max = Setup.PropDef.CL_max;
CD0 = Setup.PropDef.CD0;
CLCD0 = Setup.PropDef.CLCD0;
REexp = Setup.PropDef.REexp;
REref = Setup.PropDef.REref;
CD2u = Setup.PropDef.CD2u;
CD2l = Setup.PropDef.CD2l; % stand in, but ideally = Setup.PropDef.CD2l;

Cl = (CL0 + CL_a.*ALPHA).*B;
Cl =  max(CL_min,min(CL_max,Cl));

Clmaxclipped = Cl>=CL_max;
Clminclipped = Cl<=CL_min;
DragAddFlag = Clmaxclipped + Clminclipped;

CD2 = CD2u.*ones(size(Cl));
CD2(Cl<CLCD0) = CD2l(Cl<CLCD0);

aCD0 = (CLCD0-CL0)./CL_a;
dCd_stall_mag = 2 * (sin(ALPHA - aCD0)).^2;
dCd_stall = dCd_stall_mag.*DragAddFlag;

Cd = (CD0 + CD2 .* (Cl-CLCD0).^2).*(RE./REref).^(REexp) + dCd_stall;

% Compute element-wise lift and drag forces
dL = (0.5*rho*U_tot.^2) .* Setup.Chord(:,:,1:nRotorLocal) .* Setup.dR .* Cl.*F(:,:,1:nRotorLocal);
dD = (0.5*rho*U_tot.^2) .* Setup.Chord(:,:,1:nRotorLocal) .* Setup.dR .* Cd;

%% Combine Everything

% Compute the element-wise thrust
Thrust = dL.*cos(phi) - dD.*sin(phi);
dT =  Thrust;

% Compute radially-summed and azimuthally-averaged thrust
rotorThrust = Setup.nBlades * sum(sum(Thrust))/(Setup.npsi);

% Compute duct thrust
ductThrust = 0;

% Compute net thrust
T = rotorThrust + ductThrust;

%% ELEMENT WISE FORCES IN BLADE-ALIGNED (BA) FRAME

% unpack necessary items
DiscArea = Setup.DiskArea;
RotorRadius = Setup.RotorRadius;
npsi = Setup.npsi;
nrad = Setup.nrad;

% in blade radial directions (x)
dFx_BA = zeros(npsi,nrad,nRotor);
% in blade tangential directions (y)
% note, account for the direction of rotation!
% if cw-rotating rotor, positive y-axis is in direction of blade tangential
% velocity. If ccw-rotating rotor, positive y-axis is opposite to direction
% of blade tangential velocity.

dFy_BA = -sign(N).*(dL.*sin(phi) + dD.*cos(phi));
% in blade normal direction (z)
dFz_BA = -dT; %-(dL.*cos(phi) - dD.*sin(phi));

% ELEMENT WISE FORCES in ROTOR-ALIGNED (RA) FRAME
% x_RA = x_BA * cos(PSI) - y_BA * sin(PSI)
% y_RA = x_BA * sin(PSI) + y_BA * cos(PSI)
% z_RA = z_BA
% note: for convenience, psi is in degrees!
dFx_RA = dFx_BA.*cosd(PSI) - dFy_BA.*sind(PSI);
dFy_RA = dFx_BA.*sind(PSI) + dFy_BA.*cosd(PSI);
dFz_RA = dFz_BA;

% unpack as necessary
nBlades = Setup.nBlades;      % number of rotor blades
dXBlades_RA = Setup.dXBlades_RA;
dYBlades_RA = Setup.dYBlades_RA;
dZBlades_RA = Setup.dZBlades_RA;

% moments generated on each element w.r.t. center of rotor and expressed in RA frame
dMx_RA = dYBlades_RA.*dFz_RA - dZBlades_RA.*dFy_RA;
dMy_RA = dZBlades_RA.*dFx_RA - dXBlades_RA.*dFz_RA;
dMz_RA = dXBlades_RA.*dFy_RA - dYBlades_RA.*dFx_RA;

% Vane and duct forces and moments
Fxvane_RA = 0;
Fyvane_RA = 0;
Fzvane_RA = 0;
Mxvane_RA = 0;
Myvane_RA = 0;
Mzvane_RA = 0;

Fx_RA_Duct = 0;
Fy_RA_Duct = 0;
Fz_RA_Duct = 0;
Mx_RA_Duct = 0;
My_RA_Duct = 0;
Mz_RA_Duct = 0;


% Note: the above matrices contain elemental forces and moments for ONE
% blade in MULTIPLE azimuthal positions. To get the net forces and moments,
% sum ALL elements of these matrices, MULTIPLY by number of blades, and
% DIVIDE by number of azimuthal positions

% note: add corresponding forces and moments generated due to duct
Fx_RA = nBlades * sum(sum(dFx_RA))/npsi  + Fx_RA_Duct + Fxvane_RA;
Fy_RA = nBlades * sum(sum(dFy_RA))/npsi  + Fy_RA_Duct + Fyvane_RA;
Fz_RA = Setup.ThrustScaler * nBlades * sum(sum(dFz_RA))/npsi  + Fz_RA_Duct + Fzvane_RA;
Mx_RA = nBlades * sum(sum(dMx_RA))/npsi  + Mx_RA_Duct + Mxvane_RA;
My_RA = nBlades * sum(sum(dMy_RA))/npsi  + My_RA_Duct + Myvane_RA;
Mz_RA = Setup.TorqueScaler * nBlades * sum(sum(dMz_RA))/npsi  + Mz_RA_Duct + Mzvane_RA;

%% Outputs

% forces and moments
F_hub = reshape([Fx_RA;Fy_RA;Fz_RA],[3,nRotor,1]);
Q_hub = reshape([Mx_RA;My_RA;Mz_RA],[3,nRotor,1]);

% compute shaft torque
Trq = Mz_RA;

% compute non-dimensional loads for Pitt Peters dynamic inflow
% model
% 1. CT (thrust coefficient)
% 2. Croll (rolling moment coefficient, inflow frame)
% 3. Cpitch (pitching moment coefficient, inflow frame)

% CHECK THIS AREA
Mx_IN = Mx_RA.*cos(PSIW) + My_RA.*sin(PSIW);
My_IN = -Mx_RA.*sin(PSIW) + My_RA.*cos(PSIW);

% Pitt-Peters inflow model coefficients
Coeff(1,:) = -reshape(Fz_RA./(rho.*DiscArea.*(N.*RotorRadius).^2),[1,nRotor]);  % thrust coefficient
Coeff(2,:) = reshape(Mx_IN./(rho.*DiscArea.*RotorRadius.*(N.*RotorRadius).^2),[1,nRotor]); % rolling moment coefficient
Coeff(3,:) = reshape(My_IN./(rho.*DiscArea.*RotorRadius.*(N.*RotorRadius).^2),[1,nRotor]); % pitching moment coefficient


% Form the radial wake on every BEMT call.
Wake_Radial.RotorRadius = RotorRadius;
Wake_Radial.Radius = mean(Setup.R,1);
Wake_Radial.Axial = mean(v_in,1);
% Reaction torque on rotor -> equal/opposite torque imparted to air.
dQ_air = -Setup.TorqueScaler*nBlades*mean(dMz_RA,1);
dr = mean(zeros(size(Setup.R)) + Setup.dR,1);
Va_disk = mean(U_P_ba,1);
% Disk-plane swirl: dQ_air = 4*pi*rho*r^2*Va_disk*dr*vtheta_disk.
denom = 4*pi*rho*Wake_Radial.Radius.^2.*Va_disk.*dr;
valid = Wake_Radial.Radius > 0 & Va_disk > 1e-6 & dr > 0 & ...
    isfinite(denom) & isfinite(dQ_air);
Wake_Radial.Tangential = zeros(size(dQ_air));
Wake_Radial.Tangential(valid) = dQ_air(valid)./denom(valid);
Wake_Radial.ValidSwirl = valid;


end
