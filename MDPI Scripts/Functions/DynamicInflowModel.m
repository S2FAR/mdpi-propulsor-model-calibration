function [F_hub,Q_hub,Xi_dot,Xi_ss,AddlOutputs,Wake_Radial] = DynamicInflowModel(X,Vehicle,FltCon,RPM,BladePitch,X_inflow,ip_deg,spin_dir,ph_hub,th_hub,r_props,type,WakeExternal)
% FILE INFORMATION - COAXIAL COUPLING:
%   Supply WakeExternal explicitly; use [] for isolated operation.
%   Otherwise supply a scalar struct with both fields (velocities in m/s):
%     .Axial      - external air velocity along +z_RA (down through disk).
%     .Tangential - signed external air velocity along +psi, independent of
%                   the receiving rotor's spin direction.
%   Each field may be scalar, [1 x nrad x nRotor], or [npsi x nrad x nRotor].
%   A plain Axial/Tangential struct is treated as already-mapped local flow.
%   Passing a prior DynamicInflowModel wake output directly instead invokes
%   automatic hover mapping, pairing source rotor i with receiving rotor i.
%   Wake_Radial is always calculated; callers may omit the output.
%   Fields are [1 x nrad x nRotor]: Radius [m],
%   Axial [m/s] (own induced flow), Tangential [m/s] (own disk-plane swirl),
%   and ValidSwirl (false at zero radius or axial through-flow <= 1e-6 m/s).
%   Outgoing wake metadata: RotorRadius [m], HubPosition_BF [nRotor x 3, m],
%   Axis_BF [nRotor x 3], and EdgeFraction (default 0.05).
%   Incoming contains the mapped velocities and hover mapping diagnostics.
%   Source positions are propeller disk centers. Positive downstream spacing
%   is projected along the shaft (z_bottom-z_top for vertical props in FRD).
%   Mapping is for stationary hover, centered parallel disks, and a one-way
%   upper-to-lower pair. No skew transport, mutual induction, convection lag,
%   self-swirl feedback, or added radial PP mode is included.
%   EdgeFraction is a half-width in r^2/Rwake^2; 0 gives a sharp boundary.
%   With a sharp edge, streamtube mass/angular momentum are conserved before
%   interpolation/quadrature errors. Edge smoothing is an approximation.
%   Downstream swirl is twice the source disk-plane swirl, then multiplied
%   by R/Rwake through contraction (conservation of r*vtheta).
%
%   The original five outputs, including numeric AddlOutputs, are unchanged.
%   Dependencies: BEMT_Model, PittPeters_InflowModel, and the original Setup.
%   External axial flow enters BEMT locally and Pitt-Peters as an area mean.
%
% DESCRIPTION: 
%   This function contains a high incidence angle propeller model for the
%   SEARCH aircraft. The data used to create the model were from the UIUC
%   propeller database for the Aero-Naut CAM carbon two-bladed 16x8 inch
%   propeller (Ref. [1-2]).
%
% INPUTS: 
%   X - vehicle state vector [12 x 1]
%   Vehicle - vehicle structure with all information
%   FltCon - flight conditions structure (atmospheric data)
%   ip_deg - propeller incidence angle (Ref. [3]) [deg]
%   spin_dir - propeller spin direction (CW = 1, CCW = -1)
%
% OUTPUTS:
%   F_hub - propeller thrust in the hub frame [3 x n]
%   Q_hub - propeller torque in the hub frame [3 x n]
%   Xi_dot - 7-state Pitt-Peters inflow model derivatives [7 x n]
%   Xi_ss - 7-state Pitt-Peters inflow model steady-state values [7 x n]
%   AddlOutputs - additional information requested for debugging [n x 1]   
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
%   11 NOV 2025 - Om_RA definition fixed, AMC
%   13 JUL 2026 - RotorRadius definition standardized, AMC
%   20 JUL 2026 - code cleanup, AMC
%   27 SEP 2026 - always retrieve and return radial wake from BEMT, AMC
%   27 SEP 2026 - map hover wake by disk spacing, contraction, and swirl, AMC
%   27 SEP 2026 - use explicit empty wake input; remove validation checks, AMC
%
% ***FOR INTERNAL S2FAR USE ONLY***
%
%% Initializations

% Empty input disables the imposed wake.
if isempty(WakeExternal)
    WakeExternal = struct('Axial',0,'Tangential',0);
end


% body-axis translational velocity components [m/s]
u = X(1);
v = X(2);
w = X(3);
% body-axis angular velocity components [rad/s]
p = X(4,1);
q = X(5,1);
r = X(6,1);

% capture the rotor parameters
nRotor = length(RPM);                      % determine quantity of rotors

% DISCRETIZATION SETTINGS
if type == 0 % lift prop
    Setup = Vehicle.Propulsion.Setup_LP;   % BEMT setup parameters
elseif type == 1 % main/cruise prop
    Setup = Vehicle.Propulsion.Setup_MP;
elseif type == 2 % main/cruise prop #2
    Setup = Vehicle.Propulsion.Setup_MP2;
else
    Setup = Vehicle.Propulsion.Setup;
end
R = Setup.RotorRadius;              % rotor radius [m]
npsi = Setup.npsi;                  % number of azumith angles considered (8)
nrad = Setup.nrad;                  % number of radial stations
PSI = Setup.PSI;                    % [azumith(0:45:315) x nradial x nrotors]
dXBlades_RA = Setup.dXBlades_RA;
dYBlades_RA = Setup.dYBlades_RA;
dZBlades_RA = Setup.dZBlades_RA;

% motor hub locations (n x 1)
x_props = r_props(:,1);
y_props = r_props(:,2);
z_props = r_props(:,3);

% Convert from RPM to rad/s and account for spin direction
N = (pi/30)*RPM.*spin_dir;
Nvec = reshape(N,[1,1,nRotor]);

% CAPTURE BLADE PITCH
if ~isempty(BladePitch)
    BETA = reshape(BladePitch*pi/180,[1,1,nRotor]);
else
    BETA = zeros(1,1,nRotor);
end

%% Inflow Model Axes

% compute velocities seen at the rotor hubs, resolved in body-fixed axes
uhub_bf = u  +  0.*x_props   -  r.*y_props   +  q.*z_props;
vhub_bf = v  +  r.*x_props   +  0.*y_props   -  p.*z_props;
whub_bf = w  -  q.*x_props   +  p.*y_props   +  0.*z_props;

% convert these velocities from body-fixed axes to rotor aligned axes
u_RA =               cosd(th_hub).*uhub_bf                                            - sind(th_hub).*whub_bf;
v_RA = sind(th_hub).*sind(ph_hub).*uhub_bf  + cosd(ph_hub).*vhub_bf     + cosd(th_hub).*sind(ph_hub).*whub_bf;
w_RA = sind(th_hub).*cosd(ph_hub).*uhub_bf  - sind(ph_hub).*vhub_bf     + cosd(th_hub).*cosd(ph_hub).*whub_bf;
Vhub_RA = [u_RA,v_RA,w_RA];
Vhub_RA = reshape(Vhub_RA',[3,1,Setup.nRotor]);

% convert vehicle angular velocity from body-fixed axes to rotor aligned axes
p_RA =               cosd(th_hub).*p                                   - sind(th_hub).*r;
q_RA = sind(th_hub).*sind(ph_hub).*p   + cosd(ph_hub).*q + cosd(th_hub).*sind(ph_hub).*r;
r_RA = sind(th_hub).*cosd(ph_hub).*p   - sind(ph_hub).*q + cosd(th_hub).*cosd(ph_hub).*r;
% Om_RA = [p_RA;q_RA;r_RA]; % <-- previous reshape operation (incorrect?)
Om_RA = [p_RA,q_RA,r_RA];
Om_RA = reshape(Om_RA',[3,1,Setup.nRotor]); %repmat(Om_RA1,[1,1,Setup.nRotor]); % <-- incorrect reshape

%% Transformation Between Reference Frames

% 1. Body Fixed (BF or bf)
% X - forward
% Y - right
% Z - down

% Rotate BF by RotorAxisTheta about 2-axis, then by RotorAxisPhi about
% 1-axis, yielding

% 2. Rotor aligned frame (RA)
% X - what results from two rotations as described above
% Y - what results from two rotations as described above
% Z - pointing downward along rotor shaft, i.e., away from rotor towards
% motor

% Rotate by azimuth angle PSI about 3-axis and by FLAPANGLE about 2-axis to
% yield (note: have not implemented FLAPANGLE yet)

% 3. Blade aligned frame (BA)
% X - radially outward along the blade
% Y - (roughly) chordwise (drag) direction
% Z - (roughly) opposite of normal (lift) direction

% 4. Inflow reference frame (for dynamic inflow model)
% Rotate RA frame about z by PSIW, the azimuthal angle of the relative wind
% X and Y - in rotor plane
% Z - coincident with Z axis of RA frame

% Matrix dimensions
% Rows: azimuthal positions
% Columns: radial positions
% Third dimension: one slice per rotor

% Rotor Aligned (RA) and Blade Aligned (BA) axis definitions
% x_RA = x_BA * cos(PSI) - y_BA * sin(PSI)
% y_RA = x_BA * sin(PSI) + y_BA * cos(PSI)
% z_RA = z_BA

% in blade radial directions (x)
% in blade tangential directions (y)
% note, account for the direction of rotation!
% if cw-rotating rotor, positive y-axis is in direction of blade tangential
% velocity. If ccw-rotating rotor, positive y-axis is opposite to direction
% of blade tangential velocity.

% Separate out the u,v,w components of velocity seen at the hub of each rotor
uhub_RA = Vhub_RA(1,:,:);
vhub_RA = Vhub_RA(2,:,:);
whub_RA = Vhub_RA(3,:,:);

% Separate out the p,q,r components of velocity seen at the hub of each rotor
phub_RA = Om_RA(1,:,:); %Om_RA(1,1,:);
qhub_RA = Om_RA(2,:,:); %Om_RA(2,1,:);
rhub_RA = Om_RA(3,:,:); %Om_RA(3,1,:);

% compute far upstream incidence and azimuth angles
% sign convention: ALPW positive when flow incident from above rotor

% normal to disk
Vinf_n = -whub_RA;
% tangential to disk
Vinf_t = sqrt(uhub_RA.^2+vhub_RA.^2);
% total velocity
%V0 = sqrt(uhub_RA.^2+vhub_RA.^2+whub_RA.^2);

%ALPW = atan2(Vinf_n,Vinf_t);
PSIW = atan2(vhub_RA,uhub_RA);

% sign convention for PSIW
% 0 - flow from straight ahead
% 90 deg - flow from right
% 180 deg - flow from behind
% 270 deg - flow from left

PSIW(isnan(PSIW)) = 0; % will only occur in perfect hover

% convert hub velocities and angular velocities to inflow reference frame
Vhub_IN = [...
    uhub_RA.*cos(PSIW) + vhub_RA.*sin(PSIW);
   -uhub_RA.*sin(PSIW) + vhub_RA.*cos(PSIW);
                                   whub_RA];
 
Om_IN = [...
    phub_RA.*cos(PSIW) + qhub_RA.*sin(PSIW);
   -phub_RA.*sin(PSIW) + qhub_RA.*cos(PSIW);
                                   rhub_RA];

% PSI calculated in inflow reference frame
PSIWtemp = reshape(PSIW,[1,1,nRotor]);
PSIWtemp = repmat(PSIWtemp,[npsi,nrad,1]);

PSI_prep = pi - PSI*pi/180;
PSI_prep(PSI_prep < 0) = 2*pi + PSI_prep(PSI_prep < 0);

PSI_IN = PSI_prep + PSIWtemp;

PSI_IN(PSI_IN >= 2*pi) = PSI_IN(PSI_IN >= 2*pi) - 2*pi;
PSI_IN(PSI_IN < 0) = PSI_IN(PSI_IN < 0) + 2*pi;

% Vinf_n = V0.*sin(ALPW);    % positive when flow enters disk from top
% Vinf_t = V0.*cos(ALPW);    % always positive, by defn.

% note: the following are now "relative wind" at hub location in
% rotor-aligned axes
u_RA_rel = -Vinf_t.*cos(PSIW);
v_RA_rel = -Vinf_t.*sin(PSIW);
w_RA_rel = +Vinf_n;

% incremental velocities due to vehicle rates due to offsets of blade
% elements from rotor hubs
p_RA = Om_RA(1,1,:);
q_RA = Om_RA(2,1,:);
r_RA = Om_RA(3,1,:);

du_loc_RA =                             - r_RA .* dYBlades_RA      + q_RA .* dZBlades_RA;
dv_loc_RA =  + r_RA .* dXBlades_RA                                 - p_RA .* dZBlades_RA;
dw_loc_RA =  - q_RA .* dXBlades_RA      + p_RA .* dYBlades_RA;

% Compute velocities seen by each of the blade elements (x,y,z) on each of the
% rotors accounting for the rigid body motion, resolved in RA frame
u_loc_RA = u_RA_rel - du_loc_RA;
v_loc_RA = v_RA_rel - dv_loc_RA;
w_loc_RA = w_RA_rel - dw_loc_RA;

% Conversions between rotor-aligned (RA) and blade-aligned (BA) frames
% Note: rotation of PSI about axis-3 rotates RA to BA
% Suppose V_RA = {x_RA, y_RA, z_RA} and V_BA = {x_BA, y_BA, z_BA}. Then,
% x_RA = x_BA * cos(PSI) - y_BA * sin(PSI)
% y_RA = x_BA * sin(PSI) + y_BA * cos(PSI)
% z_RA = z_BA
% and
% x_BA = x_RA * cos(PSI) + y_RA * sin(PSI)
% y_BA = -x_RA * sin(PSI) + y_RA * cos(PSI)
% z_BA = z_RA

% note: for convenience, PSI is in degrees!
% u_loc_BA = u_loc_RA .* cosd(PSI) + v_loc_RA .* sind(PSI);
v_loc_BA = -u_loc_RA .* sind(PSI) + v_loc_RA .* cosd(PSI);
w_loc_BA = w_loc_RA;

% sin and cos components of the flow
sin_PSI_IN = sin(PSI_IN);
cos_PSI_IN = cos(PSI_IN);

% Shaft +z direction in body FRD axes; r_props specifies disk centers.
Axis_BF = [sind(th_hub(:)).*cosd(ph_hub(:)), -sind(ph_hub(:)), ...
    cosd(th_hub(:)).*cosd(ph_hub(:))];
[WakeExternal,WakeIncoming] = MapHoverWake(WakeExternal,Setup,r_props,nRotor);

% Treat external axial wake as incident flow for Pitt-Peters, not as part
% of this rotor's own inflow states. BEMT adds the local wake separately.
vz_external = zeros(size(Setup.R)) + WakeExternal.Axial;
area_weights = Setup.R.*Setup.dR;
vz_mean = sum(sum(vz_external.*area_weights,1),2)./ ...
    sum(sum(area_weights,1),2);
Vhub_IN(3,1,:) = Vhub_IN(3,1,:) - vz_mean;
WakeIncoming.MeanAxial = vz_mean;

%% 7-State Pitt Peters Dynamic Inflow Model

% If inflow velocity is not provided (XInflow is empty), then find it iteratively
if isempty(X_inflow)
    [X_inflow,~,iter,Conv] = Inflow_Convergence_Func(Vhub_IN,Om_IN,FltCon,N,R,v_loc_BA,w_loc_BA,BETA,sin_PSI_IN,cos_PSI_IN,Nvec,Setup,nRotor,PSI,PSIW,WakeExternal);
    ConvOutputs = [Conv;iter];
else % if it is given, use it
    iter = 'NA';
    Conv = 'NA';
    ConvOutputs = [0;0];
end

% BEMT model for rotor loads
% [F_hub,Q_hub] = BEMT_Model(X_inflow,v_loc_BA,w_loc_BA,BETA,PSI_IN,PSIW,Nvec,FltCon,Setup,nRotor,PSI);
[F_hub,Q_hub,C,Wake_Radial] = BEMT_Model(X_inflow,v_loc_BA,w_loc_BA,BETA,sin_PSI_IN,cos_PSI_IN,Nvec,FltCon,Setup,nRotor,PSI,PSIW,WakeExternal);

% call the pitt peters inflow model
[Xi_dot,Xi_ss,~] = PittPeters_InflowModel(X_inflow,Vhub_IN,Om_IN,C,N,R);

% Carry source geometry with the outgoing disk-plane wake for the next call.
Wake_Radial.HubPosition_BF = r_props;
Wake_Radial.Axis_BF = Axis_BF;
Wake_Radial.EdgeFraction = 0.05;
Wake_Radial.Incoming = WakeIncoming;

% form additional outputs
AddlOutputs = [ConvOutputs;X_inflow(:,1)];

end

%% Inflow_Convergence_Func - FUNCTION TO CONVERGE INFLOW OVER THE ROTORS
function [Xinflow,dx_infl,iter,conv] = Inflow_Convergence_Func(Vhub_RA,Om_RA,FltCon,N,radius,v_loc_BA,w_loc_BA,BETA,sin_PSI_IN,cos_PSI_IN,Nvec,Setup,nRotor,PSI,PSIW,WakeExternal)

% number of rotors
nRotorLocal = length(N);
        
Xinflow = zeros(7,nRotorLocal);        
Xinflow(1,:) = sqrt((0.1/2.205/4*9.81)/(2*1.225*pi*radius^2)); % initial guess, 10 works for 30 kts conv

imax = 1000;
iter = 1;
conv = 0;

dx_tol = 0.5;
dv_tol = 0.001;

% manual convergence
while (conv == 0 && iter < imax)

    % compute the forces and moments of the propellers in their respective frames
    [F_hub,Q_hub,Coeff] = BEMT_Model(Xinflow,v_loc_BA,w_loc_BA,BETA,sin_PSI_IN,cos_PSI_IN,Nvec,FltCon,Setup,nRotor,PSI,PSIW,WakeExternal);

    [Xr_dot,Xr_ss,~] = PittPeters_InflowModel(Xinflow,Vhub_RA,Om_RA,Coeff,N,radius);
    x_infl_old = Xinflow;
    x_infl_new = Xr_ss;
    
    % METHOD 1: Keep updating the inflow variables based on difference
    % between two successive iterations with a relaxation factor
    % dx_infl = x_infl_new - x_infl_old;
    % dv_infl = dx_infl(1:3,:);
    % Xinflow = x_infl_old + 0.4*(x_infl_new - x_infl_old);
    % s = abs(dv_infl)<dv_tol;       % Criterion 1, use either 1 or 2
    % % s = abs(Xr_dot(1:3))<dv_tol;   % Criterion 2, use either 1 or 2
    % conv = all(s,[1,2]);      
    
    % METHOD 2: Update the inflow quantities by an amount proportional
    % to their time derivatives multiplied with a relaxation factor
    
    Xinflow = x_infl_old + 0.0025*Xr_dot; % 0.007 - 30 kts conv
    dx_infl = Xinflow - x_infl_old;
    dv_infl = dx_infl(1:3,:);
    s = abs(Xr_dot(1:3,:))<dv_tol;
    conv = all(s,[1,2]);      
    
    iter = iter+1;
end

if conv ~= 1
    stopper = 1;
    Xinflow(isnan(Xinflow)) = 0;
end
    
end


%% MapHoverWake - LOCAL HOVER WAKE TRANSPORT BETWEEN ALIGNED DISKS
function [WakeLocal,Info] = MapHoverWake(WakeSource,Setup,r_props,nRotor)
% Axial development/contraction: Johnson, NDARC Theory, NASA/TP-2015-218751,
% Appendix 1 (2016), Sec. 12-8, pp. 130-131:
% https://ntrs.nasa.gov/api/citations/20160012474/downloads/20160012474.pdf
% g = 1+h/sqrt(R^2+h^2); c = Rwake/R = 1/sqrt(g).
% Map each receiving radius r to source radius r/c. For a sharp wake edge:
% vz_wake = g*vi_disk; vtheta_wake = (2/c)*vtheta_disk(r/c).
% The factor 2 converts the disk-plane half-jump estimate to shed swirl;
% 1/c conserves specific angular momentum through contraction. It is not
% a spacing-tuned swirl gain. This assumes zero upstream source swirl.
% See angular momentum / blade velocity conventions in BladeAD BEM theory:
% https://bladead.readthedocs.io/en/latest/src/background/bem.html
% A centered sine taper in r^2 preserves a uniform wake's volume flux when
% integrated over the complete wake. Finite taper alters swirl torque flux.

Info.Separation_m = NaN(1,1,nRotor);
Info.WakeRadius_m = NaN(1,1,nRotor);
Info.AxialGain = ones(1,1,nRotor);
Info.EdgeWeight = ones(size(Setup.R));

% Legacy/manual local-flow input: no source geometry, no propagation.
if ~isfield(WakeSource,'HubPosition_BF')
    WakeLocal = WakeSource;
    Info.Axial = zeros(size(Setup.R)) + WakeLocal.Axial;
    Info.Tangential = zeros(size(Setup.R)) + WakeLocal.Tangential;
    return
end

edge = 0.05;
if isfield(WakeSource,'EdgeFraction')
    edge = WakeSource.EdgeFraction;
end

WakeLocal.Axial = zeros(size(Setup.R));
WakeLocal.Tangential = zeros(size(Setup.R));
Rs = WakeSource.RotorRadius;
for k = 1:nRotor
    delta = r_props(k,:) - WakeSource.HubPosition_BF(k,:);
    axis_top = WakeSource.Axis_BF(k,:);
    separation = dot(delta,axis_top);
    g = 1 + separation/hypot(Rs,separation);
    c = 1/sqrt(g);
    Rwake = c*Rs;
    rr = Setup.R(:,:,k);
    rquery = min(rr/c,Rs);

    rs = WakeSource.Radius(1,:,k);
    vz = WakeSource.Axial(1,:,k);
    vt = WakeSource.Tangential(1,:,k);
    rs(end) = min(rs(end),Rs);
    % Extend the mean axial mode across the unsampled hub/tip intervals.
    % Swirl goes to zero at the axis; hold the outermost value to the disk edge.
    if rs(1) > 0
        rs = [0,rs]; vz = [vz(1),vz]; vt = [0,vt];
    end
    if rs(end) < Rs
        rs = [rs,Rs]; vz = [vz,vz(end)]; vt = [vt,vt(end)];
    end

    if edge == 0
        weight = double(rr <= Rwake);
    else
        eta = (rr.^2/Rwake^2-1)/edge;
        eta = max(-1,min(1,eta));
        weight = 0.5*(1-sin(pi*eta/2));
    end
    WakeLocal.Axial(:,:,k) = g*interp1(rs,vz,rquery,'linear').*weight;
    WakeLocal.Tangential(:,:,k) = (2/c)*interp1(rs,vt,rquery,'linear').*weight;
    Info.Separation_m(1,1,k) = separation;
    Info.WakeRadius_m(1,1,k) = Rwake;
    Info.AxialGain(1,1,k) = g;
    Info.EdgeWeight(:,:,k) = weight;
end
Info.Axial = WakeLocal.Axial;
Info.Tangential = WakeLocal.Tangential;
end
