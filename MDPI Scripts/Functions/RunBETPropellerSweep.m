function BETGrid = RunBETPropellerSweep(Config)
% RunBETPropellerSweep - Evaluate the VISTA BET model over an RPM/velocity grid
%
% REFERENCES:
%   [1] Standalone_Propulsor_Model.m, S2FAR blade-element propulsor model.
%   [2] CalcDensity_dISA.m, S2FAR density-altitude calculation script.
%
% DESCRIPTION:
%   Loads a VISTA propeller Setup structure, creates the required vehicle and
%   atmospheric inputs, and evaluates Standalone_Propulsor_Model at every
%   requested velocity and RPM condition. The six force and torque arrays,
%   operating-condition vectors, and required propeller metadata are returned
%   in one structure for direct use by CreateBETRSE.
%
% CALL:
%   BETGrid = RunBETPropellerSweep(Config);
%
% INPUTS:
%   Config - scalar configuration structure containing:
%       SetupFile - Setup MAT-file name or path
%       PropID    - propeller identifier used for saved RSE files
%       Flight    - structure with AOA_deg, Altitude_m, and Temperature_F
%       Propulsor - structure with Position_m, SpinDirection,
%                   HubCant_deg, HubRotation_deg, IncidenceOffset_deg,
%                   and MomentScaler
%       Sweep     - structure with Velocity_ms and RPM vectors
%
% OUTPUTS:
%   BETGrid - structure containing PropID, V_ms, RPM, Fx_N, Fy_N, Fz_N,
%       Qx_Nm, Qy_Nm, Qz_Nm, rho_kgm3, PropDiameter_m,
%       DensityAltitude_m, FlightCondition, and the resolved Config.
%
% WRITTEN BY:
%   Anthony M. Comer
%   Oklahoma State University
%   Simulation to Flight Applied Research Laboratory (S2FAR)
%   anthony.comer@okstate.edu
%
% HISTORY:
%   02 SEP 2026 - Initial version for minimalist RSE interface, AMC
%   28 SEP 2026 - Pass empty external wake for isolated BET sweeps, AMC
%
% ***FOR INTERNAL S2FAR USE ONLY***
%
%% Validate and resolve the user configuration
narginchk(1,1)

if ~isstruct(Config) || ~isscalar(Config)
    error('RunBETPropellerSweep:InvalidConfig',...
        'Config must be a scalar structure.');
end

SetupFile = char(string(getRequiredField(Config,'SetupFile')));
PropID = char(string(getRequiredField(Config,'PropID')));
Flight = getRequiredStructure(Config,'Flight');
Propulsor = getRequiredStructure(Config,'Propulsor');
Sweep = getRequiredStructure(Config,'Sweep');

if isempty(SetupFile) || size(SetupFile,1) ~= 1
    error('RunBETPropellerSweep:InvalidSetupFile',...
        'Config.SetupFile must be a nonempty character vector or scalar string.');
end
if ~isfile(SetupFile)
    error('RunBETPropellerSweep:SetupFileNotFound',...
        'The Setup file was not found: %s',SetupFile);
end
if isempty(PropID) || size(PropID,1) ~= 1
    error('RunBETPropellerSweep:InvalidPropID',...
        'Config.PropID must be a nonempty character vector or scalar string.');
end

AOA_deg = getOptionalField(Flight,'AOA_deg',0);
Altitude_m = getOptionalField(Flight,'Altitude_m',0);
Temperature_F = getOptionalField(Flight,'Temperature_F',59);

Position_m = getOptionalField(Propulsor,'Position_m',[0,0,0]);
SpinDirection = getOptionalField(Propulsor,'SpinDirection',1);
HubCant_deg = getOptionalField(Propulsor,'HubCant_deg',0);
HubRotation_deg = getOptionalField(Propulsor,'HubRotation_deg',0);
IncidenceOffset_deg = getOptionalField(...
    Propulsor,'IncidenceOffset_deg',90);
MomentScaler = getOptionalField(Propulsor,'MomentScaler',2);

V_ms = getRequiredField(Sweep,'Velocity_ms');
RPM = getRequiredField(Sweep,'RPM');

validateattributes(AOA_deg,{'numeric'},...
    {'scalar','real','finite'},mfilename,'Config.Flight.AOA_deg');
validateattributes(Altitude_m,{'numeric'},...
    {'scalar','real','finite'},mfilename,'Config.Flight.Altitude_m');
validateattributes(Temperature_F,{'numeric'},...
    {'scalar','real','finite'},mfilename,'Config.Flight.Temperature_F');
validateattributes(Position_m,{'numeric'},...
    {'vector','numel',3,'real','finite'},...
    mfilename,'Config.Propulsor.Position_m');
validateSignOption(SpinDirection,'Config.Propulsor.SpinDirection');
validateattributes(HubCant_deg,{'numeric'},...
    {'scalar','real','finite'},mfilename,'Config.Propulsor.HubCant_deg');
validateattributes(HubRotation_deg,{'numeric'},...
    {'scalar','real','finite'},mfilename,...
    'Config.Propulsor.HubRotation_deg');
validateattributes(IncidenceOffset_deg,{'numeric'},...
    {'scalar','real','finite'},mfilename,...
    'Config.Propulsor.IncidenceOffset_deg');
validateattributes(MomentScaler,{'numeric'},...
    {'scalar','real','finite'},mfilename,...
    'Config.Propulsor.MomentScaler');
validateattributes(V_ms,{'numeric'},...
    {'vector','real','finite','nonempty'},...
    mfilename,'Config.Sweep.Velocity_ms');
validateattributes(RPM,{'numeric'},...
    {'vector','real','finite','nonempty','nonnegative'},...
    mfilename,'Config.Sweep.RPM');

V_ms = V_ms(:);
RPM = RPM(:);
Position_m = reshape(Position_m,1,3);

% Retain all applied defaults in the returned configuration.
Config.SetupFile = SetupFile;
Config.PropID = PropID;
Config.Flight.AOA_deg = AOA_deg;
Config.Flight.Altitude_m = Altitude_m;
Config.Flight.Temperature_F = Temperature_F;
Config.Propulsor.Position_m = Position_m;
Config.Propulsor.SpinDirection = SpinDirection;
Config.Propulsor.HubCant_deg = HubCant_deg;
Config.Propulsor.HubRotation_deg = HubRotation_deg;
Config.Propulsor.IncidenceOffset_deg = IncidenceOffset_deg;
Config.Propulsor.MomentScaler = MomentScaler;
Config.Sweep.Velocity_ms = V_ms;
Config.Sweep.RPM = RPM;

%% Load the propeller model and create VISTA inputs
setupData = load(SetupFile,'Setup');
if ~isfield(setupData,'Setup')
    error('RunBETPropellerSweep:MissingSetupVariable',...
        '%s must contain a variable named Setup.',SetupFile);
end
Setup = setupData.Setup;

if ~isfield(Setup,'RotorRadius')
    error('RunBETPropellerSweep:MissingRotorRadius',...
        'The loaded Setup structure must contain Setup.RotorRadius.');
end
validateattributes(Setup.RotorRadius,{'numeric'},...
    {'scalar','real','finite','positive'},mfilename,'Setup.RotorRadius');

Vehicle.Propulsion.Setup = Setup;
Vehicle.Propulsion.Setup.MomentScaler = MomentScaler;
Vehicle.Propulsion.spin_dir = SpinDirection;
Vehicle.Propulsion.ph_hub = HubCant_deg;
Vehicle.Propulsion.x_loc = Position_m(1);
Vehicle.Propulsion.y_loc = Position_m(2);
Vehicle.Propulsion.z_loc = Position_m(3);

% CalcDensity_dISA uses h [m] and F [deg F] in the current function
% workspace and returns density_alt_m.
h = Altitude_m;
F = Temperature_F;
CalcDensity_dISA
h = density_alt_m;

[~,FltCon.SpeedOfSound,~,FltCon.rho,~,FltCon.DynVisc] = atmosisa(h);
PropDiameter_m = 2*Setup.RotorRadius;
ip_deg = IncidenceOffset_deg + AOA_deg;

%% Evaluate the BET model over the requested operating envelope
nVelocity = numel(V_ms);
nRPM = numel(RPM);

Fx_N = nan(nVelocity,nRPM);
Fy_N = nan(nVelocity,nRPM);
Fz_N = nan(nVelocity,nRPM);
Qx_Nm = nan(nVelocity,nRPM);
Qy_Nm = nan(nVelocity,nRPM);
Qz_Nm = nan(nVelocity,nRPM);

for velocityIndex = 1:nVelocity
    velocity = V_ms(velocityIndex);
    u = velocity*cosd(AOA_deg);
    w = velocity*sind(AOA_deg);

    % Body state: [u v w p q r phi theta psi x y z].
    X = [u;0;w;0;0;0;0;0;0;0;0;-h];

    for rpmIndex = 1:nRPM
        currentRPM = RPM(rpmIndex);

        % Preserve the existing VISTA sign mapping at the model interface.
        % Empty external wake selects isolated propeller operation.
        [Fp_bf,Qp_bf,~,~,~,~] = Standalone_Propulsor_Model(...
            X,Vehicle,FltCon,currentRPM,ip_deg,HubCant_deg,HubRotation_deg,-SpinDirection,Position_m(1),Position_m(2),Position_m(3),[]);

        if numel(Fp_bf) < 3 || numel(Qp_bf) < 3
            error('RunBETPropellerSweep:InvalidModelOutput','Standalone_Propulsor_Model must return at least three force and three torque components.');
        end

        Fx_N(velocityIndex,rpmIndex) = Fp_bf(1);
        Fy_N(velocityIndex,rpmIndex) = Fp_bf(2);
        Fz_N(velocityIndex,rpmIndex) = Fp_bf(3);
        Qx_Nm(velocityIndex,rpmIndex) = Qp_bf(1);
        Qy_Nm(velocityIndex,rpmIndex) = Qp_bf(2);
        Qz_Nm(velocityIndex,rpmIndex) = Qp_bf(3);
    end
end

%% Package the operating grid and metadata
BETGrid = struct();
BETGrid.PropID = PropID;
BETGrid.V_ms = V_ms;
BETGrid.RPM = RPM;
BETGrid.Fx_N = Fx_N;
BETGrid.Fy_N = Fy_N;
BETGrid.Fz_N = Fz_N;
BETGrid.Qx_Nm = Qx_Nm;
BETGrid.Qy_Nm = Qy_Nm;
BETGrid.Qz_Nm = Qz_Nm;
BETGrid.rho_kgm3 = FltCon.rho;
BETGrid.PropDiameter_m = PropDiameter_m;
BETGrid.DensityAltitude_m = h;
BETGrid.FlightCondition = FltCon;
BETGrid.Config = Config;

end

%% Local functions
function value = getRequiredField(parentStructure,fieldName)
% getRequiredField - Read one required structure field

if ~isfield(parentStructure,fieldName) || ...
        isempty(parentStructure.(fieldName))
    error('RunBETPropellerSweep:MissingConfigField',...
        'The required configuration field %s was not supplied.',fieldName);
end
value = parentStructure.(fieldName);

end

function value = getOptionalField(parentStructure,fieldName,defaultValue)
% getOptionalField - Read one optional structure field or apply a default

if isfield(parentStructure,fieldName) && ...
        ~isempty(parentStructure.(fieldName))
    value = parentStructure.(fieldName);
else
    value = defaultValue;
end

end

function value = getRequiredStructure(parentStructure,fieldName)
% getRequiredStructure - Read and validate one required substructure

value = getRequiredField(parentStructure,fieldName);
if ~isstruct(value) || ~isscalar(value)
    error('RunBETPropellerSweep:InvalidConfigStructure',...
        'Config.%s must be a scalar structure.',fieldName);
end

end

function validateSignOption(value,fieldName)
% validateSignOption - Require a finite scalar sign equal to -1 or +1

if ~isnumeric(value) || ~isscalar(value) || ...
        ~isfinite(value) || ~ismember(value,[-1,1])
    error('RunBETPropellerSweep:InvalidSignOption',...
        '%s must equal -1 or +1.',fieldName);
end

end
