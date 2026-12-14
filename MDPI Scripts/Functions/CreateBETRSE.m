function RSEOutput = CreateBETRSE(BETGrid,RSEConfig)
% CreateBETRSE - Create response-surface equations from gridded BET data
%
% REFERENCES:
%   [1] CreateRSE.m, S2FAR propeller response-surface fitting script.
%
% DESCRIPTION:
%   Reshapes the gridded blade-element-theory data contained in BETGrid into
%   column data and fits third-degree response surfaces as functions of RPM
%   and axial velocity. The function compares fitted values with the source
%   data, collects the polynomial coefficients, creates seven standard
%   nondimensional propeller-coefficient models, creates an inverse RPM
%   model based on axial thrust and velocity, and saves the results.
%
% CALL:
%   RSEOutput = CreateBETRSE(BETGrid,RSEConfig);
%
% INPUTS:
%   BETGrid - scalar structure returned by RunBETPropellerSweep containing:
%       PropID, V_ms, RPM, Fx_N, Fy_N, Fz_N, Qx_Nm, Qy_Nm, Qz_Nm,
%       rho_kgm3, and PropDiameter_m.
%   RSEConfig - scalar configuration structure with required fields:
%       AxialForceVariable, AxialTorqueVariable, AxialForceSign,
%       RotationSign, and PowerTorqueSign.
%     Optional fields:
%       FitRPMRange, FitVelocityRange, FitType,
%       RatioToleranceFraction, PlotFlag, SaveFiles, and OutputDirectory.
%
% OUTPUTS:
%   RSEOutput - structure containing BETData, FitComp, FitSummary,
%       CoefficientTable, ModelDefinitionTable, RSE, Metadata, Config, and
%       OutputFiles. Only this structure is returned to the caller workspace.
%
% WRITTEN BY:
%   Anthony M. Comer
%   Oklahoma State University
%   Simulation to Flight Applied Research Laboratory (S2FAR)
%   anthony.comer@okstate.edu
%
% HISTORY:
%   02 SEP 2026 - Initial version, AMC
%   02 SEP 2026 - Added optional BET/RSE comparison plotting, AMC
%   02 SEP 2026 - Added grouped plots, shared scaling, and new colors, AMC
%   02 SEP 2026 - Added nondimensional coefficient RSEs and Excel package, AMC
%   02 SEP 2026 - Converted script to function with structured I/O, AMC
%   02 SEP 2026 - Added direct BETGrid structure input for V2 interface, AMC
%
% ***FOR INTERNAL S2FAR USE ONLY***
%
%% Parse configuration and function options
narginchk(2,2)

if ~isstruct(BETGrid) || ~isscalar(BETGrid)
    error('CreateBETRSE:InvalidBETGrid',...
        'BETGrid must be a scalar structure.');
end

if ~isstruct(RSEConfig) || ~isscalar(RSEConfig)
    error('CreateBETRSE:InvalidConfig',...
        'RSEConfig must be a scalar structure.');
end

% Propeller metadata and gridded responses are supplied together so the
% caller does not need to manage ten separate workspace variables.
PropID = getRequiredBETGridValue(BETGrid,'PropID');
V_ms = getRequiredBETGridValue(BETGrid,'V_ms');
RPM = getRequiredBETGridValue(BETGrid,'RPM');
Fx = getRequiredBETGridValue(BETGrid,'Fx_N');
Fy = getRequiredBETGridValue(BETGrid,'Fy_N');
Fz = getRequiredBETGridValue(BETGrid,'Fz_N');
Qx = getRequiredBETGridValue(BETGrid,'Qx_Nm');
Qy = getRequiredBETGridValue(BETGrid,'Qy_Nm');
Qz = getRequiredBETGridValue(BETGrid,'Qz_Nm');
rho_kgm3 = getRequiredBETGridValue(BETGrid,'rho_kgm3');
PropDiameter_m = getRequiredBETGridValue(BETGrid,'PropDiameter_m');

V_ms = V_ms(:);
RPM = RPM(:);

AxialForceVariable = getRequiredConfigValue(...
    RSEConfig,'AxialForceVariable');
AxialTorqueVariable = getRequiredConfigValue(...
    RSEConfig,'AxialTorqueVariable');
AxialForceSign = getRequiredConfigValue(RSEConfig,'AxialForceSign');
RotationSign = getRequiredConfigValue(RSEConfig,'RotationSign');
PowerTorqueSign = getRequiredConfigValue(RSEConfig,'PowerTorqueSign');

FitRPMRange = getOptionalConfigValue(RSEConfig,'FitRPMRange',...
    [min(RPM),max(RPM)]);
FitVelocityRange = getOptionalConfigValue(RSEConfig,'FitVelocityRange',...
    [min(V_ms),max(V_ms)]);
FitType = char(string(getOptionalConfigValue(...
    RSEConfig,'FitType','poly33')));
RatioToleranceFraction = getOptionalConfigValue(...
    RSEConfig,'RatioToleranceFraction',1e-4);
PlotFlag = getOptionalConfigValue(RSEConfig,'PlotFlag',0);
SaveFilesValue = getOptionalConfigValue(RSEConfig,'SaveFiles',true);
OutputDirectory = char(string(getOptionalConfigValue(...
    RSEConfig,'OutputDirectory',pwd)));

PropID = char(string(PropID));
AxialForceVariable = char(string(AxialForceVariable));
AxialTorqueVariable = char(string(AxialTorqueVariable));

if isempty(PropID) || size(PropID,1) ~= 1
    error('CreateBETRSE:InvalidPropID',...
        'BETGrid.PropID must be a nonempty character vector or scalar string.');
end
if isempty(OutputDirectory) || size(OutputDirectory,1) ~= 1
    error('CreateBETRSE:InvalidOutputDirectory',...
        ['RSEConfig.OutputDirectory must be a nonempty character vector ',...
        'or scalar string.']);
end

validateattributes(FitRPMRange,{'numeric'},...
    {'vector','numel',2,'finite','real'},mfilename,'FitRPMRange');
validateattributes(FitVelocityRange,{'numeric'},...
    {'vector','numel',2,'finite','real'},mfilename,'FitVelocityRange');
if FitRPMRange(1) > FitRPMRange(2)
    error('CreateBETRSE:InvalidFitRPMRange',...
        'FitRPMRange must be ordered [minimum maximum].');
end
if FitVelocityRange(1) > FitVelocityRange(2)
    error('CreateBETRSE:InvalidFitVelocityRange',...
        'FitVelocityRange must be ordered [minimum maximum].');
end
if ~strcmp(FitType,'poly33')
    error('CreateBETRSE:UnsupportedFitType',...
        'This version of CreateBETRSE supports FitType = ''poly33''.');
end

validateSignOption(AxialForceSign,'AxialForceSign');
validateSignOption(RotationSign,'RotationSign');
validateSignOption(PowerTorqueSign,'PowerTorqueSign');
validateattributes(RatioToleranceFraction,{'numeric'},...
    {'scalar','finite','real','nonnegative'},...
    mfilename,'RatioToleranceFraction');
if ~isscalar(SaveFilesValue) || ...
        ~(islogical(SaveFilesValue) || ...
        (isnumeric(SaveFilesValue) && isfinite(SaveFilesValue) && ...
        ismember(SaveFilesValue,[0,1])))
    error('CreateBETRSE:InvalidSaveFiles',...
        'RSEConfig.SaveFiles must be a scalar logical value.');
end
SaveFiles = logical(SaveFilesValue);

if ~isnumeric(PlotFlag) || ~isscalar(PlotFlag) || ...
        ~isfinite(PlotFlag) || ~ismember(PlotFlag,[0,1,2])
    error('CreateBETRSE:InvalidPlotFlag',...
        'PlotFlag must be 0 (none), 1 (separate), or 2 (grouped).');
end

if SaveFiles && ~isfolder(OutputDirectory)
    mkdir(OutputDirectory)
end

% Store resolved defaults so the returned configuration is reproducible.
RSEConfig.PropID = PropID;
RSEConfig.rho_kgm3 = rho_kgm3;
RSEConfig.PropDiameter_m = PropDiameter_m;
RSEConfig.AxialForceVariable = AxialForceVariable;
RSEConfig.AxialTorqueVariable = AxialTorqueVariable;
RSEConfig.AxialForceSign = AxialForceSign;
RSEConfig.RotationSign = RotationSign;
RSEConfig.PowerTorqueSign = PowerTorqueSign;
RSEConfig.FitRPMRange = FitRPMRange;
RSEConfig.FitVelocityRange = FitVelocityRange;
RSEConfig.FitType = FitType;
RSEConfig.RatioToleranceFraction = RatioToleranceFraction;
RSEConfig.PlotFlag = PlotFlag;
RSEConfig.SaveFiles = SaveFiles;
RSEConfig.OutputDirectory = OutputDirectory;

%% Model metadata to distribute with the coefficients
Metadata = struct();
Metadata.CoordinateFrame = ...
    'Aircraft body axes: +x forward, +y right, +z down';
Metadata.ForceDefinition = ...
    'Force applied by the propulsor to the aircraft';
Metadata.TorqueDefinition = ...
    'Reaction torque applied by the propulsor to the aircraft';
Metadata.PositiveTorque = ...
    'Right-hand rule about each positive body axis';
Metadata.ForceUnits = 'N';
Metadata.TorqueUnits = 'N-m';
Metadata.VelocityUnits = 'm/s';
Metadata.RotationalSpeedUnits = 'rpm';
Metadata.PropDiameter_m = PropDiameter_m;
Metadata.PropellerCoefficientDefinitions = struct(...
    'Force','C_F = F/(rho*n^2*D^4)',...
    'Torque','C_Q = Q/(rho*n^2*D^5)',...
    'Power','C_P = P/(rho*n^3*D^5)',...
    'RotationRate','n = abs(RPM)/60 [rev/s]');
Metadata.RotationSign = RotationSign;
Metadata.AxialForceVariable = AxialForceVariable;
Metadata.AxialTorqueVariable = AxialTorqueVariable;
Metadata.AxialForceSign = AxialForceSign;
Metadata.PowerTorqueSign = PowerTorqueSign;
Metadata.FitRPMRange = FitRPMRange;
Metadata.FitVelocityRange = FitVelocityRange;
Metadata.ForwardModelPredictors = {'RPM','V_ms'};
Metadata.InverseModelPredictors = {'Thrust_N','V_ms'};
Metadata.Poly33Equation = ['Y = p00 + p10*x + p01*y + p20*x^2 + ',...
    'p11*x*y + p02*y^2 + p30*x^3 + p21*x^2*y + ',...
    'p12*x*y^2 + p03*y^3'];

%% Validate and reshape the gridded data
expectedSize = [numel(V_ms),numel(RPM)];
responseGrids = {Fx,Fy,Fz,Qx,Qy,Qz};
responseGridNames = {'Fx','Fy','Fz','Qx','Qy','Qz'};

if ~isscalar(PropDiameter_m) || ~isfinite(PropDiameter_m) || ...
        PropDiameter_m <= 0
    error('CreateBETRSE:InvalidPropDiameter',...
        'PropDiameter_m must be a finite positive scalar in meters.');
end

if isscalar(rho_kgm3)
    if ~isfinite(rho_kgm3) || rho_kgm3 <= 0
        error('CreateBETRSE:InvalidAirDensity',...
            'rho_kgm3 must contain finite positive values.');
    end
    rhoGrid = repmat(rho_kgm3,expectedSize);
elseif isequal(size(rho_kgm3),expectedSize)
    rhoGrid = rho_kgm3;
    if any(~isfinite(rhoGrid(:)) | rhoGrid(:) <= 0)
        error('CreateBETRSE:InvalidAirDensity',...
            'rho_kgm3 must contain finite positive values.');
    end
else
    error('CreateBETRSE:AirDensitySizeMismatch',...
        'rho_kgm3 must be scalar or %d-by-%d.',...
        expectedSize(1),expectedSize(2));
end
Metadata.AirDensity_kgm3 = rho_kgm3;

for idx = 1:numel(responseGrids)
    if ~isequal(size(responseGrids{idx}),expectedSize)
        error('CreateBETRSE:GridSizeMismatch',...
            '%s must be %d-by-%d.',responseGridNames{idx},...
            expectedSize(1),expectedSize(2));
    end
end

[V_grid,RPM_grid] = ndgrid(V_ms,RPM);

BETData = table();
BETData.RPM = RPM_grid(:);
BETData.V_ms = V_grid(:);
BETData.Fx_N = Fx(:);
BETData.Fy_N = Fy(:);
BETData.Fz_N = Fz(:);
BETData.Qx_Nm = Qx(:);
BETData.Qy_Nm = Qy(:);
BETData.Qz_Nm = Qz(:);
BETData.rho_kgm3 = rhoGrid(:);

validForceVariables = {'Fx_N','Fy_N','Fz_N'};
validTorqueVariables = {'Qx_Nm','Qy_Nm','Qz_Nm'};
if ~any(strcmp(AxialForceVariable,validForceVariables))
    error('CreateBETRSE:InvalidAxialForceVariable',...
        'AxialForceVariable must be Fx_N, Fy_N, or Fz_N.');
end
if ~any(strcmp(AxialTorqueVariable,validTorqueVariables))
    error('CreateBETRSE:InvalidAxialTorqueVariable',...
        'AxialTorqueVariable must be Qx_Nm, Qy_Nm, or Qz_Nm.');
end

% Positive thrust and shaft power used by the inverse and power models.
BETData.Thrust_N = AxialForceSign .* BETData.(AxialForceVariable);
BETData.Omega_radps = RotationSign .* BETData.RPM .* (2*pi/60);
BETData.Power_W = PowerTorqueSign .* ...
    BETData.(AxialTorqueVariable) .* BETData.Omega_radps;

% Standard propeller coefficients. RPM is a nonnegative magnitude in these
% normalizations; RotationSign is already carried by Omega_radps and Power_W.
BETData.n_revps = abs(BETData.RPM) ./ 60;
forceCoefficientDenominator = BETData.rho_kgm3 .* ...
    BETData.n_revps.^2 .* PropDiameter_m.^4;
torqueCoefficientDenominator = BETData.rho_kgm3 .* ...
    BETData.n_revps.^2 .* PropDiameter_m.^5;
powerCoefficientDenominator = BETData.rho_kgm3 .* ...
    BETData.n_revps.^3 .* PropDiameter_m.^5;

validCoefficientCase = BETData.n_revps > 0;
BETData.CFx = nan(height(BETData),1);
BETData.CFy = nan(height(BETData),1);
BETData.CFz = nan(height(BETData),1);
BETData.CQx = nan(height(BETData),1);
BETData.CQy = nan(height(BETData),1);
BETData.CQz = nan(height(BETData),1);
BETData.CP = nan(height(BETData),1);

BETData.CFx(validCoefficientCase) = BETData.Fx_N(validCoefficientCase) ./ ...
    forceCoefficientDenominator(validCoefficientCase);
BETData.CFy(validCoefficientCase) = BETData.Fy_N(validCoefficientCase) ./ ...
    forceCoefficientDenominator(validCoefficientCase);
BETData.CFz(validCoefficientCase) = BETData.Fz_N(validCoefficientCase) ./ ...
    forceCoefficientDenominator(validCoefficientCase);
BETData.CQx(validCoefficientCase) = BETData.Qx_Nm(validCoefficientCase) ./ ...
    torqueCoefficientDenominator(validCoefficientCase);
BETData.CQy(validCoefficientCase) = BETData.Qy_Nm(validCoefficientCase) ./ ...
    torqueCoefficientDenominator(validCoefficientCase);
BETData.CQz(validCoefficientCase) = BETData.Qz_Nm(validCoefficientCase) ./ ...
    torqueCoefficientDenominator(validCoefficientCase);
BETData.CP(validCoefficientCase) = BETData.Power_W(validCoefficientCase) ./ ...
    powerCoefficientDenominator(validCoefficientCase);

%% Select the requested fitting range
FitCases = BETData.RPM >= FitRPMRange(1) & ...
    BETData.RPM <= FitRPMRange(2) & ...
    BETData.V_ms >= FitVelocityRange(1) & ...
    BETData.V_ms <= FitVelocityRange(2);

dimensionalResponseNames = ...
    {'Fx_N','Fy_N','Fz_N','Qx_Nm','Qy_Nm','Qz_Nm','Power_W'};
coefficientResponseNames = ...
    {'CFx','CFy','CFz','CQx','CQy','CQz','CP'};
responseNames = [dimensionalResponseNames,coefficientResponseNames];
responseUnits = {'N','N','N','N-m','N-m','N-m','W',...
    '-','-','-','-','-','-','-'};
responseLabels = {'F_x','F_y','F_z','Q_x','Q_y','Q_z','Power',...
    'C_{F_x}','C_{F_y}','C_{F_z}','C_{Q_x}','C_{Q_y}','C_{Q_z}','C_P'};
responseCategories = [repmat({'Dimensional'},1,7),...
    repmat({'Nondimensional'},1,7)];
responseDefinitions = {...
    'Body-axis x force applied by the propulsor to the aircraft',...
    'Body-axis y force applied by the propulsor to the aircraft',...
    'Body-axis z force applied by the propulsor to the aircraft',...
    'Propulsor reaction torque about the body x axis',...
    'Propulsor reaction torque about the body y axis',...
    'Propulsor reaction torque about the body z axis',...
    'Shaft power from the selected axial torque and signed angular velocity',...
    'Fx/(rho*n^2*D^4)',...
    'Fy/(rho*n^2*D^4)',...
    'Fz/(rho*n^2*D^4)',...
    'Qx/(rho*n^2*D^5)',...
    'Qy/(rho*n^2*D^5)',...
    'Qz/(rho*n^2*D^5)',...
    'Power/(rho*n^3*D^5)'};
nModels = numel(responseNames) + 1;

FitComp = BETData(:,{'RPM','V_ms'});

SummaryResponse = strings(nModels,1);
SummaryRMSE = nan(nModels,1);
SummaryRSquared = nan(nModels,1);
SummaryMeanRatio = nan(nModels,1);
SummaryMedianRatio = nan(nModels,1);
SummaryMeanAbsPercentError = nan(nModels,1);
SummaryMaxAbsPercentError = nan(nModels,1);
SummaryRatioCoverage = nan(nModels,1);
SummaryNFitPoints = zeros(nModels,1);

RSE = struct();
RSE.Metadata = Metadata;
RSE.FitType = FitType;
RSE.FitRPMRange = FitRPMRange;
RSE.FitVelocityRange = FitVelocityRange;
RSE.ValidVelocityRange = FitVelocityRange;
RSE.ResponseNames = responseNames;

%% Fit the dimensional and nondimensional force/torque/power responses
CoefficientTable = table();

for idx = 1:numel(responseNames)
    responseName = responseNames{idx};
    responseData = BETData.(responseName);

    validFitCase = FitCases & isfinite(BETData.RPM) & ...
        isfinite(BETData.V_ms) & isfinite(responseData);

    if nnz(validFitCase) < 10
        error('CreateBETRSE:InsufficientFitData',...
            ['%s has %d valid fitting points. A poly33 fit requires at ',...
            'least 10 independent points.'],responseName,nnz(validFitCase));
    end

    [surfaceFit,gof] = fit(...
        [BETData.RPM(validFitCase),BETData.V_ms(validFitCase)],...
        responseData(validFitCase),FitType);

    fittedData = nan(height(BETData),1);
    validEvaluationCase = isfinite(BETData.RPM) & ...
        isfinite(BETData.V_ms) & isfinite(responseData);
    fittedData(validEvaluationCase) = surfaceFit(...
        BETData.RPM(validEvaluationCase),BETData.V_ms(validEvaluationCase));

    maxResponse = max(abs(responseData(validFitCase)));
    ratioTolerance = max(eps,RatioToleranceFraction .* maxResponse);
    validRatioCase = validEvaluationCase & ...
        abs(responseData) > ratioTolerance;

    fitToDataRatio = nan(height(BETData),1);
    fitToDataRatio(validRatioCase) = fittedData(validRatioCase) ./ ...
        responseData(validRatioCase);

    FitComp.(responseName) = responseData;
    FitComp.([responseName,'_fit']) = fittedData;
    FitComp.([responseName,'_error']) = fittedData - responseData;
    FitComp.([responseName,'_ratio']) = fitToDataRatio;

    coefficientNames = coeffnames(surfaceFit);
    coefficientValues = coeffvalues(surfaceFit).';

    if isempty(CoefficientTable)
        CoefficientTable.Term = string(coefficientNames);
        CoefficientTable.PaperCoefficient = ...
            mapPoly33TermsToPaperCoefficients(coefficientNames);
    end
    CoefficientTable.(responseName) = coefficientValues;

    RSE.(responseName).FitObject = surfaceFit;
    RSE.(responseName).Predictors = {'RPM','V_ms'};
    RSE.(responseName).OutputUnits = responseUnits{idx};
    RSE.(responseName).Category = responseCategories{idx};
    RSE.(responseName).Definition = responseDefinitions{idx};
    RSE.(responseName).CoefficientNames = coefficientNames;
    RSE.(responseName).Coefficients = coefficientValues;
    RSE.(responseName).Equation = createNumericalEquation(...
        coefficientNames,coefficientValues);
    RSE.(responseName).GoodnessOfFit = gof;

    SummaryResponse(idx) = responseName;
    SummaryRMSE(idx) = gof.rmse;
    SummaryRSquared(idx) = gof.rsquare;
    SummaryMeanRatio(idx) = mean(fitToDataRatio(validFitCase),'omitnan');
    SummaryMedianRatio(idx) = median(fitToDataRatio(validFitCase),'omitnan');
    validFitRatioCase = validFitCase & validRatioCase;
    absolutePercentError = 100 .* abs(fitToDataRatio(validFitRatioCase) - 1);
    SummaryMeanAbsPercentError(idx) = ...
        mean(absolutePercentError,'omitnan');
    if isempty(absolutePercentError)
        SummaryMaxAbsPercentError(idx) = nan;
    else
        SummaryMaxAbsPercentError(idx) = ...
            max(absolutePercentError,[],'omitnan');
    end
    SummaryRatioCoverage(idx) = nnz(validFitRatioCase) ./ nnz(validFitCase);
    SummaryNFitPoints(idx) = nnz(validFitCase);
end

%% Fit the inverse model: RPM = f(thrust, axial velocity)
inverseName = 'RPM_from_Thrust';
inverseIndex = nModels;
inverseValidCase = FitCases & isfinite(BETData.Thrust_N) & ...
    isfinite(BETData.V_ms) & isfinite(BETData.RPM);

if nnz(inverseValidCase) < 10
    error('CreateBETRSE:InsufficientInverseFitData',...
        ['The inverse model has %d valid fitting points. A poly33 fit ',...
        'requires at least 10 independent points.'],nnz(inverseValidCase));
end

[inverseFit,inverseGof] = fit(...
    [BETData.Thrust_N(inverseValidCase),BETData.V_ms(inverseValidCase)],...
    BETData.RPM(inverseValidCase),FitType);

inverseRPM = nan(height(BETData),1);
inverseEvaluationCase = isfinite(BETData.Thrust_N) & ...
    isfinite(BETData.V_ms);
inverseRPM(inverseEvaluationCase) = inverseFit(...
    BETData.Thrust_N(inverseEvaluationCase),...
    BETData.V_ms(inverseEvaluationCase));

inverseRatio = nan(height(BETData),1);
validInverseRatio = inverseEvaluationCase & BETData.RPM > eps;
inverseRatio(validInverseRatio) = inverseRPM(validInverseRatio) ./ ...
    BETData.RPM(validInverseRatio);

FitComp.Thrust_N = BETData.Thrust_N;
FitComp.RPM_from_Thrust_fit = inverseRPM;
FitComp.RPM_from_Thrust_error = inverseRPM - BETData.RPM;
FitComp.RPM_from_Thrust_ratio = inverseRatio;

inverseCoefficientNames = coeffnames(inverseFit);
inverseCoefficientValues = coeffvalues(inverseFit).';
CoefficientTable.(inverseName) = inverseCoefficientValues;

RSE.(inverseName).FitObject = inverseFit;
RSE.(inverseName).Predictors = {'Thrust_N','V_ms'};
RSE.(inverseName).OutputUnits = 'rpm';
RSE.(inverseName).Category = 'Inverse';
RSE.(inverseName).Definition = ...
    'RPM required to produce positive axial thrust at the specified velocity';
RSE.(inverseName).CoefficientNames = inverseCoefficientNames;
RSE.(inverseName).Coefficients = inverseCoefficientValues;
RSE.(inverseName).Equation = createNumericalEquation(...
    inverseCoefficientNames,inverseCoefficientValues);
RSE.(inverseName).GoodnessOfFit = inverseGof;

SummaryResponse(inverseIndex) = inverseName;
SummaryRMSE(inverseIndex) = inverseGof.rmse;
SummaryRSquared(inverseIndex) = inverseGof.rsquare;
SummaryMeanRatio(inverseIndex) = ...
    mean(inverseRatio(inverseValidCase),'omitnan');
SummaryMedianRatio(inverseIndex) = ...
    median(inverseRatio(inverseValidCase),'omitnan');
validInverseFitRatioCase = inverseValidCase & validInverseRatio;
inverseAbsolutePercentError = 100 .* ...
    abs(inverseRatio(validInverseFitRatioCase) - 1);
SummaryMeanAbsPercentError(inverseIndex) = ...
    mean(inverseAbsolutePercentError,'omitnan');
if isempty(inverseAbsolutePercentError)
    SummaryMaxAbsPercentError(inverseIndex) = nan;
else
    SummaryMaxAbsPercentError(inverseIndex) = ...
        max(inverseAbsolutePercentError,[],'omitnan');
end
SummaryRatioCoverage(inverseIndex) = ...
    nnz(validInverseFitRatioCase) ./ nnz(inverseValidCase);
SummaryNFitPoints(inverseIndex) = nnz(inverseValidCase);

%% Collect fit-quality results and save
FitSummary = table(SummaryResponse,SummaryRMSE,SummaryRSquared,...
    SummaryMeanRatio,SummaryMedianRatio,SummaryMeanAbsPercentError,...
    SummaryMaxAbsPercentError,SummaryRatioCoverage,SummaryNFitPoints,...
    'VariableNames',{'Response','RMSE','RSquared',...
    'MeanFitToDataRatio','MedianFitToDataRatio',...
    'MeanAbsPercentError','MaxAbsPercentError','RatioCoverage',...
    'NFitPoints'});

modelNames = [string(responseNames).';string(inverseName)];
modelCategories = [string(responseCategories).';"Inverse"];
predictorX = [repmat("RPM",numel(responseNames),1);"Thrust_N"];
predictorY = repmat("V_ms",nModels,1);
outputUnits = [string(responseUnits).';"rpm"];
modelDefinitions = [string(responseDefinitions).';...
    "RPM = f(positive axial thrust, axial velocity)"];
modelEquations = strings(nModels,1);
for modelIndex = 1:numel(responseNames)
    modelEquations(modelIndex) = ...
        string(RSE.(responseNames{modelIndex}).Equation);
end
modelEquations(inverseIndex) = string(RSE.(inverseName).Equation);
validXMinimum = [repmat(FitRPMRange(1),numel(responseNames),1);...
    min(BETData.Thrust_N(inverseValidCase))];
validXMaximum = [repmat(FitRPMRange(2),numel(responseNames),1);...
    max(BETData.Thrust_N(inverseValidCase))];
validVelocityMinimum = repmat(FitVelocityRange(1),nModels,1);
validVelocityMaximum = repmat(FitVelocityRange(2),nModels,1);

ModelDefinitionTable = table(modelNames,modelCategories,predictorX,...
    predictorY,outputUnits,modelDefinitions,modelEquations,validXMinimum,...
    validXMaximum,validVelocityMinimum,validVelocityMaximum,...
    'VariableNames',{'Model','Category','PredictorX','PredictorY',...
    'OutputUnits','Definition','Equation','ValidXMinimum',...
    'ValidXMaximum','ValidVelocityMinimum','ValidVelocityMaximum'});

%% Plot source BET data and fitted response surfaces
if PlotFlag > 0
    plotBETRSEComparison(BETData,RSE,responseNames,responseUnits,...
        responseLabels,PropID,PlotFlag);
end

OutputFiles = struct('MAT','','CSV','','Excel','');
if SaveFiles
    OutputFiles.MAT = fullfile(OutputDirectory,...
        sprintf('BET_RSE_%s.mat',PropID));
    OutputFiles.CSV = fullfile(OutputDirectory,...
        sprintf('BET_RSE_Coefficients_%s.csv',PropID));
    OutputFiles.Excel = fullfile(OutputDirectory,...
        sprintf('BET_RSE_Coefficients_%s.xlsx',PropID));
end

RSEOutput = struct();
RSEOutput.BETData = BETData;
RSEOutput.FitComp = FitComp;
RSEOutput.FitSummary = FitSummary;
RSEOutput.CoefficientTable = CoefficientTable;
RSEOutput.ModelDefinitionTable = ModelDefinitionTable;
RSEOutput.RSE = RSE;
RSEOutput.Metadata = Metadata;
RSEOutput.Config = RSEConfig;
RSEOutput.OutputFiles = OutputFiles;

if SaveFiles
    save(OutputFiles.MAT,'BETData','FitComp','FitSummary',...
        'CoefficientTable','ModelDefinitionTable','RSE','Metadata',...
        'PropID','FitRPMRange','FitVelocityRange','FitType','rho_kgm3',...
        'PropDiameter_m','RSEConfig');
    writetable(CoefficientTable,OutputFiles.CSV);

    if isfile(OutputFiles.Excel)
        delete(OutputFiles.Excel)
    end

    readMeCells = createWorkbookReadMe(PropID,Metadata,FitRPMRange,...
        FitVelocityRange);
    writecell(readMeCells,OutputFiles.Excel,...
        'Sheet','README','Range','A1');
    writetable(ModelDefinitionTable,OutputFiles.Excel,...
        'Sheet','Model Definitions');
    writetable(CoefficientTable,OutputFiles.Excel,...
        'Sheet','Polynomial Coefficients');
    writetable(FitSummary,OutputFiles.Excel,'Sheet','Fit Summary');
    writetable(BETData,OutputFiles.Excel,'Sheet','Source Data');
    writetable(FitComp,OutputFiles.Excel,'Sheet','Fit Comparison');

    fprintf('\nSaved response-surface data to %s\n',OutputFiles.MAT);
    fprintf('Saved coefficient table to %s\n',OutputFiles.CSV);
    fprintf('Saved Excel model package to %s\n\n',OutputFiles.Excel);
end

end

%% Local functions
function plotBETRSEComparison(BETData,RSE,responseNames,responseUnits,...
    responseLabels,PropID,PlotFlag)
% plotBETRSEComparison - Plot gridded BET data against fitted RSE models

% Actual BET results are plotted as circular markers. Each response-surface
% model is evaluated over a dense RPM vector and plotted as a solid line.
% Line color denotes the corresponding axial velocity.

velocityValues = unique(BETData.V_ms,'sorted');
nVelocity = numel(velocityValues);
lineColors = createVelocityColors(nVelocity);

if PlotFlag == 1
    responseAxes = gobjects(numel(responseNames),1);

    for responseIndex = 1:numel(responseNames)
        responseFigure = figure('Name',sprintf('%s - %s RSE Comparison',...
            PropID,responseLabels{responseIndex}),'Color','w');
        responseAxes(responseIndex) = axes(responseFigure);

        [dataLegend,rseLegend] = plotResponseOnAxes(...
            responseAxes(responseIndex),BETData,RSE,...
            responseNames{responseIndex},responseLabels{responseIndex},...
            responseUnits{responseIndex},velocityValues,lineColors);

        title(responseAxes(responseIndex),...
            sprintf('%s: %s BET-Derived Data and Response-Surface Fit',...
            PropID,responseLabels{responseIndex}),'Interpreter','none',...
            'FontWeight','bold','FontSize',18)
        legend(responseAxes(responseIndex),[dataLegend,rseLegend],...
            'Location','best')
        addVelocityColorbar(responseAxes(responseIndex),...
            velocityValues,lineColors,false)
    end

    % Use common scales so small transverse components are not visually
    % exaggerated relative to the primary force and torque components.
    applySharedYLimits(responseAxes(1:3));
    applySharedYLimits(responseAxes(4:6));
    applySharedYLimits(responseAxes(8:10));
    applySharedYLimits(responseAxes(11:13));

elseif PlotFlag == 2
    plotGroupedResponseSet(BETData,RSE,responseNames,responseUnits,...
        responseLabels,1:7,PropID,'Dimensional',velocityValues,lineColors)
    plotGroupedResponseSet(BETData,RSE,responseNames,responseUnits,...
        responseLabels,8:14,PropID,'Nondimensional',velocityValues,lineColors)
end

end

function plotGroupedResponseSet(BETData,RSE,responseNames,responseUnits,...
    responseLabels,responseIndices,PropID,groupName,velocityValues,lineColors)
% plotGroupedResponseSet - Create one 2-by-3 load figure and one power figure

forceTorqueFigure = figure('Name',sprintf(...
    '%s - %s Force and Torque RSE Comparison',PropID,groupName),...
    'Color','w');
forceTorqueLayout = tiledlayout(forceTorqueFigure,2,3,...
    'TileSpacing','compact','Padding','compact');
forceTorqueAxes = gobjects(6,1);

for localIndex = 1:6
    responseIndex = responseIndices(localIndex);
    forceTorqueAxes(localIndex) = nexttile(forceTorqueLayout);
    [dataLegend,rseLegend] = plotResponseOnAxes(...
        forceTorqueAxes(localIndex),BETData,RSE,...
        responseNames{responseIndex},responseLabels{responseIndex},...
        responseUnits{responseIndex},velocityValues,lineColors);
    title(forceTorqueAxes(localIndex),responseLabels{responseIndex},...
        'FontWeight','bold','FontSize',18)

    if localIndex == 1
        legend(forceTorqueAxes(localIndex),...
            [dataLegend,rseLegend],'Location','best')
    end
end

applySharedYLimits(forceTorqueAxes(1:3));
applySharedYLimits(forceTorqueAxes(4:6));
title(forceTorqueLayout,sprintf(...
    '%s: %s BET-Derived Data and Response-Surface Fits',...
    PropID,groupName),'Interpreter','none')
addVelocityColorbar(forceTorqueAxes(end),...
    velocityValues,lineColors,true)
set(forceTorqueLayout.Title,'FontWeight','bold','FontSize',18)

% Power remains separate because its units and scale differ from the six
% force and torque components.
powerIndex = responseIndices(7);
powerFigure = figure('Name',sprintf(...
    '%s - %s %s RSE Comparison',PropID,groupName,...
    responseLabels{powerIndex}),'Color','w');
powerAxes = axes(powerFigure);
[dataLegend,rseLegend] = plotResponseOnAxes(...
    powerAxes,BETData,RSE,responseNames{powerIndex},...
    responseLabels{powerIndex},responseUnits{powerIndex},...
    velocityValues,lineColors);
title(powerAxes,sprintf(...
    '%s: %s %s BET-Derived Data and Response-Surface Fit',...
    PropID,groupName,responseLabels{powerIndex}),'Interpreter','none',...
    'FontWeight','bold','FontSize',18)
legend(powerAxes,[dataLegend,rseLegend],'Location','best')
addVelocityColorbar(powerAxes,velocityValues,lineColors,false)

end

function [dataLegend,rseLegend] = plotResponseOnAxes(ax,BETData,RSE,...
    responseName,responseLabel,responseUnit,velocityValues,lineColors)
% plotResponseOnAxes - Plot one response component on a supplied axis

hold(ax,'on')

for velocityIndex = 1:numel(velocityValues)
    velocity = velocityValues(velocityIndex);
    velocityCase = BETData.V_ms == velocity;

    rpmData = BETData.RPM(velocityCase);
    responseData = BETData.(responseName)(velocityCase);
    validData = isfinite(rpmData) & isfinite(responseData);
    rpmData = rpmData(validData);
    responseData = responseData(validData);

    if isempty(rpmData)
        continue
    end

    [rpmData,sortIndex] = sort(rpmData);
    responseData = responseData(sortIndex);

    rpmQuery = linspace(min(rpmData),max(rpmData),200).';
    velocityQuery = velocity .* ones(size(rpmQuery));
    responseRSE = RSE.(responseName).FitObject(rpmQuery,velocityQuery);

    plot(ax,rpmQuery,responseRSE,'-',...
        'Color',lineColors(velocityIndex,:),...
        'LineWidth',1.5,'HandleVisibility','off');
    plot(ax,rpmData,responseData,'o',...
        'Color',lineColors(velocityIndex,:),...
        'MarkerFaceColor','w','MarkerSize',5,...
        'LineWidth',1.0,'HandleVisibility','off');
end

rseLegend = plot(ax,nan,nan,'k-','LineWidth',1.5,...
    'DisplayName','RSE');
dataLegend = plot(ax,nan,nan,'ko','MarkerFaceColor','w',...
    'MarkerSize',5,'LineWidth',1.0,'DisplayName','BET data');

grid(ax,'on')
box(ax,'on')
xlabel(ax,'RPM')
ylabel(ax,sprintf('%s (%s)',responseLabel,responseUnit))
hold(ax,'off')

end

function equationString = createNumericalEquation(...
    coefficientNames,coefficientValues)
% createNumericalEquation - Create a portable numerical polynomial string

equationTerms = strings(numel(coefficientNames),1);

for coefficientIndex = 1:numel(coefficientNames)
    coefficientName = coefficientNames{coefficientIndex};
    coefficientText = sprintf('(%.16g)',...
        coefficientValues(coefficientIndex));
    predictorText = '';

    if startsWith(coefficientName,'p') && strlength(coefficientName) == 3
        xPower = str2double(coefficientName(2));
        yPower = str2double(coefficientName(3));

        if xPower == 1
            predictorText = [predictorText,'*x'];
        elseif xPower > 1
            predictorText = [predictorText,sprintf('*x^%d',xPower)];
        end

        if yPower == 1
            predictorText = [predictorText,'*y'];
        elseif yPower > 1
            predictorText = [predictorText,sprintf('*y^%d',yPower)];
        end
    end

    equationTerms(coefficientIndex) = ...
        string([coefficientText,predictorText]);
end

equationString = char("Y = " + strjoin(equationTerms," + "));

end

function paperCoefficients = ...
    mapPoly33TermsToPaperCoefficients(coefficientNames)
% mapPoly33TermsToPaperCoefficients - Map MATLAB poly33 terms to Eq. (11)

poly33Terms = {'p00','p10','p01','p20','p11','p02',...
    'p30','p21','p12','p03'};
paperTerms = {'a0','a1','a2','a3','a4','a5','a6','a7','a8','a9'};
paperCoefficients = strings(numel(coefficientNames),1);

for coefficientIndex = 1:numel(coefficientNames)
    termIndex = find(strcmp(coefficientNames{coefficientIndex},...
        poly33Terms),1);
    if ~isempty(termIndex)
        paperCoefficients(coefficientIndex) = paperTerms{termIndex};
    end
end

end

function readMeCells = createWorkbookReadMe(PropID,Metadata,...
    FitRPMRange,validVelocityRange)
% createWorkbookReadMe - Build the concise guide written to the Excel file

readMeCells = {
    'BET RESPONSE-SURFACE MODEL PACKAGE','';
    'Propeller ID',char(string(PropID));
    'Purpose',['Reconstruct dimensional and nondimensional propeller ',...
        'loads from compact polynomial response surfaces.'];
    'Coordinate frame',Metadata.CoordinateFrame;
    'Force convention',Metadata.ForceDefinition;
    'Torque convention',Metadata.TorqueDefinition;
    'Positive torque',Metadata.PositiveTorque;
    'Axial force field',Metadata.AxialForceVariable;
    'Axial torque field',Metadata.AxialTorqueVariable;
    'Rotation sign',Metadata.RotationSign;
    'Power torque sign',Metadata.PowerTorqueSign;
    'Propeller diameter [m]',Metadata.PropDiameter_m;
    'Valid RPM range',sprintf('%.10g to %.10g rpm',FitRPMRange);
    'Valid velocity range',sprintf('%.10g to %.10g m/s',validVelocityRange);
    '','';
    'FORWARD POLYNOMIAL','';
    'Predictors','x = RPM; y = axial velocity V_ms';
    'Equation',['Y = p00 + p10*x + p01*y + p20*x^2 + p11*x*y + ',...
        'p02*y^2 + p30*x^3 + p21*x^2*y + p12*x*y^2 + p03*y^3'];
    'Paper mapping',['p00..p03 map to a0..a9 in the term order shown ',...
        'on the Polynomial Coefficients sheet.'];
    'Coefficient lookup',['Select the desired model column on Polynomial ',...
        'Coefficients and substitute the 10 values into the equation.'];
    '','';
    'NONDIMENSIONAL OUTPUTS','';
    'Rotation rate','n = abs(RPM)/60 rev/s';
    'Force coefficients','CFi = Fi/(rho*n^2*D^4), i = x, y, z';
    'Torque coefficients','CQi = Qi/(rho*n^2*D^5), i = x, y, z';
    'Power coefficient','CP = Power/(rho*n^3*D^5)';
    'Recover forces','Fi = CFi*rho*n^2*D^4';
    'Recover torques','Qi = CQi*rho*n^2*D^5';
    'Recover power','Power = CP*rho*n^3*D^5';
    'Zero RPM',['Propeller coefficients are undefined at zero RPM; those ',...
        'points are retained for dimensional models and excluded from ',...
        'coefficient fits.'];
    '','';
    'INVERSE MODEL','';
    'Predictors','x = positive axial thrust Thrust_N; y = V_ms';
    'Output','RPM_from_Thrust [rpm]';
    'Use',['Apply only within the thrust and velocity bounds on Model ',...
        'Definitions; inverse uniqueness is not guaranteed outside the ',...
        'monotonic portion of the fitted data.'];
    '','';
    'FIT QUALITY','';
    'Fit Comparison',['For each model, _fit is the RSE value, _error is ',...
        'fit minus source, and _ratio is fit divided by source.'];
    'Ratio exclusion',['Ratios are omitted near zero source response using ',...
        'RatioToleranceFraction to prevent misleading large percentages.'];
    'Fit Summary',['Review RMSE, R-squared, mean/median fit-to-data ratio, ',...
        'absolute percent error, ratio coverage, and fitted point count.'];
    '','';
    'SHEETS','';
    'Model Definitions','Predictors, output units, definitions, and fit bounds.';
    'Polynomial Coefficients','Ten poly33 terms for all 14 forward models and the inverse model.';
    'Fit Summary','Aggregate fit-quality metrics.';
    'Source Data','Reshaped BET grid and derived nondimensional coefficients.';
    'Fit Comparison','Source values, fitted values, errors, and ratios at each grid point.';
    '','';
    'REFERENCES','';
    'SciTech 2026',['Comer et al., Development of a Simulation to Flight ',...
        'Workflow for Subscale Flight Testing of Experimental Control Laws, ',...
        'AIAA-2026-2063, Eq. (11).'];
    'SciTech 2026 DOI','https://doi.org/10.2514/6.2026-2063';
    'SciTech 2024',['Comer et al., Design, Control Law Development, and ',...
        'Flight Testing of a Subscale Lift-Plus-Cruise Aircraft, ',...
        'AIAA-2024-2644.'];
    'SciTech 2024 DOI','https://doi.org/10.2514/6.2024-2644';
    'S2FAR publications','https://www.s2far.com/publications'};

end

function lineColors = createVelocityColors(nVelocity)
% createVelocityColors - Create a dark blue-purple-red velocity palette

anchorColors = [0.05,0.20,0.55;...
                0.10,0.45,0.80;...
                0.50,0.20,0.65;...
                0.75,0.10,0.18];
anchorPosition = linspace(0,1,size(anchorColors,1));

if nVelocity == 1
    lineColors = anchorColors(1,:);
else
    lineColors = interp1(anchorPosition,anchorColors,...
        linspace(0,1,nVelocity),'linear');
end

end

function applySharedYLimits(axisHandles)
% applySharedYLimits - Apply a common zero-inclusive scale to related axes

axisLimits = nan(numel(axisHandles),2);
for axisIndex = 1:numel(axisHandles)
    axisLimits(axisIndex,:) = ylim(axisHandles(axisIndex));
end

sharedLimits = [min(axisLimits(:,1)),max(axisLimits(:,2))];
sharedLimits(1) = min(sharedLimits(1),0);
sharedLimits(2) = max(sharedLimits(2),0);

limitSpan = diff(sharedLimits);
if limitSpan <= eps
    limitSpan = max(1,abs(sharedLimits(1)));
end
sharedLimits = sharedLimits + 0.03*limitSpan*[-1,1];

for axisIndex = 1:numel(axisHandles)
    ylim(axisHandles(axisIndex),sharedLimits)
end

end

function addVelocityColorbar(ax,velocityValues,lineColors,useLayoutTile)
% addVelocityColorbar - Add the common velocity scale to a figure or layout

figureHandle = ancestor(ax,'figure');
colormap(figureHandle,lineColors)

if numel(velocityValues) > 1
    caxis(ax,[min(velocityValues),max(velocityValues)])
else
    colorHalfRange = max(0.5,0.01*abs(velocityValues));
    caxis(ax,velocityValues + [-colorHalfRange,colorHalfRange])
end

velocityColorbar = colorbar(ax);
velocityColorbar.Label.String = 'Axial Velocity, V (m/s)';

if useLayoutTile
    velocityColorbar.Layout.Tile = 'east';
end

end

function value = getRequiredConfigValue(config,fieldName)
% getRequiredConfigValue - Read one required RSEConfig field

if ~isfield(config,fieldName) || isempty(config.(fieldName))
    error('CreateBETRSE:MissingConfigField',...
        'RSEConfig.%s is required.',fieldName);
end
value = config.(fieldName);

end

function value = getRequiredBETGridValue(BETGrid,fieldName)
% getRequiredBETGridValue - Read one required BETGrid field

if ~isfield(BETGrid,fieldName) || isempty(BETGrid.(fieldName))
    error('CreateBETRSE:MissingBETGridField',...
        'BETGrid.%s is required.',fieldName);
end
value = BETGrid.(fieldName);

end

function value = getOptionalConfigValue(config,fieldName,defaultValue)
% getOptionalConfigValue - Read an optional field or apply its default

if isfield(config,fieldName) && ~isempty(config.(fieldName))
    value = config.(fieldName);
else
    value = defaultValue;
end

end

function validateSignOption(value,fieldName)
% validateSignOption - Require a finite scalar sign equal to -1 or +1

if ~isnumeric(value) || ~isscalar(value) || ...
        ~isfinite(value) || ~ismember(value,[-1,1])
    error('CreateBETRSE:InvalidSignOption',...
        'RSEConfig.%s must equal -1 or +1.',fieldName);
end

end
