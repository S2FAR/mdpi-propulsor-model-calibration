%% File Information
% TuneMotorModel_v3 - fit an isolated motor/propeller model to RPM and current.
%
% DESCRIPTION:
%   Replays measured PWM and battery terminal voltage through MotorDynamics
%   and BET/Pitt-Peters. Fits six motor correction factors with ga using
%   a weighted sum of peak-normalized RPM and battery-current MSE.
%   Current is an instantaneous algebraic output, not an ODE state. Steady
%   inflow at the first measured RPM is computed once before optimization.
%   Propeller setup and BET scalers remain fixed during this motor fit.
%
% REQUIREMENTS:
%   MotorDynamics, DynamicInflowModel, BEMT_Model, PittPeters_InflowModel;
%   CalcDensity_dISA script (inputs h [m], F [deg F]; output density_alt_m).
%   Aerospace Toolbox (atmosisa), Global Optimization Toolbox (ga), and
%   Parallel Computing Toolbox when Settings.UseParallel is true.
%   Test MAT: time [s], pwm [us], rpm [RPM], current [A], equal-length vectors.
%   Vbatt [V] is required only when Settings.Vbatt = []; a scalar override
%   supplies constant battery terminal voltage throughout the selected window.
%   Setup MAT: one-rotor Setup structure. Measured torque is not used here.
%   Put input files and companion functions on the MATLAB path, then run.
%
% OUTPUTS:
%   Outputs: joint objective, RPM/current errors, factors, and fitted values.
%   Vehicle.Propulsion.Tune: existing field names retained for downstream use.
%   Fit: measured/simulated RPM and current, eight ODE states, objective
%   weights/scales/components, and optimizer diagnostics.
%   Saves only Vehicle to Vehicle.mat when SaveResults is 1. This replaces
%   the selected output file. Outputs, Settings, and Fit stay in the workspace.
%
% WRITTEN BY:
%   Anthony M. Comer
%   Oklahoma State University
%   Simulation to Flight Applied Research Laboratory (S2FAR)
%   Email: anthony.comer@okstate.edu
%
% HISTORY:
%   20 JUN 2024 - written for sim model development, AMC
%   03 APR 2026 - updated, AMC
%   22 JUL 2026 - fitness measurements added, AMC
%   27 SEP 2026 - streamline tuning, automate inflow, and add voltage/temperature inputs, AMC
%   18 OCT 2026 - jointly fit RPM and algebraic battery current.
%
% ***FOR INTERNAL S2FAR USE ONLY***

clearvars
close all

%% User Settings

ID = "___";

SetupFile = 'Setup_18x55MR_1_cal.mat';
SetupData = load(SetupFile,'Setup');
Vehicle.Propulsion.Setup = SetupData.Setup;
DataFile = "MDPI_Test_Data\18_Staircase_1hz_unfiltered_1";
ValDataFile = "MDPI_Test_Data\18_Staircase_1hz_unfiltered_2";
SaveResults = 0;
PlotResults = 1;

Settings.TimeWindow = [47,96];      % test time limits [s], nearest samples
Settings.Vbatt = [];                % [] uses measured Vbatt; scalar sets constant voltage [V]
Settings.UseParallel = true;        % false runs ga without parallel workers
Settings.PopulationSize = 100;
Settings.RPMWeight = 1;             % weight on peak-normalized RPM MSE
Settings.CurrentWeight = 1;         % weight on peak-normalized battery-current MSE
validateattributes(Settings.RPMWeight,{'numeric'},{'scalar','real','finite','nonnegative'});
validateattributes(Settings.CurrentWeight,{'numeric'},{'scalar','real','finite','nonnegative'});
assert(Settings.RPMWeight + Settings.CurrentWeight > 0, ...
    'At least one objective weight must be positive.');

% Motor/propeller reference values (Surgeon / T-MOTOR U15XXL 29 KV).
Settings.Kv = 400;                  % speed constant [RPM/V]
Settings.I_0 = 1.45;                % no-load current [A]
Settings.I_max = 60;                % motor current limit [A]
Settings.R_ref = 0.048;             % fitted resistance reference [ohm]
% Measured Vbatt includes sag; constant voltage does not.
Settings.MOI = Vehicle.Propulsion.Setup.moi; % propeller inertia [kg*m^2]

Settings.Altitude = 220;            % test-site altitude [m MSL]
Settings.Temperature_F = 75;        % ambient temperature [deg F]
Settings.Velocity = [0;0;0];        % body FRD velocity [m/s]; isolated hover
Settings.PWMRange = [1000,2000];    % PWM endpoints [us]
Settings.DutyCutoff = 0.1;         % commands below this duty produce zero
Settings.LoadRPMMin = 50;           % BET active above this RPM
Settings.InflowRateLimit = 10;      % existing +/- limit on PP derivatives
Settings.DelaySamples = 0;          % existing simulated-RPM comparison delay

% Correction factors: [kI; ku; kR; kt; ke; ki0].
% Bounds multiply MOI, voltage, R_ref, Kt, Ke, and no-load current.
% LB = [0.7; 0.8; 0.5; 0.5; 0.5; 0.5];
% UB = [2.0; 1.3; 3.5; 2.0; 2.0; 2.0];
LB = [0.7; 0.8; 0.5; 0.5; 0.5; 0.5];
UB = [2.0; 1.3; 15; 2.0; 2.0; 3.0];

%% Test Configuration and Data
Vehicle.Propulsion.SpinDir = 1;
Vehicle.Propulsion.ph_hub = 0;      % hub cant [deg]
Vehicle.Propulsion.x_loc = 0;      % disk center, body FRD [m]
Vehicle.Propulsion.y_loc = 0;
Vehicle.Propulsion.z_loc = 0;

Data = load(DataFile,'time','pwm','rpm','current');
ValData = load(ValDataFile, 'time', 'pwm', 'rpm', 'current');

[~,i_start] = min(abs(Data.time(:)-Settings.TimeWindow(1)));
[~,i_end] = min(abs(Data.time(:)-Settings.TimeWindow(2)));
ind = i_start:i_end;
ind_val = 1:length(ValData.time);

[Model, Settings] = setup_model_and_settings(ind, Settings, DataFile, Data, SetupFile, Vehicle);
[Model_val, Settings_val] = setup_model_and_settings(ind_val, Settings, ValDataFile, ValData, SetupFile, Vehicle);

%% Model Optimization

OBJFCN = @(K)Optimizer(K,Vehicle,Model,Settings);
options = optimoptions('ga','Display','iter', 'MutationFcn','mutationadaptfeasible', 'UseParallel',Settings.UseParallel,'PopulationSize',Settings.PopulationSize);
[Xsol,J,EXITFLAG,OUTPUT] = ga(OBJFCN,numel(LB),[],[],[],[],LB,UB,[],options);
[~,RPM_sim,X_ode,I_batt_sim,I_motor_sim] = Optimizer(Xsol,Vehicle,Model,Settings);
[~,RPM_val, X_ode_val, I_batt_val, I_motor_val] = Optimizer(Xsol,Vehicle,Model_val,Settings_val);
K = Xsol;

%% Results

RPM_des = Settings.omega*(30/pi);
I_batt_des = Settings.I_batt;

RPM_val_des = Settings_val.omega*(30/pi);
I_batt_val_des = Settings_val.I_batt;

Outputs = table(J);
% J is dimensionless; the old RPM-only accuracy thresholds do not apply.
Outputs.RMSE_RPM = sqrt(mean((RPM_des-RPM_sim).^2));
Outputs.MaxError_RPM = max(abs(RPM_des-RPM_sim));
Outputs.RMSE_I_batt = sqrt(mean((I_batt_des-I_batt_sim).^2));
Outputs.MaxError_I_batt = max(abs(I_batt_des-I_batt_sim));
Outputs.J_RPM = Settings.RPMWeight*(Outputs.RMSE_RPM/Settings.RPMErrorScale)^2;
Outputs.J_I_batt = Settings.CurrentWeight*(Outputs.RMSE_I_batt/Settings.CurrentErrorScale)^2;
Outputs.kI = K(1);
Outputs.Ku = K(2);
Outputs.kR = K(3);
Outputs.kt = K(4);
Outputs.ke = K(5);
Outputs.ki0 = K(6);
Outputs.I = Settings.MOI*K(1);
Outputs.R = Settings.R_ref*K(3);
Outputs.Kt = Settings.Kt*K(4);
Outputs.Ke = Settings.Kt*K(5);
Outputs.I_0 = Settings.I_0*K(6);
disp(Outputs)

Vehicle.Propulsion.Tune = struct('kI',K(1),'ku',K(2),'kR',K(3), 'kt',K(4),'ke',K(5),'ki0',K(6),'I',Outputs.I,'Ku',Outputs.Ku, 'R',Outputs.R,'Kt_c',Outputs.Kt,'Ke_c',Outputs.Ke,'I_0',Outputs.I_0);

Fit.Time = Settings.t;
Fit.RPM_measured = RPM_des;
Fit.I_batt_measured = I_batt_des;
Fit.RPM_simulated = RPM_sim;        % includes the configured comparison delay
Fit.I_batt_simulated = I_batt_sim;   % includes the configured comparison delay
Fit.I_motor_simulated = I_motor_sim; % includes the same comparison delay
Fit.States = X_ode;                 % undelayed ODE states
Fit.Xsol = Xsol;
Fit.LB = LB;
Fit.UB = UB;
Fit.ExitFlag = EXITFLAG;
Fit.OptimizerOutput = OUTPUT;
Fit.Objective = J;
% Component order in these arrays is [RPM, battery current].
Fit.ObjectiveWeights = [Settings.RPMWeight,Settings.CurrentWeight];
Fit.ObjectiveScales = [Settings.RPMErrorScale,Settings.CurrentErrorScale];
Fit.ObjectiveComponents = [Outputs.J_RPM,Outputs.J_I_batt];

Fit_val.RPM_simulated = RPM_val;
Fit_val.RPM_measured = RPM_val_des;
Fit_val.I_batt_simulated = I_batt_val;
Fit_val.I_batt_measured = I_batt_val_des;

Output_val.RMSE_RPM = sqrt(mean((RPM_val_des-RPM_val).^2));
Output_val.RMSE_I_batt = sqrt(mean((I_batt_val_des-I_batt_val).^2));

%% plot
if PlotResults
    plot_results(Settings, Fit, Outputs);
    plot_results(Settings_val, Fit_val, Output_val)
end

%% save
if SaveResults
    output_str = sprintf("MDPI_Results/%s_outputs", ID);
    workspace_str = sprintf("MDPI_Results/%s_workspace", ID);
    save(output_str, "Outputs");
    save('Vehicle.mat','Vehicle')
    save(workspace_str)
end

%% Local Functions

function plot_results(Settings, result, Outputs)
    figure('Name','Motor Model Calibration');
    subplot(2,1,1);
    plot(Settings.t,result.RPM_simulated,'Color',[0,0.447,0.741],'LineWidth',1.5)
    hold on
    plot(Settings.t,result.RPM_measured,'k--','LineWidth',1.5)
    grid on
    xlabel('Time (s)'); ylabel('Speed (RPM)');
    title(sprintf('RPM Staircase Replay | RMSE = %.1f RPM',Outputs.RMSE_RPM));
    legend('Model','Measured','Location','southeast');
    set(gca,'FontSize',18,'FontWeight','bold');

    subplot(2,1,2);
    plot(Settings.t,result.I_batt_simulated,'Color', [0,0.447,0.741],'LineWidth',1.5)
    hold on
    plot(Settings.t,result.I_batt_measured,'k--','LineWidth',1.5)
    grid on
    xlabel('Time (s)'); ylabel('Battery Current (A)');
    title(sprintf('Battery Current | RMSE = %.2f A',Outputs.RMSE_I_batt));
    legend('Model','Measured','Location','southeast');
    set(gca,'FontSize',18,'FontWeight','bold');

    highlight_range = Settings.TimeWindow;
    axs = findall(gcf, 'Type', 'axes');

    for k = 1:numel(axs)
        xregion(axs(k), highlight_range(1), highlight_range(2), ...
            'FaceColor', [0.8, 0.8, 0.8], ...
            'FaceAlpha', 0.5, ...
            'EdgeColor', 'none',...
            'Layer','bottom', ...
            'HandleVisibility', 'off');
    end
end

function [J,RPM_sim,X_ode,I_batt_sim,I_motor_sim] = Optimizer(K,Vehicle,Model,Settings)

odefun = @(t,X)MotorRotor(t,X,K,Vehicle,Model,Settings);
[~,X_ode] = ode45(odefun,Settings.t,Model.X0);
RPM_sim = X_ode(:,1)*(30/pi);

% Every GA trial needs current for the objective, even with one output.
% Re-evaluate the algebraic motor current at the undelayed solved speeds.
% No current is integrated, and propeller load does not enter this equation.
mu = Model.Inputs(:,1);
mu(mu < Settings.DutyCutoff) = 0;
mu = min(max(mu,0),1);
[~,I_motor_sim] = MotorDynamics(mu,Model.Inputs(:,2),K(2),0, ...
    Settings.MOI*K(1),Settings.Kt*K(4),Settings.Kt*K(5), ...
    Settings.R_ref*K(3),Settings.I_0*K(6),Settings.I_max,X_ode(:,1));
% Match BatteryDynamics.m's ideal-ESC convention (eta_ESC = 1).
I_batt_sim = mu .* I_motor_sim;

% Preserve the original delay convention for both fitted signals.
k = Settings.DelaySamples;
RPM_sim(k+1:end) = RPM_sim(1:end-k);
I_batt_sim(k+1:end) = I_batt_sim(1:end-k);
I_motor_sim(k+1:end) = I_motor_sim(1:end-k);

[I_batt_sim_ss, i] = unique(I_batt_sim, 'last');

RPM_error = (Settings.omega*(30/pi)-RPM_sim)/Settings.RPMErrorScale;
I_batt_error = (Settings.I_batt(i)-I_batt_sim_ss)/Settings.CurrentErrorScale;
J = Settings.RPMWeight*mean(RPM_error.^2) ...
    + Settings.CurrentWeight*mean(I_batt_error.^2);

end

function Xdot = MotorRotor(t,X,K,Vehicle,Model,Settings)

omega = X(1);
Xi = X(2:8);
RPM = omega*(30/pi);
Inputs = interp1(Settings.t,Model.Inputs,t,'linear','extrap');
mu = Inputs(1);
if mu < Settings.DutyCutoff
    mu = 0;
end
V_batt = Inputs(2);

Q_prop = 0;
Xi_dot = zeros(7,1);
if RPM > Settings.LoadRPMMin
    [~,Q_hub,Xi_dot] = DynamicInflowModel(Model.States,Vehicle, Model.FltCon,RPM,[],Xi,Model.ip_deg,Model.spin_dir,Model.ph_hub, Model.th_hub,Model.r_props,-1,[]);
    Xi_dot = max(-Settings.InflowRateLimit,min(Xi_dot,Settings.InflowRateLimit));
    Q_prop = abs(Q_hub(3,1));       % resisting shaft-load torque magnitude [N*m]
end

[~,~,~,omega_dot] = MotorDynamics(mu,V_batt,K(2),Q_prop,Settings.MOI*K(1),Settings.Kt*K(4),Settings.Kt*K(5), Settings.R_ref*K(3),Settings.I_0*K(6),Settings.I_max,omega);
Xdot = [omega_dot;Xi_dot];

end

function [model, new_settings] = setup_model_and_settings(ind, old_settings, DataFile, Data, SetupFile, Vehicle)
    new_settings = old_settings;

    new_settings.t = reshape(Data.time(ind),[],1);
    if isempty(new_settings.Vbatt)
        VoltageData = load(DataFile,'Vbatt');
        new_settings.V_batt = reshape(VoltageData.Vbatt(ind),[],1);
    else
        new_settings.V_batt = new_settings.Vbatt*ones(size(new_settings.t));
    end
    new_settings.I_batt = reshape(Data.current(ind),[],1);
    new_settings.PWM = reshape(Data.pwm(ind),[],1);
    new_settings.omega = reshape(Data.rpm(ind),[],1)*(pi/30);
    new_settings.Kt = 30/(pi*new_settings.Kv);
    new_settings.SetupFile = SetupFile;
    new_settings.DataFile = DataFile;
    
    % Fixed scales put RPM and amps on comparable fractional-error scales.
    % Compute once from the measured window, never from a trial simulation.
    new_settings.RPMErrorScale = max(abs(new_settings.omega*(30/pi))); % measured peak [RPM]
    new_settings.CurrentErrorScale = max(abs(new_settings.I_batt));    % measured peak [A]
    if new_settings.RPMErrorScale == 0
        new_settings.RPMErrorScale = 1;     % all-zero target: use 1 RPM
    end
    if new_settings.CurrentErrorScale == 0
        new_settings.CurrentErrorScale = 1; % all-zero target: use 1 A
    end
    
    % Density altitude using the same workspace inputs as BET_Test_Script.
    h = new_settings.Altitude;
    F = new_settings.Temperature_F;
    CalcDensity_dISA
    new_settings.DensityAltitude = density_alt_m; % equivalent ISA altitude [m]
    
    % Precompute the fixed model inputs outside the objective and ODE calls.

    model.States = [new_settings.Velocity;zeros(8,1);-new_settings.Altitude];
    model.FltCon.ALT = new_settings.DensityAltitude;
    [~,model.FltCon.SpeedOfSound,~,model.FltCon.rho,~,model.FltCon.DynVisc] = atmosisa(new_settings.DensityAltitude);
    model.FltCon.FPA = 0;
    model.ip_deg = atan2d(new_settings.Velocity(3),new_settings.Velocity(1));
    model.spin_dir = -Vehicle.Propulsion.SpinDir;
    model.ph_hub = Vehicle.Propulsion.ph_hub;
    model.th_hub = -90;                % existing test-stand rotor orientation
    model.r_props = [Vehicle.Propulsion.x_loc,Vehicle.Propulsion.y_loc, Vehicle.Propulsion.z_loc];
    model.Inputs = [(new_settings.PWM-new_settings.PWMRange(1))/diff(new_settings.PWMRange), new_settings.V_batt];
    
    %% Initial Steady Inflow
    
    % An empty Xi requests convergence at the first measured RPM. Motor gains
    % do not affect this calculation, so all ga trials reuse the same state.
    RPM0 = new_settings.omega(1)*(30/pi);
    new_settings.Xi0 = zeros(7,1);
    new_settings.InitialInflowOutputs = [];
    if RPM0 > new_settings.LoadRPMMin
        [~,~,~,new_settings.Xi0,new_settings.InitialInflowOutputs] = DynamicInflowModel(model.States,Vehicle,model.FltCon,RPM0,[],[], model.ip_deg,model.spin_dir,model.ph_hub,model.th_hub, model.r_props,-1,[]);
        fprintf('Initial inflow: converged = %g, iterations = %g, vi = %.3f m/s\n', new_settings.InitialInflowOutputs(1),new_settings.InitialInflowOutputs(2), new_settings.Xi0(1));
    end
    % State order: angular speed followed by the seven Pitt-Peters states.
    model.X0 = [new_settings.omega(1);new_settings.Xi0];
end