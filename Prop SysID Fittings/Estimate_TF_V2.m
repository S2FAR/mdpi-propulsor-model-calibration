clear;clc; close all;
set(0,'defaultAxesFontSize',22)
    set(0,'defaultAxesFontWeight','bold')
%% File ID to be saved as:
% ID = 'CM4130-14-450KV_17x12MR_100HZ_1550MID_wtime';
% ID = '62in_Surgeon_TECO_TMOTOR_ESC_18S';
ID = 'MDPI_Fits/__';

%% extrapolate PWM RPM data from staircase data
PLOT_FLAG = 1;
% load matfiles/AutoTest_15.5x5.3_20251103_1000_1800_staircase_Test1
[filename_staircase, pathname_staircase]= uigetfile({'*.*'},'Select the Staircase Data');
% load('C:\Users\s2far\OneDrive - Oklahoma A and M System\Comer, Anthony''s files - Research\Propulsion Sandbox\16x5.5MR\Thrust Stand Data\SysID Data\PWM Mapping Data\AutoTest_16x55MRP_20260331_1000_1800_staircase_Test1.mat')
% load('F:\OneDrive - Oklahoma A and M System\S2FAR\Research\Propulsion Sandbox\14x10E\Thrust Stand Data\SysID Data\PWM Mapping Data\AutoTest_14x10_20251121_1000_1800_staircase_Test1.mat')
% load matfiles/AutoTest_16x10EP_20251208_1000_1800_staircase_Test1

load([pathname_staircase,filename_staircase])

rpm=rpm(1:100:end); % decreasse the data points
pwm=pwm(1:100:end);

% grab unique indices for PWM
% [LPRPM,i] = unique(rpm);
[LPPWM,i] = unique(pwm, 'last'); % last grabs the steady state data

% grab PWM
% LPPWM = pwm(i);
LPRPM = rpm(i);

% Sample x and y data
x_data = LPPWM(1:end);
y_data = LPRPM(1:end); % Replace this with your actual y data

% Desired final value for x
final_x = 1950;

    % Extrapolate data
LPPWM_ext = [x_data(1):20:final_x]';
LPRPM_ext = interp1(x_data, y_data, LPPWM_ext, 'linear', 'extrap');

% add (1000,0)
LPPWM_ext = [LPPWM_ext];
LPRPM_ext = [LPRPM_ext];
LPRPM_ext(1:3)=0;
if PLOT_FLAG == 1
    G = table();
    G.LPPWM = [LPPWM;zeros(length(LPPWM_ext)-length(LPPWM),1)];
    G.LPRPM = [LPRPM;zeros(length(LPPWM_ext)-length(LPPWM),1)];
    G.LPPWM_ext = LPPWM_ext;
    G.LPRPM_ext = LPRPM_ext;
    
    plot(LPRPM,LPPWM,'k--','LineWidth',3.5)
    hold on, grid on
    plot(LPRPM_ext,LPPWM_ext,'LineWidth',1.5)
    xlabel('RPM'), ylabel('PWM')
    legend('Raw Data','Fitting')
end

%% Load Time Domain data 

% load ('matfiles/Autotest_15.5x5.3_20251120_sinewave20_Test2.mat ')
% load ('matfiles/AutoTest_15.5x5.3_20251120_sinewave20_Test2.mat  ')
% load ('matfiles/AutoTest_16x10EP_20251208_sinewave50_1400_Test1.mat  ')
[filename_sweep, pathname_sweep]= uigetfile({'*.*'},'Select SineSweep File');
% load ('C:\Users\s2far\OneDrive - Oklahoma A and M System\Comer, Anthony''s files - Research\Propulsion Sandbox\16x5.5MR\Thrust Stand Data\SysID Data\matFiles/16x55MRP_20260331_sinewave50_1300_Test2.mat  ')
% load('F:\OneDrive - Oklahoma A and M System\S2FAR\Research\Propulsion Sandbox\14x10E\Thrust Stand Data\SysID Data\matFiles/AutoTest_14x10_20251121_sinewave50_Test1.mat')
load([pathname_sweep,filename_sweep])

rpm_cmd=interp1(LPPWM_ext,LPRPM_ext,pwm); % interpolate rpm command form pwm command
t = time; % time(to get t starting at 0) 
u = rpm_cmd;   % input - rpm command
y = rpm;  % output - rpm response to sinewave

w_FR = omega; % rad/s 
% Ts = 0.05; % data rate 20 hz
% Ts = 0.02; % data rate 50 hz
% Ts = 0.01; % data rate 100 hz
Ts=mean(diff(time));


%% Compute Frequency Response data from Time Domain Data
f = w_FR/(2*pi); % frequency (hz)
fs = 1/Ts;       % frequency time step (1/s)
rad2deg = 180/pi;
[Txy,f] = tfestimate(u,y,[],[],f,fs,'Estimator','H1');
[Cxy,f] = mscohere(u,y,[],[],f,fs);

mag_FR = abs(Txy);
phase_FR = angle(Txy)*rad2deg;
% phase_FR(phase_FR>0) = phase_FR(phase_FR>0) - 360;

% convert raw magnitude data into dB
H_dB = squeeze(20*log10(mag_FR));

% convert frequency data [Hz] into [rad/s]
w_FR = 2*pi*f;

%% Transfer Function Fitting

% first, determine the frequency range of interest for fitting (leave both
% empty if the user wants to see all data)
wn_min = [1]; % starting frequency {rad/s}
wn_max = [12]; % ending frequency {rad/s}

if ~isempty(wn_min) && ~isempty(wn_max)
    [~,i_start] = min(abs(w_FR - wn_min));
    [~,i_end] = min(abs(w_FR - wn_max));
    i_fit = i_start:i_end;

    Settings.FitRange = w_FR(i_fit);
    MagdB_truth = H_dB(i_fit);
    phase_truth = phase_FR(i_fit);
else
    Settings.FitRange = w_FR;
    MagdB_truth = H_dB;
    phase_truth = phase_FR;
end

% call the LOES TF fitting function which operates on the following settings:
% Settings.FitRange = [0,9]; % fitting range [wn_min,wn_max] {rad/s}
% Settings.FitRange = w_FR;  % fitting range [vector set] {rad/s}

% Note: if provided [wn_min,wn_max], the function will determine its own
% time step. If the user has a fitting frequency data set (e.g., w_FR), you
% should use that instead to ensure accurate results.

Settings.Order = 2; % determines the order of the fit

% Order = 1 | G(s) = 1 / (tau*s + 1)
% Order = 2 | G(s) = wn^2 / (s^2 + 2*z*wn*s + wn^2)

Settings.SavePlots = 1; % save plots (1/YES) or (0/NO)

% MagdB_truth - raw magnitude data {dB}
% phase_truth - raw phase data {deg}
% ID - motor + prop identifier (string)

[SolnTbl,FitData] = LOES_Fitter(MagdB_truth,phase_truth,Settings,ID)

% save data into "Fittings"
save(['Fittings\',sprintf('Fit_Data_%s',ID)],'SolnTbl','FitData')

%% MDPI Paper

w_min = 1;
w_max = 12;
n = 20;
omega = logspace(log10(w_min),log10(w_max),n);

w_FR = omega; % rad/s 
% Ts = 0.05; % data rate 20 hz
% Ts = 0.02; % data rate 50 hz
% Ts = 0.01; % data rate 100 hz
Ts=mean(diff(time));

% Compute Frequency Response data from Time Domain Data
f = w_FR/(2*pi); % frequency (hz)
fs = 1/Ts;       % frequency time step (1/s)
rad2deg = 180/pi;
[Txy,f] = tfestimate(u,y,[],[],f,fs,'Estimator','H1');
[Cxy,f] = mscohere(u,y,[],[],f,fs);

mag_FR = abs(Txy);
phase_FR = angle(Txy)*rad2deg;
% phase_FR(phase_FR>0) = phase_FR(phase_FR>0) - 360;

% convert raw magnitude data into dB
H_dB = squeeze(20*log10(mag_FR));

% convert frequency data [Hz] into [rad/s]
w_FR = 2*pi*f;

%% Transfer Function Fitting

% first, determine the frequency range of interest for fitting (leave both
% empty if the user wants to see all data)
wn_min = [1]; % starting frequency {rad/s}
wn_max = [12]; % ending frequency {rad/s}

if ~isempty(wn_min) && ~isempty(wn_max)
    [~,i_start] = min(abs(w_FR - wn_min));
    [~,i_end] = min(abs(w_FR - wn_max));
    i_fit = i_start:i_end;

    Settings.FitRange = w_FR(i_fit);
    MagdB_truth = H_dB(i_fit);
    phase_truth = phase_FR(i_fit);
else
    Settings.FitRange = w_FR;
    MagdB_truth = H_dB;
    phase_truth = phase_FR;
end

MagdB_truth = MagdB_truth';
phase_truth = phase_truth';

wn = SolnTbl.wn;
z = SolnTbl.zeta;

LOES = tf([wn^2],[1 2*z*wn wn^2]);

[mag_LOES(:,1),LOES_Phase(:,1)] = bode(LOES,omega);
% convert to mag [dB]
LOES_MdB = 20*log10(mag_LOES);

J_paper = 20/length(LOES_MdB)*sum((MagdB_truth - LOES_MdB).^2 + 0.01745*(phase_truth - LOES_Phase).^2);

FitData.J_paper = J_paper

% save data into "Fittings"
save(['Fittings\Revision\',sprintf('Fit_Data_%s',ID)],'SolnTbl','FitData')