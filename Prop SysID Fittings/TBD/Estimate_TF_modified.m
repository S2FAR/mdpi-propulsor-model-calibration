% clear;clc; close all;
set(0,'defaultAxesFontSize',22)
    set(0,'defaultAxesFontWeight','bold')
%% extrapolate PWM RPM data from staircase data
PLOT_FLAG =0;
% load matfiles/AutoTest_15.5x5.3_20251103_1000_1800_staircase_Test1
 load('C:\Users\s2far\OneDrive - Oklahoma A and M System\Comer, Anthony''s files - Research\Propulsion Sandbox\14x10E\Thrust Stand Data\SysID Data\PWM Mapping Data\AutoTest_14x10_20251121_1000_1800_staircase_Test1.mat')
 
% load matfiles/AutoTest_16x10EP_20251208_1000_1800_staircase_Test1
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
final_x = 2000;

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
load ('C:\Users\s2far\OneDrive - Oklahoma A and M System\Comer, Anthony''s files - Research\Propulsion Sandbox\14x10E\Thrust Stand Data\SysID Data\matFiles/AutoTest_14x10_20251121_sinewave50_Test1.mat  ')
name = 'RPM';
titlename = 'sweeptest';

rpm_cmd=interp1(LPPWM_ext,LPRPM_ext,pwm); % interpolate rpm command form pwm command
t = time; % time(to get t starting at 0)
u = rpm_cmd;   % input - rpm command
y = rpm;  % output - rpm response to sinewave


% % w_FR = sweepdata.w(indices);
w_FR = omega; % rad/s 
% Ts = sweepdata.Simulation.DataRate;
Ts = 0.05; % data rate 20 hz
% Ts = 0.02; % data rate 50 hz

crop_freq=9.1; % estimate TF to this freq
% % crop data above 9 rad/s
% t=t(omega<crop_freq);
% u=u(omega<crop_freq);
% y=y(omega<crop_freq);
% w_FR=w_FR(omega<crop_freq);

%% Load Time Domain data 
clear;clc; close all;
set(0,'defaultAxesFontSize',22)
    set(0,'defaultAxesFontWeight','bold')
%File ID to be saved as:
ID = 'STI_A';

% extrapolate PWM RPM data from staircase data
PLOT_FLAG = 1;
% load matfiles/AutoTest_15.5x5.3_20251103_1000_1800_staircase_Test1
[filename_sweep, pathname_sweep]= uigetfile({'*.*'},'Select the Staircase Data');
load([pathname_sweep,filename_sweep])

% rpm_cmd=interp1(LPPWM_ext,LPRPM_ext,pwm); % interpolate rpm command form pwm command
t = t; % time(to get t starting at 0)
u = input;   % input - rpm command
y = output;  % output - rpm response to sinewave



w_FR = w; % rad/s 
Ts = 0.005; %

crop_freq=5; % estimate TF to this freq
% crop data above 9 rad/s
t=t(w>crop_freq);
u=u(w>crop_freq);
y=y(w>crop_freq);
w_FR=w_FR(w>crop_freq);

%% Compute Frequency Response data from Time Domain Data
f = w_FR/(2*pi); % frequency (hz)
fs = 1/Ts;       % frequency time step (1/s)
rad2deg = 180/pi;
[Txy,f] = tfestimate(u,y,[],[],f,fs,'Estimator','H1');
[Cxy,f] = mscohere(u,y,[],[],f,fs);
%%
mag_FR = abs(Txy);
phase_FR = angle(Txy)*rad2deg;
phase_FR(phase_FR>0) = phase_FR(phase_FR>0) - 360;
w_FR = 2*pi*f;

% [a,b,c] = unique(w_FR);
% 
% w_FR = w_FR(b);
% phase_FR = phase_FR(b);
% mag_FR = mag_FR(b);
% Cxy = Cxy(b);

%% Estimate Transfer Function from Frequency Response Data 
response = mag_FR.*exp(1j*phase_FR*pi/180);
% Create idfrd data object
data = idfrd(response,w_FR,Ts,'FrequencyUnit','rad/s');
% Estimate the transfer function
np = 1; % number of poles
nz = np-1; % number of zeros
sys_est = tfest(data, np, nz);

% grab the num/den
NUM = abs(sys_est.Numerator);
DEN = abs(sys_est.Denominator);

Ga = tf(NUM,DEN)
[wn,zeta,poles] = damp(Ga);

% calculate omega and zeta for second order TF
% wn_calc=sqrt(DEN(3))
% zeta_calc=DEN(2)/(2*wn_calc)
% zeta_calc;
%% Bode plots
% Bode plot of the frequency response data
% Bode plot of the estimated TF from frequency response data 
% Bode plot of the true TF (for test case)
figure()
%% Bode plot of the frequency response data
H_dB = squeeze(20*log10(mag_FR));
% w_lim = [w_min w_max];
w_lim = [5 30];
subplot(3,1,1);
semilogx(w_FR,H_dB,'DisplayName','Frequency Response Data', 'LineWidth',1.5)
xlim(w_lim)
ylabel('Magnitude (dB)');
legend(Location="best")
hold on

subplot(3,1,2);
semilogx(w_FR, phase_FR,'DisplayName','Frequency Response Data','LineWidth',1.5);
xlim(w_lim)
ylabel('Phase (deg)');
legend(Location="best")
hold on

subplot(3,1,3);
semilogx(w_FR, Cxy,'LineWidth',1.5);
xlim(w_lim)
xlabel('Frequency (rad/sec)');
ylabel('Coherence');
hold on

%% Bode plot of the estimated TF from frequency response data 
[mag_est, phase_est, wout_est] = bode(sys_est);
H_dB_est = squeeze(20*log10(mag_est));
phase_est = squeeze(phase_est);

subplot(3,1,1);
semilogx(wout_est,H_dB_est,'DisplayName','Estimated TF','LineWidth',1.5)
xlim(w_lim)
ylabel('Magnitude (dB)');
legend(Location="best")

subplot(3,1,2);
semilogx(wout_est, phase_est, 'DisplayName', 'Estimated TF','LineWidth',1.5);
xlim(w_lim)
ylabel('Phase (deg)');
legend (Location="best")

%% Bode plot of true bare airframe transfer function 
[mag_BA, phase_BA, wout_BA] = bode(sys_lon_plant);
H_dB_BA = squeeze(20*log10(mag_BA));
phase_BA = squeeze(phase_BA);

subplot(3,1,1);
semilogx(wout_BA,H_dB_BA,'--','DisplayName','True TF (Linearized)')
xlim(w_lim)
ylabel('Magnitude (dB)');
legend

subplot(3,1,2);
semilogx(wout_BA, phase_BA,'--', 'DisplayName', 'True TF (Linearized)');
xlim(w_lim)
ylabel('Phase (deg)');
legend
% 
% % sgtitle('Bode plot for a system with one pole in RHP')

%%  Get all axes and make them bold
allAxes = findall(gcf, 'Type', 'axes');
for k = 1:length(allAxes)
    set(allAxes(k), 'FontWeight', 'bold')
    set(get(allAxes(k), 'XLabel'), 'FontSize', 15)
    set(get(allAxes(k), 'YLabel'), 'FontSize', 15)
end

% Make sure the line width for all plots is 1.5
allLines = findall(gcf, 'Type', 'line');
for k = 1:length(allLines)
    set(allLines(k), 'LineWidth', 1.5)
end
fig = gcf;
fig.Position = [0 0 720*2 540*2];
imagename = [name, '.png'];
fullname = fullfile("SIDScripts", imagename);
sgtitle(titlename)
exportgraphics(fig, fullname,'Resolution',300)
