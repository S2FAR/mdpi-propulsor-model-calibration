close all; clear; clc;

%% User input
% Select whether to plot the processed data or not.
% PlotData = 0 : Do not generate plots.
% PlotData = 1 : Generate the plots.
PlotData=0; % Enter 1 for plotting data

% Select the type of experimental input data.
% 1 = Staircase/Step Data
%     The PWM command is increased in discrete steps during the experiment.
%
% 2 = SYS ID/Sinewave Data
%     The PWM command is varied using a frequency-sweep sinewave signal.
%     For this case, the instantaneous excitation frequency (omega) is also
%     reconstructed using GenFreqSweep.
DataType = 2;

% DataType = 1:
%     PWMinfo = maximum PWM value used during the Staircase/Step test.
%     The data are cropped at the LAST occurrence of this PWM value.
%
% DataType = 2:
%     PWMinfo = midpoint PWM value about which the SYS ID sinewave
%     excitation was performed.
%     The data are cropped beginning at the FIRST occurrence of this value.
PWMinfo = 1650;

%% Import csv file
[filename, pathname]= uigetfile({'*.*'},'Select the csv file with Staircase/Frequency Sweep Data');
saveasname = extractBefore(filename, '.csv'); % This is the name with which the file will be saved

%% Read Data from csv file
% Read the selected CSV file into MATLAB as a table.
data1=readtable([pathname,filename]); % read data
data1=table2array(data1);

if DataType ==1
% ----------------- STAIRCASE ----------------------------    
% Crop the data beyond the max. PWM for the staircase data
idx=find(abs(data1(:,2)-PWMinfo)<= 0.001, 1, 'last'); % find the index of the max PWM
% idx=find(abs(data1(:,13)-PWMinfo)<= 0.001, 1, 'last'); % SERVO CHANNEL USED!!!!


% Keep all rows from the beginning of the recording through the identified maximum-PWM location.
data=data1(1:idx,:);

else
% ----------------- SINEWAVE ----------------------------    
% Crop the data before the first mid PWM value for the sysID data
idx = find(abs(data1(:,2) - PWMinfo) <= 1, 1, 'first'); % find the index of the first mid PWM value

% Keep the data beginning at the identified midpoint-PWM location through the end of the recording.
data=data1(idx:end,:); 
end

% adjust time from this new index
% data(:,1)=data(:,1)-data(1,1);
time=data(:,1)-data(1,1); % time, seconds, Should be >> rate 50Hz
pwm=data(:,2); % esc throttle, microseconds
% pwm=data(:,13); % SERVO CHANNEL USED!!!!
current=data(:,6);
rpm=data(:,7); % RPM
fz= -1 .* data(:,3); % Thrust, N
torque= -1 .* data(:,4); % Torque, Nm
Vbatt = data(:, 5);

if DataType ==1
save ([pathname,saveasname],"time","pwm","rpm","fz","torque", "Vbatt",'current');

elseif DataType == 2
%%  Map Omega from time history
% Sweep_Param = [A, w_min, w_max, T_rec];
% A = Sweep_Param(1); Amplitude of the PWM Sinewave,  [microsceonds], 
% w_min = Sweep_Param(2); Min. angular frequency of the frequency sweep, [rad/s]
% w_max = Sweep_Param(3); Max. angular frequency of the frequency sweep , [rad/s]
% T_rec = Sweep_Param(4); % Total Duration of the frequency sweep, secs


% Reference:
% Sweep_Param = [100, 0.05, 20.0, time(end)-time(1)];
% Sweep_Param = [25, 0.05, 20.0, 120];
% Sweep_Param = [50, 0.05, 30.0, 180];

Sweep_Param = [50, 0.05, 30.0, time(end)-time(1)];

% Switch passed to GenFreqSweep to define the desired sweep behavior.
Sweep_Switch = 1;

% dt = 0.01;  % 1/dt Hz update rate
% % dt = 0.02;  % 1/dt Hz update rate 
% t=0:dt:Sweep_Param(4);
t=time;

% Initial phase angle used by the frequency-sweep generator.
theta_t = 0.0;

% theta_t=theta_t+TBI
% PWM_mid = 1500; 
PWM_mid = PWMinfo;


% Reconstruct the sine-frequency sweep using the same time history and
% sweep parameters used during the experiment.
% Outputs:
% sweep = reconstructed sweep signal
% w     = instantaneous sweep angular frequency
% t     = time vector
% TBI   = additional sweep-related output returned by GenFreqSweep
[sweep, w, t, TBI] = GenFreqSweep(Sweep_Switch, t, Sweep_Param, theta_t);

% NOTE: Only omega is required from GenFreqSweep. Since the experimental
% data are post-processed rather than acquired in real time, no variables
% need to be updated iteratively.

% Store the instantaneous angular frequency in column 8 of the cropped data
data(:,8)=w;
omega=data(:,8);

% Save the data in mat file
save([pathname,saveasname],"time","rpm","pwm","fz",'torque','omega',"Vbatt",'current');
end

%% plot data
if PlotData ==1
% pwm vs time
figure('Name','PWM_vs_time')
plot(time,pwm,"Color",[0 0 0],'LineWidth',2);
xlabel Time(s)
ylabel('PWM Signal(\mus)')  
grid on; grid minor;
ylim([1250 1550]);
xlim([0 65]);

figure('Name','RPM_vs_time')
plot(time,rpm,'LineWidth',2);
xlabel Time(s)
ylabel('RPM')  
ylim([950 6000]);
xlim([0 65]);
grid on; grid minor

figure('Name','PWM vs RPM')
plot(pwm,rpm,'LineWidth',2);
xlabel('PWM Signal(\mu s)')
ylabel('RPM') 
ylim([-200 9000]);
grid on 
grid minor

figure
yyaxis left
plot(time, pwm,'LineWidth',2)
ylabel('PWM Signal(\mus)')
ylim([1250 1550]);

yyaxis right
plot(time, rpm,'LineWidth',2)
ylabel('RPM')
ylim([3000 6000]);
grid on;
grid minor
xlabel('Time (s)')
xlim([0 65]);
legend('PWM','RPM')

figure('Name','Forces')
plot(rpm,fz,"Color",[0 0 0],'LineWidth',2);
xlabel RPM
ylabel('Force(N)')  
grid on; grid minor;
% ylim([900 2000]);

figure('Name','Torque')
plot(rpm,torque,"Color",[0 0 0],'LineWidth',2);
xlabel ('RPM')
ylabel('Torque(Nm)')  
grid on; grid minor;

% figure('Name','Normal RPM')
% plot(time1,rpm_normalised,"Color",[0 0 0],'LineWidth',2);
% xlabel ('Time')
% ylabel('Normalized RPM(Nm)')  
% grid on; grid minor
end