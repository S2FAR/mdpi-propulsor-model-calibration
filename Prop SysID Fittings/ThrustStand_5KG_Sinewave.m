% This script is meant to extract PWM and RPM mapping from the 5KG Thrust
% Stand Data

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
close all; clear; clc; 
%  plot data?
PLOT_DATA=1; % 1 for YES and 0 for NO

% import csv file
[filename, pathname]= uigetfile({'*.*'},'Select the csv file');
% extract the part before .csv in the file name
saveasname = extractBefore(filename, '.csv');
%%
 data=readtable([pathname,filename]);
data1=table2array(data);
 data1(isnan(data1))=0;
% idx = find(data1(:,2) == 1400,1,'first');
idx = find(abs(data1(:,2) - 1750) <= 1, 1, 'first'); % find the first 1400

% idx = find(abs(data1(:,2) - 1400) <= 0.001, 1, 'first'); % find the first 1400
data=data1(idx:end,:); 
%%
idxend=find(abs(data(:,2) - 1000) <= 1, 1, 'first');
data=data(1:idxend-1,:); 
% data=struct2array(data);
% data=data(1:end-164,:); 

%%

data(:,1)=data(:,1)-data(1,1);
time=data(:,1)-data(1,1); % time in seconds >> rate 50hz
% i_end=find(abs(data(:,2)-1300)<= 0.001, 1, 'last');
% data=data(1:i_end,:);
pwm=data(:,2); % esc throttle in microseconds

rpm=data(:,13);
fz=data(:,10);
torque=data(:,9);

pwm_rpm=[pwm rpm];

%%
 % save ("AutoTest_16x55MR_20260331_1000_1800_staircase_Test1","pwm","rpm")
% save (saveasname,"pwm","rpm")
% save ([pathname,saveasname],"pwm","rpm")
% save([pathname,saveasname],"time","rpm","pwm","fz",'torque');
   
%%  Get omega from min and max time
% A = Sweep_Param(1);
% w_min = Sweep_Param(2);
% w_max = Sweep_Param(3);
% T_rec = Sweep_Param(4);
% Sweep_Param = [100, 0.05, 20.0, time(end)-time(1)];
% Sweep_Param = [50, 1, 60, 180];
Sweep_Param = [50, 1, 60, time(end)-time(1)];

Sweep_Switch = 1;
PW_mid = 1750;
% dt = 0.02;  % 1/dt Hz update rate
theta_t = 0.0;
% t=0:dt:Sweep_Param(4);
t=time;
[sweep, w, t, TBI] = GenFreqSweep(Sweep_Switch, t, Sweep_Param, theta_t);
% plot(t,w);

data(:,8)=w;
% data(:,8)=[0; w];
% data(:,8)=w(idx:end);

omega=data(:,8);

%% save mat file
save([pathname,saveasname],"time","rpm","pwm","fz",'torque','omega');
% save(['matFiles/' test '.mat'],"rpm","pwm");
%% plot data
if PLOT_DATA ==1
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