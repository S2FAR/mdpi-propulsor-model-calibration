% This script is meant to extract PWM and RPM mapping from the 5KG Thrust
% Stand Data

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
close all; clear; 
%%
%  plot data?
PLOT_DATA=1; % 1 for YES and 0 for NO

% import csv file
[filename, dataDir]= uigetfile({'*.*'},'Select the csv file','C:\Users\Pratibha\OneDrive - Oklahoma A and M System\Comer, Anthony''s files - Research\Propulsion Sandbox\Prop SysID Fittings\Fittings\Dr. Comer''s Class');

% extract the part before .csv in the file name
saveasname = extractBefore(filename, '.csv');
%%
 data=readtable([dataDir,filename]);
 data=table2array(data)
% data(isnan(data))=0;
% data=struct2array(data);
%%
% i_end=find(abs(data(:,2)-1800)<= 0.001, 1, 'last');
data=data(1:end,:);
pwm=data(:,2); % esc throttle in microseconds
time=data(:,1); % time in seconds >> rate 50hz
rpm=data(:,13);
fz=data(:,10);
torque=data(:,9);

pwm_rpm=[pwm rpm];
 % save ("AutoTest_16x55MR_20260331_1000_1800_staircase_Test1","pwm","rpm")
% save (saveasname,"pwm","rpm")
% save ([dataDir,saveasname],"pwm","rpm")
save([dataDir,saveasname],"time","rpm","pwm","fz",'torque');
   
%% plot data
if PLOT_DATA==1
% pwm vs time
figure('Name','PWM_vs_time')
plot(time,pwm,"Color",[0 0 0],'LineWidth',2);
xlabel Time(s)
ylabel('PWM Signal(\mus)')  
grid on; grid minor;
ylim([900 2000]);

figure('Name','RPM_vs_time')
plot(time,rpm,'LineWidth',2);
xlabel Time(s)
ylabel('RPM')  
ylim([-200 9000]);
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
ylim([900 2000]);
yyaxis right

plot(time, rpm,'LineWidth',2)
ylabel('RPM')
ylim([-200 9000]);
grid on;
grid minor
xlabel('Time (s)')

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
end