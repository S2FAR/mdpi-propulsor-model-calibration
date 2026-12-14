 clear; clc;close all;
%%  Get omega from min and max time
% A = Sweep_Param(1);
% w_min = Sweep_Param(2);
% w_max = Sweep_Param(3);
% T_rec = Sweep_Param(4);
Sweep_Param = [100, 0.05, 20.0, 100];
Sweep_Switch = 1;
PWM_mid = 1400;
dt = 0.01;  %200 Hz update rate
theta_t(1) = 0.0;
t=0:dt:Sweep_Param(4);
for i=1:length(t)
[sweep(i), w(i), t(i), TBI(i)] = GenFreqSweep(Sweep_Switch, t(i), Sweep_Param, theta_t(i));
theta_t(i+1)=theta_t(i)+TBI(i)*dt;
pwm_value(i)= PWM_mid+sweep(i);
end
t=t+0.01;
% r=20;
% % hold on;
% % plot(t,w);
% plot(t,pwm_value); hold on;
% plot(t(1:r:end),pwm_value(1:r:end))
% 
% T=table(t(1:r:end)',pwm_value(1:r:end)');
% writetable(T,'SineWave9.csv');
% 
% headers = {'Time (s)','Take Sample','Powetrain 1 ESC throttle-target (μ s)'};
% filename = 'SineWave10.csv';
% 
% % Write the headers first
% fid = fopen(filename, 'w');
% fprintf(fid, '%s,%s,%s', headers{:});
% fclose(fid);
% T2=[t(1:r:end)',zeros(length(t(1:r:end)),1),pwm_value(1:r:end)'];
% % Append the data
% writematrix(T2, filename, 'WriteMode', 'append');
%%
Sweep_Param = [0.2,0.1, 60, t(end)];
Sweep_Switch = 1;
PWM_mid = 0;
dt = 0.005;  %200 Hz update rate
theta_t(1) = 0.0;
% t=0:dt:Sweep_Param(4);
for i=1:length(t)
[sweep(i), w(i), time(i), TBI(i)] = GenFreqSweep(Sweep_Switch, t(i), Sweep_Param, theta_t(i));
theta_t(i+1)=theta_t(i)+TBI(i)*dt;
pwm_value(i)= PWM_mid+sweep(i);
end
% t=t+0.005;
w=w';