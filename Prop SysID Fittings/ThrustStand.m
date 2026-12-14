 clear; clc ; close all;

%% Select to display data
PLOTData =1;
stepResponse =0;
%% Import the CSV file

[filename, pathname]= uigetfile({'*.*'});
saveasname = extractBefore(filename, '.csv');

%%
data=tdfread([pathname,filename]);
data=struct2array(data);
% data=readtable([pathname,filename]); % read data
% data=table2array(data);
i_end=find(abs(data(:,2)-1800)<= 0.001, 1, 'last');
data=data(1:i_end,:);

pwm=data(:,2); % esc throttle in microseconds
time=data(:,1); % time in seconds >> rate 50hz
rpm=data(:,5);
fz=data(:,3);
torque=data(:,4);

pwm_rpm=[pwm rpm];

 % save ("AutoTest_16x55MR_20260331_1000_1800_staircase_Test1","pwm","rpm")
% save (saveasname,"pwm","rpm")
 % save ([pathname,saveasname],"pwm","rpm","fz","torque","time");

%% normalize step data: Method 1
if stepResponse == 1
% Detect PWM step changes with threshold 
threshold = 5;  % minimum PWM change to count as a step
step_idx   = find(abs(diff(pwm)) > threshold);
step_times = [time(1); time(step_idx+1); time(end)];  % include start & end

% Fixed time grid for normalization ---
t_fixed = 0:0.01:5;   % resample each step to 5s window, 0.01s step
all_responses = [];   % store normalized responses

% Process each step segment (skip the first baseline) 
% figure;
for k = 2:length(step_times)-1   % start from 2 instead of 1
    % Extract segment for this step 
    seg_mask = time >= step_times(k) & time < step_times(k+1);
    t_seg    = time(seg_mask);
    rpm_seg  = rpm(seg_mask);

    if isempty(t_seg)
        continue; % skip empty segments
    end

    %  Shift time to start at 0
    t_rel = t_seg - t_seg(1);

    % Normalize RPM 
    rpm0 = rpm_seg(1);  % initial RPM
    if length(rpm_seg) > 20
        rpm_inf = mean(rpm_seg(end-20:end)); % steady-state approx
    else
        rpm_inf = rpm_seg(end); % fallback
    end

    den = rpm_inf - rpm0; % denominator
    % fprintf('Step %d: rpm0=%.2f, rpm_inf=%.2f, den=%.4f\n', ...
    %         k-1, rpm0, rpm_inf, den);

    if abs(den) < 1e-3
        % warning('Step %d: negligible RPM change, skipping normalization', k-1);
        rpm_norm = nan(size(rpm_seg));
    else
        rpm_norm = (rpm_seg - rpm0) / den;  % scale 0 → 1
    end

    %  Resample onto fixed grid 
    rpm_fixed = interp1(t_rel, rpm_norm, t_fixed, 'linear', 'extrap');
    all_responses = [all_responses; rpm_fixed];

    % % --- Debug plot: raw vs normalized ---
    % subplot(length(step_times)-2, 2, 2*(k-1)-1);
    % plot(t_rel, rpm_seg, 'b', 'LineWidth', 1.2);
    % xlabel('Time (s)'); ylabel('RPM');
    % title(['Step ' num2str(k-1) ' Raw']);
    % 
    % subplot(length(step_times)-2, 2, 2*(k-1));
    % plot(t_rel, rpm_norm, 'r', 'LineWidth', 1.2);
    % xlabel('Time (s)'); ylabel('Normalized RPM');
    % title(['Step ' num2str(k-1) ' Normalized']);
end

% Final overlay plot of all step responses 
figure;
plot(t_fixed, all_responses', 'LineWidth', 1.5);
xlabel('Time (s)');
ylabel('Normalized RPM');
title('Normalized Step Responses');
legend('Step1','Step2', 'Step3','Step4')
grid on;


%% normalize step data: Method 2

 % PARAMETERS ---
fixed_duration = 5; % seconds after each step to analyze
fs = 1 / mean(diff(time)); % Sampling frequency [Hz]
window_samples = round(fixed_duration * fs);

% --- STEP DETECTION ---
dpwm = [0; diff(pwm)];
step_indices = find(dpwm ~= 0); % Indices where PWM changes

% --- SEGMENT EXTRACTION ---
rpm_segments = cell(length(step_indices), 1);
for i = 1:length(step_indices)
    idx_start = step_indices(i);
    idx_end = min(idx_start + window_samples - 1, length(rpm));
    rpm_segments{i} = rpm(idx_start:idx_end);
end

% --- NORMALIZATION ---
t_norm = linspace(0, 1, window_samples); % Normalized time axis
rpm_norm = cell(size(rpm_segments));
for i = 1:length(rpm_segments)
    r = rpm_segments{i};
    r0 = r(1); rf = r(end);
    if rf ~= r0
        rpm_norm{i} = (r - r0) / (rf - r0); % Normalize to [0, 1]
    else
        rpm_norm{i} = zeros(size(r)); % Flat response
    end
end

% --- PLOTTING ---
figure; hold on;
for i = 1:length(rpm_norm)
    plot(t_norm, rpm_norm{i}, 'DisplayName', sprintf('Step %d', i));
end
xlabel('Normalized Time'); ylabel('Normalized RPM');
title('Normalized RPM Response to PWM Steps');
legend('show'); grid on;
end
%% plot data
if PLOTData == 1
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