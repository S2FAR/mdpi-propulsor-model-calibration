sysid_data = load('MDPI_Test_Data\18_Sinewave_1750_unfiltered.mat', 'time', 'pwm', 'omega', 'Vbatt', 'rpm');

time = sysid_data.time;
throttle = (sysid_data.pwm - 1000) / 1000;
inputs(:, 1) = throttle;
inputs(:, 2) = sysid_data.Vbatt;

odefun = @(t,X) MotorRotor(t, X, K, Vehicle, inputs, time, Settings, Model);

[~, X_ode] = ode45(odefun, time, Model.X0);
RPM_sim = X_ode(:,1)*(30/pi);
% k = Settings.DelaySamples;
% RPM_sim(k+1:end) = RPM_sim(1:end-k);

throttle_stair = Model.Inputs(:,1);
RPM_sim_stair = Fit.RPM_simulated;

[throttle_ss, i] = unique(throttle_stair, 'last');
RPM_sim_ss = RPM_sim_stair(i);

rpm_command = interp1(throttle_ss, RPM_sim_ss, throttle, 'linear', 'extrap');

Ts = mean(diff(time));
fs = 1/Ts;
w_rad = sysid_data.omega;
f_hz = w_rad / (2*pi);

[Txy,f_hz] = tfestimate(rpm_command,RPM_sim,[],[],f_hz,fs,'Estimator','H1');

% divide out the 1 hz filter
% G_filter = tf(6.28, [1, 6.28]);
% 
% [mag_filter, phase_filter, w] = bode(G_filter, w_rad);
% 
% mag_filter_dB = squeeze(20*log10(abs(mag_filter)));
% phase_filter_deg = squeeze(phase_filter);

mag_dB = squeeze(20*log10(abs(Txy)));
phase_deg = rad2deg(angle(Txy));

% mag_dB = mag_dB - mag_filter_dB;
% phase_deg = phase_deg - phase_filter_deg;

%% Transfer Function Fitting
loes_settings = [];
ID = '___';

% first, determine the frequency range of interest for fitting (leave both
% empty if the user wants to see all data)
wn_min = 1; % starting frequency {rad/s}
wn_max = 12; % ending frequency {rad/s}

if ~isempty(wn_min) && ~isempty(wn_max)
    [~,i_start] = min(abs(w_rad - wn_min));
    [~,i_end] = min(abs(w_rad - wn_max));
    i_fit = i_start:i_end;

    loes_settings.FitRange = w_rad(i_fit);
    MagdB_truth = mag_dB(i_fit);
    phase_truth = phase_deg(i_fit);
else
    loes_settings.FitRange = w_rad;
    MagdB_truth = mag_dB;
    phase_truth = phase_deg;
end

% call the LOES TF fitting function which operates on the following settings:
% Settings.FitRange = [0,12]; % fitting range [wn_min,wn_max] {rad/s}
% Settings.FitRange = w_FR;   % fitting range [vector set] {rad/s}

% Note: if provided [wn_min,wn_max], the function will determine its own
% time step. If the user has a fitting frequency data set (e.g., w_FR), you
% should use that instead to ensure accurate results.

loes_settings.Order = 2; % determines the order of the fit

% Order = 1 | G(s) = 1 / (tau*s + 1)
% Order = 2 | G(s) = wn^2 / (s^2 + 2*z*wn*s + wn^2)

loes_settings.SavePlots = 1; % save plots (1/YES) or (0/NO)

% MagdB_truth - raw magnitude data {dB}
% phase_truth - raw phase data {deg}
% ID - identifier (string)

[SolnTbl,FitData] = LOES_Fitter2(MagdB_truth,phase_truth,loes_settings,ID);

%% plot data and fit

i = find(w_rad < 12, 1, 'last');

tl = tiledlayout(2, 1);
mag_ax = nexttile(tl);
grid(mag_ax, 'on');

sim_dp_clr = [0.00 0.4470 0.7410];
sim_loes_clr = [1 0 0];
true_loes_clr = [0 0 0];

semilogx(mag_ax, w_rad(1:i), mag_dB(1:i), 'LineWidth', 1.5, 'color', sim_dp_clr);

phase_ax = nexttile(tl);
grid(phase_ax, 'on');

semilogx(phase_ax, w_rad(1:i), phase_deg(1:i), 'LineWidth', 1.5, 'color', sim_dp_clr);

wn = SolnTbl.wn;
zeta = SolnTbl.zeta;

sys = tf(wn^2, [1 2*zeta*wn,wn^2]);

[mag_fit, phase_fit, w_fit] = bode(sys, w_rad);

mag_fit = squeeze(mag_fit);
mag_fit_dB = 20*log10(abs(mag_fit));
phase_fit = squeeze(phase_fit);

hold(mag_ax, 'on');
semilogx(mag_ax, w_fit(1:i), mag_fit_dB(1:i), '--', 'LineWidth', 3.5, 'color', sim_loes_clr);

hold(phase_ax, 'on');
semilogx(phase_ax, w_fit(1:i), phase_fit(1:i), '--', 'LineWidth', 3.5, 'color', sim_loes_clr);

% input the fit from the real system
% 12
% wn_true = 30.356;
% zeta_true = 1.14;

% 18
wn_true = 29.159;
zeta_true = 1.1729;

% split prop

% wn_true = 26.81;
% zeta_true = 2.02;

sys_real = tf(wn_true^2, [1, 2*wn_true*zeta_true, wn_true^2]);

[mag_real, phase_real, w_real] = bode(sys_real, w_rad);
mag_real = squeeze(mag_real);
mag_real_dB = 20*log10(abs(mag_real));
phase_real = squeeze(phase_real);

hold(mag_ax, 'on');
semilogx(mag_ax, w_real(1:i), mag_real_dB(1:i), '--', 'LineWidth', 3, 'color', true_loes_clr);
xlim(mag_ax, [0, max(w_rad(1:i))]);

hold(phase_ax, 'on');
semilogx(phase_ax, w_real(1:i), phase_real(1:i), '--', 'LineWidth', 3, 'color', true_loes_clr);
xlim(phase_ax, [0, max(w_rad(1:i))]);

highlight_range = [loes_settings.FitRange(1), loes_settings.FitRange(end)];
    axs = [mag_ax, phase_ax];

    for k = 1:numel(axs)
        xregion(axs(k), highlight_range(1), highlight_range(2), ...
            'FaceColor', [0.8, 0.8, 0.8], ...
            'FaceAlpha', 0.5, ...
            'EdgeColor', 'none',...
            'Layer','bottom', ...
            'HandleVisibility', 'off');
    end

ylabel(mag_ax, 'Magnitude (dB)');
% xlabel(mag_ax, '\omega (rad/s)');
ylabel(phase_ax, '\phi (deg)');
xlabel(phase_ax, '\omega (rad/s)');
legend('Sim Model', 'Sim LOES', 'Truth LOES', 'location', 'southwest');

set(mag_ax,'FontSize',24,'FontWeight','bold');
set(phase_ax,'FontSize',24,'FontWeight','bold');

%% tischler distinguishability
w_min = 1;
w_max = 12;
n = 20;
w_subrange = logspace(log10(w_min),log10(w_max),n);

% fit on subrange
[mag_fit_sub, phase_fit_sub, w_fit_sub] = bode(sys, w_subrange);

mag_fit_sub = squeeze(mag_fit_sub);
mag_fit_subrange_dB = 20*log10(abs(mag_fit_sub));
phase_fit_sub = squeeze(phase_fit_sub);

% real on subrange
[mag_real_sub, phase_real_sub, w_real] = bode(sys_real, w_subrange);
mag_real_sub = squeeze(mag_real_sub);
mag_real_sub_dB = 20*log10(abs(mag_real_sub));
phase_real_sub = squeeze(phase_real_sub);

J = 20/length(mag_fit_subrange_dB)*sum((mag_real_sub_dB - mag_fit_subrange_dB).^2 + 0.01745*(phase_real_sub - phase_fit_sub).^2);

Accuracy = 'Poor';

if J <= 200
    Accuracy = 'Minimum Viable';
end
if J <= 100
    Accuracy = 'Acceptable';
end
if J <= 50
    Accuracy = 'Indistinguishable';
end
if J <= 10
    Accuracy = 'Desirable';
end

result_str = sprintf('Simulated system LOES is %s', Accuracy);
disp(result_str);

loes_results.J = J;
loes_results.wn_sim = SolnTbl.wn;
loes_results.zeta_sim = SolnTbl.zeta;

loes_results.wn_true = wn_true;
loes_results.zeta_true = zeta_true

result_key = sprintf('MDPI_Results/%s_loes_results', ID);
save(result_key, 'loes_results');

%% Helper fns
function [Xdot, F_hub, Q_prop] = MotorRotor(t,X,K,Vehicle,inputs, time, Settings, Model)

omega = X(1);
Xi = X(2:8);
RPM = omega*(30/pi);
Inputs = interp1(time,inputs,t,'linear','extrap');
mu = Inputs(1);

V_batt = Inputs(2);

F_hub = zeros(3,1);
Q_prop = 0;
Xi_dot = zeros(7,1);

[F_hub,Q_hub,Xi_dot] = DynamicInflowModel(Model.States,Vehicle, Model.FltCon,RPM,[],Xi,Model.ip_deg,Model.spin_dir,Model.ph_hub, Model.th_hub,Model.r_props,-1,[]);
Xi_dot = max(-Settings.InflowRateLimit,min(Xi_dot,Settings.InflowRateLimit));
Q_prop = abs(Q_hub(3,1));       % resisting shaft-load torque magnitude [N*m]

[~,~,~,omega_dot] = MotorDynamics(mu,V_batt,K(2),Q_prop,Settings.MOI*K(1),Settings.Kt*K(4),Settings.Kt*K(5), Settings.R_ref*K(3),Settings.I_0*K(6),Settings.I_max,omega);
Xdot = [omega_dot;Xi_dot];

end