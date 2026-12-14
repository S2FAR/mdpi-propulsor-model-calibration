function [J,Constraints,X,Outputs] = CalcFit(X,Order,FitRange,Truth_MdB,Truth_Phase,PlotMode)
%% File Information
% CalcFit - EMF controller feed-forward fitting objective calculator
%
% DESCRIPTION: 
%   This is a vehicle-independent explicit model-following fitting function
%   used to determine the FF LOES tranfer function for the specified axis
%   based on the desired TF order (see Tischler's book)
%
%   References: 
%    [1] Comer, A. and Chakraborty, I., “Full Envelope Flight Control
%    System Design and Optimization for a Tilt-Wing Aircraft,” Journal of
%    the American Helicopter Society, Fast-track Article, March 13, 2024,
%    DOI: 10.4050/JAHS.69.032003
%
%    [2] Comer et al., "Flight Testing of Explicit Model-Following 
%    Trajectory Control System for Lift-Plus-Cruise and Tilt-Wing 
%    Configurations," Vertical Flight Society, Forum 80, May 7-9, Montreal,
%    Canada, DOI: 10.4050/F-0080-2024-1306
%
% WRITTEN BY:
%   Anthony M. Comer
%   Oklahoma State University
%   Email: anthony.m.comer@okstate.edu
%
% HISTORY:
%   10 JUN 2024 - created and debugged, AMC
%   27 FEB 2026 - revisited, AMC
%
% ***FOR INTERNAL OSU USE ONLY***
%
%% Initializations
J = 0;
Constraints = [];
Outputs = [];

%% Fit Order Determination

% fit based on the fitting order
if Order == 1
    tau = X(1);

    % K=X(2); %added - PB
    % a = X(1);
    % b = X(2);

    % form the LOES tf
    N_LOES = [1];

    % N_LOES = [K]; %added - PB
    % N_LOES = [a]; %added - PB
    % D_LOES = [1 b];%added - PB

    D_LOES = [tau,1];
    LOES = tf(N_LOES,D_LOES);
    LOES_c = LOES;

    % Outputs.M_ux = tau;
    Outputs.tau = tau;
    Outputs.wn = 0;
    Outputs.zeta = 0;
    Outputs.LOES = LOES;
    Outputs.LOES_c = LOES_c;

    % Outputs.K=K; % added - PB
    % Outputs.a = a; % added - PB
    % Outputs.b = b; % added - PB
end

if Order == 2
    wn = X(1);
    z = X(2);

    % form LOES tf
    N_LOES = [wn^2];
    D_LOES = [1,2*z*wn,wn^2];
    LOES = tf(N_LOES,D_LOES);
    LOES_c = LOES;

    Outputs.tau = 0;
    Outputs.wn = wn;
    Outputs.zeta = z;
    Outputs.LOES = LOES;
    Outputs.LOES_c = LOES_c;

end

if Order == 3
    Mu_x = X(1);
    Mx = X(2);

    % form the LOES tf
    N_LOES = [Mu_x];
    D_LOES = [1,Mx];
    LOES = tf(N_LOES,D_LOES);

    % actuator dynamics
    wn_a = 32;
    z_a = 0.8;
    G_act = tf([wn_a^2],[1 2*z_a*wn_a wn_a^2]);
    
    % sensor dynamics
    wc_s = 40*(2*pi);
    G_sens = tf([wc_s],[1 wc_s]);

    % add sensor and actuator dynamics
    LOES_c = LOES*G_act*G_sens;

    Outputs.Mu_x = Mu_x;
    Outputs.Mx = Mx;
    Outputs.tau = 0;
    Outputs.wn = 0;
    Outputs.zeta = 0;
    Outputs.LOES = LOES;
    Outputs.LOES_c = LOES_c;
end

%% Compare the Truth vs LOES

% generate the LOES outputs for fitting check
[mag_LOES(:,1),LOES_Phase(:,1)] = bode(LOES_c,FitRange);
% convert to mag [dB]
LOES_MdB = 20*log10(mag_LOES);

% send these as outputs
Outputs.FitRange = FitRange;
Outputs.Truth_MdB = Truth_MdB;
Outputs.Truth_Phase = Truth_Phase;
Outputs.LOES_MdB = LOES_MdB;
Outputs.LOES_Phase = LOES_Phase;

% form the objective function (Tischler)
J = 20/length(LOES_MdB)*sum((Truth_MdB - LOES_MdB).^2 + 0.01745*(Truth_Phase - LOES_Phase).^2);
Outputs.J_LOES = J;
Outputs.Accuracy = 'Unacceptable';

if J <= 200
    Outputs.Accuracy = 'Minimum Viable';
end
if J <= 100
    Outputs.Accuracy = 'Acceptable';
end
if J <= 50
    Outputs.Accuracy = 'Indistinguishable';
end
if J <= 10
    Outputs.Accuracy = 'Desirable';
end

if PlotMode == 1
    subplot(2,1,1)
    semilogx(FitRange,Truth_MdB,'LineWidth',1.5)
    hold on, grid on
    semilogx(FitRange,LOES_MdB,'Color','r','LineStyle','--','LineWidth',3)
    legend('Truth','Fit')
    ylabel('Magnitude (dB)')
    ylim([-12,3])

    subplot(2,1,2)
    semilogx(FitRange,Truth_Phase,'LineWidth',1.5);
    hold on, grid on
    semilogx(FitRange,LOES_Phase,'Color','r','LineStyle','--','LineWidth',3)
    legend('Truth','Fit')
    ylim([-135,45])
     ylabel('Phase (deg)')
    drawnow;
end

if PlotMode == 2
    subplot(2,1,1)
    semilogx(FitRange,Truth_MdB,'LineWidth',1.5)
    hold on, grid on
    semilogx(FitRange,LOES_MdB,'Color','r','LineStyle','--','LineWidth',3)
    legend('Truth','Fit')
    ylabel('Magnitude (dB)')
    % ylim([-12,3])

    subplot(2,1,2)
    semilogx(FitRange,Truth_Phase,'LineWidth',1.5);
    hold on, grid on
    semilogx(FitRange,LOES_Phase,'Color','r','LineStyle','--','LineWidth',3)
    legend('Truth','Fit')
    % ylim([-135,45])
     ylabel('Phase (deg)')
    drawnow;
end

end