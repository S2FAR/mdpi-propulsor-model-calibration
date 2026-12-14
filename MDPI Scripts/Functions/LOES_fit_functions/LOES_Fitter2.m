function [SolnTbl,FitData] = LOES_Fitter2(MagdB_truth,phase_truth,Settings,ID)
%% File Information
% LOES_Fitter - EMF controller feed-forward fitting function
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
%% Unpack Incoming Settings
FitRange = Settings.FitRange; % fitting range [wn_min,wn_max]
Order = Settings.Order; % determines the order of the fit

% initial guesses (just in case)
wn = 20;
z = 0.9;
tau = 0.2;
Mu_x = 30;
Mx = 1;

%% Fitting Problem Setup

% based on the TF order desired, the fit will be a function of three
% possible orders:

% G(LOES) = 1 / [(tau*s + 1)] --> first order fit model
if Order == 1
    tau = tau;
    X0 = [tau];
    % X0 = [tau; K]; % added - PB
    % X0 = [a; b];   %added - PB

    % aBounds = [0.01, 1000]; % added - PB
    % bBounds = [0.01, 100]; % added - PB

    % form bounds for optimizer
    tauBounds = [0.01,2];
    LB = [tauBounds(1)];
    UB = [tauBounds(2)];


    % LB = [tauBounds(1); KBounds(1)]; % addded- PB
    % UB = [tauBounds(2); KBounds(2)]; % addded- PB
    
    % aBounds = [0.01, 1000]; % addded- PB
    % bBounds = [0.01, 100];% addded- PB
    % LB = [aBounds(1); bBounds(1)]; % addded- PB
    % UB = [aBounds(2); bBounds(2)]; % addded- PB

end

% G(LOES) = [wn^2] / [(s^2 + 2*z*wn*s + wn^2)]
if Order == 2
    % wn = wn;
    % z = z;
    X0 = [wn;z];

    % form bounds for optimizer
    wnBounds = [2,35];
    zBounds = [0.8,3];


    LB = [wnBounds(1);zBounds(1)];
    UB = [wnBounds(2);zBounds(2)];
    % LB = [wnBounds(1); zBounds(1); KBounds(1)];
    % UB = [wnBounds(2); zBounds(2); KBounds(2)];


end

% G(LOES) = [Mu_x] / [(s + Mx)]
% this has actuator TF and sensor TF in the fit
if Order == 3
    % wn = wn;
    % z = z;
    X0 = [Mu_x;Mx];

    % form bounds for optimizer
    MuBounds = [2,500];
    MxBounds = [0.1,10];


    LB = [MuBounds(1);MxBounds(1)];
    UB = [MuBounds(2);MxBounds(2)];
    % LB = [wnBounds(1); zBounds(1); KBounds(1)];
    % UB = [wnBounds(2); zBounds(2); KBounds(2)];

end

%% Optimization Problem Setup

% create the function handle for the residual calculator (to be minimized)
FUN = @(X)CalcFit(X,Order,FitRange,MagdB_truth,phase_truth,0);
NONLCON = [];

options = optimoptions('fmincon','Algorithm','sqp','Display','off');

% X = fmincon(FUN,X0,A,B,Aeq,Beq,LB,UB,NONLCON)
[X_Fit,FVAL,EXITFLAG,OUTPUT] = fmincon(FUN,X0,[],[],[],[],LB,UB,NONLCON,options);

fprintf('sqp...')

if EXITFLAG < 0
    options = optimoptions('fmincon','Algorithm','active-set','Display','off');

    % X = fmincon(FUN,X0,A,B,Aeq,Beq,LB,UB,NONLCON)
    [X_Fit,FVAL,EXITFLAG,OUTPUT] = fmincon(FUN,X0,[],[],[],[],LB,UB,NONLCON,options);

    fprintf('active-set...')
end

if EXITFLAG < 0
    options = optimoptions('fmincon','Algorithm','interior-point','Display','off');

    % X = fmincon(FUN,X0,A,B,Aeq,Beq,LB,UB,NONLCON)
    [X_Fit,FVAL,EXITFLAG,OUTPUT] = fmincon(FUN,X0,[],[],[],[],LB,UB,NONLCON,options);

    fprintf('interior-point...')
end

if EXITFLAG < 0
    warning('LOES Fit Failed...')
end

fprintf('J = %0.6f\n',FVAL)

%% Output Plotting

if Settings.SavePlots == 1
    % form the outputs for later use
    [J,~,~,Outputs] = CalcFit(X_Fit,Order,FitRange,MagdB_truth,phase_truth,2);
    FIG = sprintf('Fittings/LOES_FIT_%s',ID);
    savefig(FIG)
    
    % close

else
    % grab the outputs from successful fit
    [J,~,~,Outputs] = CalcFit(X_Fit,Order,FitRange,MagdB_truth,phase_truth,0);
end

%% Output Cleanup

% fit performance outputs
FitData = table();
FitData.J_LOES = J;
FitData.Order = Order;
FitData.FitRange = [FitRange(1),FitRange(end)];
FitData.G_LOES = Outputs.LOES;
FitData.Accuracy = Outputs.Accuracy;
FitData.G_LOES_c = Outputs.LOES_c;

% fit result outputs
SolnTbl = table();
SolnTbl.tau = Outputs.tau;
SolnTbl.wn = Outputs.wn;
SolnTbl.zeta = Outputs.zeta;
% SolnTbl.Mu = Outputs.Mu_x;
% SolnTbl.Mx = Outputs.Mx;

end