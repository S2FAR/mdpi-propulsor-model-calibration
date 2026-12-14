function [Lon,Lat,Dir] = EMF_LOES_Function(T,LinModel,Settings)


%% Unpack Incoming Settings
n = Settings.nPoints;                        % number of points to consider during fitting

VX_Long = Settings.LongCmdModelVXover;              % longitudinal speed threshold above which to switch from 1st order to 2nd order LOES
VX_Dir = Settings.DirCmdModelVXover;                % directional speed threshold above which to switch from 1st order to 2nd order LOES
VX_Lat = Settings.LatCmdModelVXover;                % lateral speed threshold above which to switch from 2nd order to 1st order LOES

%% Initializations (Common Elements)

% initializations
zeta = 0;
wn = 0;
Tth2 = 1;
LOESBlend = 0;

% longitudinal initializations
M_ulon = 1;
Mq = 0;

% directional initializations
N_udir = 1;
Nr = 0;

% create longitudinal BG matrix
BG_Lon = LinModel.Blong*LinModel.G;
% create lateral BG matrix
BG_Lat = LinModel.Blat*LinModel.G;

%% Longitudinal LOES Fitting

w_min = log10(Settings.w_range_lon(1));      % LOES fit minimum frequency to consider
w_max = log10(Settings.w_range_lon(2));      % LOES fit maximum frequency to consider

wn_cm = Settings.LongCmdModelNatFreq;       % longitudinal command model natural frequency target
zeta_cm = Settings.LongCmdModelDR;          % longitudinal command model damping ratio target

% above crossover speed, enable 2nd order fitting
if T.KEAS >= VX_Long
    LOESBlend = 1;
end

% inverse model identification
% ulon_ff = (qdot_cm - Mq q_cm)/M_ulon
dMdq = LinModel.Along(3,3); % grab Mq
dMdu = BG_Lon(3,2);         % grab M_ulon

% grab the required A and B matrices
A = LinModel.Along;
B = BG_Lon;

StateIndex = 3;                 % pitch rate, q
ControlIndex = 2;               % normalized control u_lon
FreqRange = logspace(w_min,w_max,n);  % [0.1:10];

% below crossover speed
if T.KEAS < VX_Long

    TFOrder = 1;
    Settings.ConsiderPhaseError = 1;
    [Details,LongPlotData] = LowOrderLOESFit(A, B, FreqRange, StateIndex, ControlIndex, TFOrder, Settings);
    M_ulon = Details.Mu;
    Mq = Details.Mq;

end

% above crossover speed
if T.KEAS >= VX_Long

    TFOrder = 2;
    Settings.ConsiderPhaseError = 1;
    Settings.wn0 = Settings.ShortPeriod_NatFreq;
    Settings.zeta0 = Settings.ShortPeriod_Zeta;
    [Details,LongPlotData] = LowOrderLOESFit(A, B, FreqRange, StateIndex, ControlIndex, TFOrder, Settings);

    M_ulon = Details.Mu;
    zeta = Details.zeta;
    wn = Details.wn;
    Tth2 = Details.Tth2;

end

% save the longitudinal data for future plotting
save(sprintf('BLTF/Pitch_Data_%0.0f_KEAS',T.KEAS),'LongPlotData')


% save plot
if Settings.SaveFigs
    FIGNAME = sprintf('BLTF/PitchLOES_%0.0f_KEAS',T.KEAS);
    savefig(FIGNAME)
end
close all

% LONGITUDINAL OUTPUTS TABLE ELEMENTS
% 1. % wn, cmd model
% 2. % zeta, cmd model
% 3. % Mq, inverse model
% 4. % M_ulon, inverse model
% 5. % zeta, 2nd order inverse model 
% 6. % wn, 2nd order inverse model
% 7. % Tth2, 2nd order inverse model
% 8. % blend variable

Lon = table();
Lon.Case = T.Case;
Lon.KEAS = T.KEAS;
Lon.J_LOES = Details.J_LOES;
Lon.TFOrder = TFOrder;
Lon.wn_cm = wn_cm;
Lon.zeta_cm = zeta_cm;
Lon.Mq = Mq;
Lon.dMdq = dMdq;
Lon.M_ulon = M_ulon;
Lon.dMdu = dMdu;
Lon.zeta = zeta;
Lon.wn = wn;
Lon.Tth2 = Tth2;
Lon.kappa = LOESBlend;


%% Lateral LOES Fitting

w_min = log10(Settings.w_range_lat(1));      % LOES fit minimum frequency to consider
w_max = log10(Settings.w_range_lat(2));      % LOES fit maximum frequency to consider

wn_cm = Settings.LatCmdModelNatFreq;       % longitudinal command model natural frequency target
zeta_cm = Settings.LatCmdModelDR;          % longitudinal command model damping ratio target

% inverse model identification
% ulat_ff = (pdot_cm - Lp p_cm)/L_ulat
dLdp = LinModel.Alat(2,2);  % grab Lp
dL_dulat = BG_Lat(2,1);     % grab L_ulat
dL_dudir = BG_Lat(2,3);     % grab L_udir
K_yr = - dL_dudir/dL_dulat; % feed-forward decoupling gain


A = LinModel.Alat;
B = BG_Lat;

StateIndex = 2;                 % roll rate, p
ControlIndex = 1;               % normalized control u_lat
FreqRange = logspace(w_min,w_max,n);  % [0.1:10];

% above crossover speed
if T.KEAS >= VX_Lat

    TFOrder = 1;
    Settings.ConsiderPhaseError = 1;
    Settings.X0 = [dL_dulat, dLdp];
    [Details,LatPlotData] = LowOrderLOESFit(A, B, FreqRange, StateIndex, ControlIndex, TFOrder, Settings);
    L_ulat = Details.Mu;
    Lp = Details.Mq;

end

% below crossover speed
if T.KEAS < VX_Lat

    TFOrder = 2;
    Settings.ConsiderPhaseError = 1;
    Settings.X0 = [dL_dulat,0.2,10,0];
    [Details,LatPlotData] = LowOrderLOESFit(A, B, FreqRange, StateIndex, ControlIndex, TFOrder, Settings);

    L_ulat = Details.Mu;
    Lp = 0;
    zeta = Details.zeta;
    wn = Details.wn;
    Tth2 = Details.Tth2;   

end

% save the lateral data for future plotting
save(sprintf('BLTF/Roll_Data_%0.0f_KEAS',T.KEAS),'LatPlotData')

% % generate LOES transfer function
% TFOrder = 1;
% Settings.ConsiderPhaseError = 1;
% Settings.X0 = [dL_dulat, dLdp];
% [Details] = LowOrderLOESFit(A, B, FreqRange, StateIndex, ControlIndex, TFOrder, Settings);
% 
% % grab LOES parameters
% L_ulat = Details.Mu;
% Lp = Details.Mq;


Lat = table();
Lat.Case = T.Case;
Lat.KEAS = T.KEAS;
Lat.J_LOES = Details.J_LOES;
Lat.TFOrder = TFOrder;
Lat.wn_cm = wn_cm;
Lat.zeta_cm = zeta_cm;
Lat.Lp = Lp;
Lat.dLdp = dLdp;
Lat.L_ulat = L_ulat;
Lat.dLdu = dL_dulat;
Lat.K_yr = K_yr;


% save(sprintf('Roll_LOES_%0.2f.mat',Settings.KEAS),'Details')

% save plot
if Settings.SaveFigs
    FIGNAME = sprintf('BLTF/RollLOES_%0.0f_KEAS',T.KEAS);
    savefig(FIGNAME)
end
close all


%% Directional LOES Fitting

w_min = log10(Settings.w_range_dir(1));      % LOES fit minimum frequency to consider
w_max = log10(Settings.w_range_dir(2));      % LOES fit maximum frequency to consider

wn_cm = Settings.DirCmdModelNatFreq; % command model natural frequency
zeta_cm = Settings.DirCmdModelDR; % command model time constant
LOESBlend = 0;

% above crossover speed, enable 2nd order fitting
if T.KEAS >= VX_Dir
    LOESBlend = 1;
end

% inverse model identification
% udir_ff = (rdot_cm - Nr r_cm)/N_udir
dNdr = LinModel.Alat(3,3);  % grab Nr
dN_dudir = BG_Lat(3,3);     % grab N_udir
dN_dulat = BG_Lat(3,1);     % grab N_ulat
K_ry = - dN_dulat/dN_dudir; % feed-forward decoupling gain

A = LinModel.Alat;
B = BG_Lat;

StateIndex = 3;                 % yaw rate, r
ControlIndex = 3;               % normalized control u_dir
FreqRange = logspace(w_min,w_max,n);  % [0.1:10];

% below crossover speed
if T.KEAS < VX_Dir

    TFType = 1;
    Settings.ConsiderPhaseError = 1;
    [Details,YawPlotData] = LowOrderLOESFit(A, B, FreqRange, StateIndex, ControlIndex, TFType, Settings);

    N_udir = Details.Mu;
    Nr = Details.Mq;
    zeta = 0;
    wn = 0;
    Tth2 = 1;

end

% above crossover speed
if T.KEAS >= VX_Dir

    TFType = 2;
    Settings.ConsiderPhaseError = 1;
    Settings.X0 = [dN_dudir,0.2,10,0];
    [Details,YawPlotData] = LowOrderLOESFit(A, B, FreqRange, StateIndex, ControlIndex, TFType, Settings);

    N_udir = Details.Mu;
    zeta = Details.zeta;
    wn = Details.wn;
    Tth2 = Details.Tth2;

end

% save the directional data for future plotting
save(sprintf('BLTF/Yaw_Data_%0.0f_KEAS',T.KEAS),'YawPlotData')


% save plot
if Settings.SaveFigs
    FIGNAME = sprintf('BLTF/YawLOES_%0.0f_KEAS',T.KEAS);
    savefig(FIGNAME)
end
close all


% Directional Table Outputs
Dir = table();
Dir.Case = T.Case;
Dir.KEAS = T.KEAS;
Dir.J_LOES = Details.J_LOES;
Dir.TFOrder = TFType;
Dir.wn_cm = wn_cm;
Dir.zeta_cm = zeta_cm;
Dir.Nr = Nr;
Dir.dNdr = dNdr;
Dir.N_udir = N_udir;
Dir.dNdu = dN_dudir;
Dir.zeta = zeta;
Dir.wn = wn;
Dir.Tth2 = Tth2;
Dir.kappa = LOESBlend;
Dir.K_ry = K_ry;


end