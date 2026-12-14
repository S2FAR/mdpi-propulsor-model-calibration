function [Details,PlotData] = LowOrderLOESFit(A,B,FreqRange,StateIndex,ControlIndex,TFType,Settings)


% measure sizes
[n,~] = size(A);
[~,m] = size(B);

Mu_0 = B(StateIndex,ControlIndex);
Mq_0 = A(StateIndex,StateIndex);

% create truth model transfer function
C = zeros(1,n); C(StateIndex) = 1;
D = zeros(1,m);

[num,den] = ss2tf(A, B, C, D, ControlIndex);
TruthTF = minreal(tf(num,den));

% get bode plot data for truth TF
[REFMAG,REFPHASE] = bode(TruthTF,FreqRange);
k = length(FreqRange);
REFMAG = reshape(REFMAG,k,1,1);
REFMAGDB = 20*log10(REFMAG);
REFPHASE = reshape(REFPHASE,k,1,1);




% G_LOES = Mu / (s - Mq)
if TFType == 1
    X0 = [Mu_0, Mq_0];
    if(isfield(Settings,'X0'))
        X0 = Settings.X0;
    end
    Mubounds = [0.1, 1000];
    Mqbounds = [-100, 100];
    LB = [Mubounds(1);Mqbounds(1)];
    UB = [Mubounds(2);Mqbounds(2)];
end



% G_LOES = M(s + 1/T) / (s^2 + 2 zeta wn s + wn^2)
if TFType == 2
    X0 = [Mu_0, 1, 5, 0.1];
    if(isfield(Settings,'X0'))
        X0 = Settings.X0;
    end
    Mubounds = [0.1, 300];
    zetabounds = [0, 2];
    wnbounds = [0.01, 50];
    Tbounds = [0.01, 100];

    LB = [Mubounds(1);zetabounds(1);wnbounds(1);Tbounds(1)];
    UB = [Mubounds(2);zetabounds(2);wnbounds(2);Tbounds(2)];

end


% G_LOES = Mu / (s^2 + 2 zeta wn s + wn^2)
if TFType == 3
    X0 = [Mu_0, 1, 5];
    if(isfield(Settings,'X0'))
        X0 = Settings.X0;
    end
    Mubounds = [0.1, 300];
    zetabounds = [0, 2];
    wnbounds = [0.1, 50];
   

    LB = [Mubounds(1);zetabounds(1);wnbounds(1)];
    UB = [Mubounds(2);zetabounds(2);wnbounds(2)];

end


% create function handle
FUN = @(X)CalcObjFcn(X,REFMAGDB, REFPHASE, FreqRange);

options = optimset('Display','off');
[X,FVAL,EXITFLAG,OUTPUT,LAMBDA] = fmincon(FUN,X0,[],[],[],[],LB,UB,[],options);

if EXITFLAG < 0
    warning('LOES Fit Failed\n')
end

[OBJFCN] = CalcObjFcn(X,REFMAGDB, REFPHASE, FreqRange);

[LOESTF,Details] = GenLoesTF(X, TFType);

Details.J_loes = OBJFCN;

% default frequency range for plotting
DefFreqRange = FreqRange;

figure
hold on
bode(LOESTF, DefFreqRange,'r')
hold on
bode(TruthTF,DefFreqRange,'k--')
hold off
title(sprintf('J_{LOES} = %.2f',OBJFCN))

PlotRange = Settings.PlotFreqRange;
wmin = PlotRange(1);
% wmax = PlotRange(2);
wmax = FreqRange(end);

% DefFreqRange = logspace(log10(0.3),1,length(FreqRange));  % [0.1:10];
DefFreqRange = logspace(log10(wmin),log10(wmax),length(FreqRange));  % [0.1:10];

% gather the data for future plotting
[LOESTF_MAG,LOESTF_PHASE] = bode(LOESTF,DefFreqRange);
LOESTF_Phase(1,:) = LOESTF_PHASE;
LOESTF_Mag_dB(1,:) = 20*log10(LOESTF_MAG);

% gather the data for future plotting
[TruthTF_MAG,TruthTF_PHASE] = bode(TruthTF,DefFreqRange);
TruthTF_Phase(1,:) = TruthTF_PHASE;
TruthTF_Mag_dB(1,:) = 20*log10(TruthTF_MAG);

% form details vector
Details.LOESTF = LOESTF;
Details.TruthTF = TruthTF;
Details.DefFreqRange = DefFreqRange;
Details.J_LOES = OBJFCN;

PlotData = [DefFreqRange;LOESTF_Mag_dB;LOESTF_Phase;TruthTF_Mag_dB;TruthTF_Phase;ones(1,length(TruthTF_Phase)).*OBJFCN];

%% FUNCTIONS
function [LOESTF,LOESTFDetails] = GenLoesTF(X, TFType)

        if TFType == 1
            % G_LOES = Mu / (s - Mq)

            Mu = X(1);
            Mq = X(2);

            num_loes = Mu;
            den_loes = [1, -Mq];

            LOESTF = tf(num_loes, den_loes);

            LOESTFDetails.Mu = Mu;
            LOESTFDetails.Mq = Mq;
            
        end

        if TFType == 2
            Mu = X(1);
            zeta = X(2);
            wn = X(3);
            Tth2 = X(4);

            % G_LOES = M(s + 1/T) / (s^2 + 2 zeta wn s + wn^2)
            num_loes = [Mu, Mu/Tth2];
            den_loes = [1, 2 * zeta * wn, wn^2];

            LOESTF = tf(num_loes, den_loes);

            LOESTFDetails.Mu = Mu;
            LOESTFDetails.zeta = zeta;
            LOESTFDetails.wn = wn;
            LOESTFDetails.Tth2 = Tth2;

        end


        if TFType == 3
            Mu = X(1);
            zeta = X(2);
            wn = X(3);
            

            % G_LOES = Mu / (s^2 + 2 zeta wn s + wn^2)
            num_loes = Mu;
            den_loes = [1, 2 * zeta * wn, wn^2];

            LOESTF = tf(num_loes, den_loes);

            LOESTFDetails.Mu = Mu;
            LOESTFDetails.zeta = zeta;
            LOESTFDetails.wn = wn;
            

        end

        LOESTFDetails.TF = LOESTF;

    end

function [MAG_err, PHASE_err] = CompareFit(LOESTF, REFMAGDB, REFPHASE, FreqRange)
        [MAG,PHASE] = bode(LOESTF,FreqRange);
        kk = length(FreqRange);
        MAG = reshape(MAG,kk,1,1);
        MAGDB = 20*log10(MAG);
        PHASE = reshape(PHASE,kk,1,1);

        MAG_err = MAGDB - REFMAGDB;
        PHASE_err = PHASE - REFPHASE;

%         if TFType == 1
%             [~,maxind] = max(REFMAGDB);
%             MAG_err(1:maxind) = 0;
%             PHASE_err(1:maxind) = 0;
%         end

    end

function [OBJFCN] = CalcObjFcn(X,REFMAGDB, REFPHASE, FreqRange)

        [LOESTF] = GenLoesTF(X,TFType);
        [MAG_err, PHASE_err] = CompareFit(LOESTF, REFMAGDB, REFPHASE, FreqRange);

        % determine J_loes based on Tischler
        OBJFCN = 20/length(MAG_err)*sum(MAG_err.^2 + 0.01745*PHASE_err.^2); % J = 20/n*sum[ (dB - dB)^2 + 0.01745*(ph - ph)^2 ]

    end


end