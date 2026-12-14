function [sweep, w, t, TBI] = GenFreqSweep(Sweep_Switch, t, Sweep_Param, theta_t)
% GenFreqSweep generates input of increasing frequency in the definite Axis
% when Sweep_Switch is 1

% Sweep Switch
% 1: Run Sweep, 0: Do not

% Collect sweep parameters
% Define sweep parameters to be different for each axis when initializing
% Use Q-GroundControl to manullay change these vars
A = Sweep_Param(1);
w_min = Sweep_Param(2);
w_max = Sweep_Param(3);
T_rec = Sweep_Param(4);

sweep = 0;


% First define the axis and then turn on sweep
w = 0;
TBI = 0;

% if Sweep_Switch == 1 && t<T_rec

    C1 = 4.0;
    C2 = 0.0187; 
    K = C2 * (exp(C1*t/T_rec)-1);
    w = w_min + K*(w_max-w_min);
    TBI = w;
    sweep = A * sin(theta_t);
% end

end