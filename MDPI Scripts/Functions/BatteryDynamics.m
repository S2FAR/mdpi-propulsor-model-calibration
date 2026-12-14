function [V_batt,SOC_dot] = BatteryDynamics(mu,I_motor,eta_ESC,R_batt,Ah,N_s,SOC)
% BatterySag - LiPo battery voltage sag and state-of-charge model
%
% REFERENCES:
% [1] Generic LiPo open-circuit voltage versus state-of-charge curve
% Empirical analytical approximation based on a 3.2-4.2 V/cell LiPo
% discharge characteristic.
%
% DESCRIPTION:
%   This function calculates battery terminal voltage and state-of-charge
%   rate for a LiPo battery supplying one or more electric motors through
%   electronic speed controllers (ESCs). Battery current is calculated
%   from the motor currents and normalized ESC duty cycles assuming a
%   constant ESC efficiency. Open-circuit cell voltage is calculated as a
%   nonlinear function of SOC, and battery voltage sag is represented using
%   an equivalent internal resistance model.
%
% INPUTS:
%   mu - normalized ESC duty cycles [n x 1]
%   I_motor - motor currents [A, n x 1]
%   eta_ESC - ESC electrical efficiency [-]
%   R_batt - equivalent battery pack internal resistance [ohm]
%   Ah - battery pack capacity [A*hr]
%   N_s - number of battery cells in series [-]
%   SOC - battery state of charge [-]
%
% OUTPUTS:
%   V_batt - battery terminal voltage [V]
%   SOC_dot - battery state-of-charge derivative [1/s]
%
%
% WRITTEN BY:
%   Anthony M. Comer
%   Oklahoma State University
%   Simulation to Flight Applied Research Laboratory (S2FAR)
%   Email: anthony.comer@okstate.edu
%
% HISTORY:
%   21 AUG 2026 - formatted, commented, and refined, AMC
%
% ***FOR INTERNAL S2FAR USE ONLY***
%
%% CODE BELOW:
% Constrain state of charge
% Limit the SOC used by the open-circuit voltage model to the physical
% range of 0 <= SOC <= 1.
SOC_limited = min(max(SOC,0),1);

% Calculate battery current
% For an ideal PWM ESC, battery-side current is approximately mu*I_motor.
% ESC losses are included through the constant efficiency eta_ESC.
I_batt = sum(mu(:).*I_motor(:))/eta_ESC;

% Calculate open-circuit cell voltage
% Empirical nonlinear LiPo OCV-SOC relationship. The equation varies from
% 3.2 V/cell at SOC = 0 to 4.2 V/cell at SOC = 1.
V_OC_cell = 3.2 ...
    + 0.47164*(1 - exp(-10*SOC_limited))/(1 - exp(-10)) ...
    + 0.22249*SOC_limited ...
    + 0.30587*(exp(9.5*SOC_limited) - 1)/(exp(9.5) - 1);

% Calculate battery pack open-circuit voltage
% Series-connected cells add directly in voltage.
V_OC = N_s*V_OC_cell;

% Calculate loaded battery terminal voltage
% Represent instantaneous voltage sag using an equivalent pack internal
% resistance.
V_batt = V_OC - I_batt*R_batt;

% Calculate state-of-charge derivative
% Coulomb-counting SOC model. Battery capacity in A*hr is converted to
% ampere-seconds using 3600 s/hr.
SOC_dot = -I_batt/(3600*Ah);

end