function [Q_drive,I_motor,V_m,omega_dot] = MotorDynamics(mu,V_batt,Ku,Q_prop,I,Kt,Ke,R,i_0,i_max,omega)
% MotorDynamics - vectorized electric motor rotational dynamics model
%
% REFERENCES:
% [1] Standard equivalent DC motor electromechanical model with back-EMF
% and current limiting.
%
% DESCRIPTION:
%   This function calculates the drive torque, motor current, effective
%   motor voltage, and angular acceleration for one or more electric motors.
%   The model includes normalized ESC duty-cycle commands, battery voltage,
%   motor back-EMF, winding resistance, and motor current limiting. The
%   function is vectorized for multirotor applications such as quadcopters.
%
% INPUTS:
%   mu - normalized ESC duty cycles [n x 1]
%   V_batt - battery terminal voltage [V]
%   eta_V - voltage calibration term [~]
%   Q_prop - propeller load torques [N*m, n x 1]
%   I - motor/propeller rotational moments of inertia [kg*m^2]
%   K_t - motor torque constants [N*m/A]
%   K_e - motor back-EMF constants [V/(rad/s)]
%   R - motor winding resistances [ohm]
%   I_0 - no load motor current [A]
%   I_max - maximum allowable motor currents [A]
%   omega - motor angular velocities [rad/s, n x 1]
%
% OUTPUTS:
%   Q_drive - motor drive torques [N*m, n x 1]
%   I_motor - motor currents [A, n x 1]
%   V_m - effective motor voltages [V, n x 1]
%   omega_dot - motor angular accelerations [rad/s^2, n x 1]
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
% Ke = Kt;

% Limit normalized ESC duty-cycle commands
% Constrain each normalized ESC command to the physical range of
% 0 <= mu <= 1.
mu = min(max(mu,0),1);

% Calculate effective motor voltage
% Approximate the ESC as a PWM voltage converter such that the effective
% motor terminal voltage is proportional to the normalized duty cycle.
V_m = mu .* V_batt .* Ku;

% Calculate motor current
% Calculate motor current using the equivalent DC motor electrical model,
% including the voltage reduction caused by motor back-EMF.
I_motor = (V_m - Ke .* omega) ./ R;% + eta_V;

% Apply motor current limits
% Limit motor current between zero and the specified maximum current.
% Negative current is not permitted, corresponding to an assumption of
% no regenerative braking.
I_motor = min(max(I_motor,0),i_max);

% Calculate motor drive torque
% Convert motor current to electromagnetic drive torque using the motor
% torque constant.
Q_drive = Kt .* max(I_motor - i_0,0);

% Calculate motor angular acceleration
% Apply the rotational equation of motion using motor drive torque and
% externally supplied propeller load torque.
omega_dot = (Q_drive - Q_prop) ./ I;

end