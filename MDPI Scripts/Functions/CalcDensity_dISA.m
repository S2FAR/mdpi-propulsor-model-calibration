% --- User Inputs ---
true_alt_ft = h * 3.28084;      % Your known True MSL altitude in feet
T_local_celsius = (F- 32)*5/9;  % Your known local temperature in Celsius

% --- Conversions & Constants ---
R = 287.058;              % Gas constant for dry air (J/kg*K)
true_alt_m = true_alt_ft / 3.28084;
T_local_K = T_local_celsius + 273.15;

% 1. Get standard pressure at your true altitude (assuming standard sea level pressure)
[~, ~, P_standard, rho_standard] = atmosisa(true_alt_m);

% 2. Calculate actual air density using your non-standard temperature
rho_actual = P_standard / (R * T_local_K);

% 3. Use fzero to find what standard altitude matches this exact density
cost_function = @(h) select_rho(h) - rho_actual;
density_alt_m = fzero(cost_function, 0); 
density_alt_ft = density_alt_m * 3.28084;

% --- Display Results ---
fprintf('Estimated Air Density: %.4f kg/m^3\n', rho_actual);
fprintf('Calculated Density Altitude: %.0f feet\n', density_alt_ft);

function rho = select_rho(h)
    [~, ~, ~, rho] = atmosisa(h);
end

