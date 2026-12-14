
import time
import math
import pandas as pd
from flightstand import FlightStand

def GenFreqSweep(Sweep_Switch, t, Sweep_Param, theta_t):
    """
    Generates a frequency sweep signal (chirp-like input).

    Parameters:
        Sweep_Switch : int
            1 = Run sweep, 0 = No sweep
        t : float
            Current time (s)
        Sweep_Param : list or tuple
            [A, w_min, w_max, T_rec]
        theta_t : float
            Phase angle input (rad)

    Returns:
        sweep : float
            Sweep signal value
        w : float
            Instantaneous frequency (rad/s)
        TBI : float
            Frequency to be integrated into theta_t
    """
    A, w_min, w_max, T_rec = Sweep_Param
    sweep = 0.0
    w = 0.0
    TBI = 0.0

    if Sweep_Switch == 1 and t < T_rec:
        C1 = 4.0
        C2 = 0.0187
        K = C2 * (math.exp(C1 * t / T_rec) - 1)
        w = w_min + K * (w_max - w_min)
        TBI = w
        sweep = A * math.sin(theta_t)

    return sweep, w, TBI


# 
# Main Script
# 

print(" **** Running ESC Sweep + Data Recording + Omega Logging **** ")
core = FlightStand()

# Connect to hardware or simulated board
if len(core.list_boards()) == 0:
    print("\nNo hardware detected. Connecting simulated hardware...")
    board = core.create_simulated_board()
else:
    print("\nHardware detected.")
core.print_hardware_list()

# Clear previous test data
core.clear_test()

# 
# Setup sensors and outputs
# 
thrust_sensor = core.find_input_by_type(core.Proto.FORCE_FZ)
esc_output = core.find_output_by_type(core.Proto.ESC)
rpm_sensor = core.find_input_by_type(core.Proto.ROTATION_SPEED_FREQUENCY)
# rpm_sensor = core.find_output_by_type(core.Proto.ROTATION_SPEED_FREQUENCY)
# esc_sensor=core.find_input_by_type(core.Proto.OUTPUT_VALUE_ESC_SIGNAL)
# time_sensor=core.find_input_by_type()

# print(rpm_output)



# Start Continuous Recording
# 
print("\nStarting continuous data recording...")
test_recorder = core.get_test_recorder()
test_recorder.is_continuous_recording = True
core.update_test_recorder(test_recorder, ['is_continuous_recording'])


# Activate ESC at 1000 µs
print("\nActivating ESC at 1000 µs...")
esc_output.output_target.target_value = 1000
esc_output.output_target.active = True
core.update_output(esc_output, ['output_target'])
time.sleep(1)

# 
# Run Frequency Sweep
# 
print("\nApplying frequency sweep to ESC...")

Sweep_Param = [50, 0.05, 30.0, 180+10]  # [Amplitude, w_min, w_max, duration (s)]
Sweep_Switch = 1
PW_mid = 1650
dt = 0.01 # 100 Hz update rate


theta_t = 0.0
start_time = time.time()
print("Time starting at: ")
print(start_time)
# Local logging arrays
log_t, log_pwm, log_w = [], [], []

while time.time() - start_time < Sweep_Param[3]:
    t = time.time() - start_time
    if t<10:
        # Provide a constant pwm value for 1st 10 secs
        pwm_value=1250
        esc_output.output_target.target_value = pwm_value
        esc_output.output_target.active = True
        core.update_output(esc_output, ['output_target'])
        w=0
    else:
        sweep, w, TBI = GenFreqSweep(Sweep_Switch, t, Sweep_Param, theta_t)
        pwm_value = PW_mid + sweep

        esc_output.output_target.target_value = pwm_value
        core.update_output(esc_output, ['output_target'])
        theta_t += TBI * dt
        

    # Log data
    log_t.append(t)
    log_pwm.append(pwm_value)
    log_w.append(w)
    
    time.sleep(dt)


print("\n The length of time is ....")
print(len(log_t))
# 
# Stop Recording
# 
print("\nStopping data recording...")
test_recorder.is_continuous_recording = False
core.update_test_recorder(test_recorder, ['is_continuous_recording'])

# 
# Save Test Data
# 
title_str = "12in_cm2814_24_700KV_sinewave_thrust_fix" 
test_recorder.title = title_str
core.update_test_recorder(test_recorder, ['title'])
test_name = core.save_test()
print(f"\nTest saved with name: {test_name}")


# 
# Retrieve and Merge Recorded Data
 
print("\nRetrieving continuous data from FlightStand...")
data = core.retrieve_test_data(test_name, is_continuous_recording=True, resample_step_duration=0.01)
# data = core.retrieve_test_data(test_name, is_continuous_recording=True)
print(f"Rows of retrieved data: {len(data)}")
# print (data)
# Match thrust samples with locally logged time/omega
thrust_values = []
rpm_values=[]
# for i in range(min(len(log_t), len(data))):
for i in range(len(data)):    
    sample = core.get_input_sample_from_test_data(thrust_sensor, data, i)
    thrust_values.append(sample.value)
    sample1=core.get_input_sample_from_test_data(rpm_sensor, data, i)
    rpm_values.append(sample1.value)
print("\nTotal Thrust Values...")
print(len(thrust_values))

ratio=len(thrust_values)/len(log_t)
# Build combined dataset
df = pd.DataFrame({
    # "time_s": log_t[:len(thrust_values)],
    # "pwm_value": log_pwm[:len(thrust_values)],
    # "omega_rad_s": log_w[:len(thrust_values)],
    # "thrust_N": thrust_values,
    # "rotation": rpm_values[:len(thrust_values)]
    "time_s": log_t,
    "pwm_value": log_pwm,
    "omega_rad_s": log_w,
    # "thrust_N": thrust_values,
    # "rotation": rpm_values
})
# Save to CSV
# df.to_csv(title_str, index=False)
# print("\n 12x45MR_2814_700KV_20260717_sinewave100_1500_Test1_DEL50.csv")
print(f"Recorded {len(df)} samples")

# 
# Restore ESC to Idle and Shut Down
print("\nSetting ESC to 1000 µs...")
esc_output.output_target.target_value = 1000
core.update_output(esc_output, ['output_target'])
time.sleep(3)

print("\nTurning off ESC...")
esc_output.output_target.active = False
core.update_output(esc_output, ['output_target'])
time.sleep(1)

print("\n**** Test Complete. Data recorded successfully. ****")
exit()
