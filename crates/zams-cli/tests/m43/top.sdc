create_clock -name v -period 2
set_input_delay -clock v 0.123456789 [get_ports a]
set_input_transition 0.02 [get_ports a]
set_output_delay -clock v 0.2 [get_ports y]
set_load 0.03 [get_ports y]
set_input_delay -min -clock v 0.10 [get_ports ag]
set_input_delay -max -clock v 0.22 [get_ports ag]
set_input_transition 0.02 [get_ports ag]
