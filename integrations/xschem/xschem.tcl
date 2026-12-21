# SPDX-FileCopyrightText: zams contributors
# SPDX-License-Identifier: Apache-2.0

# In xschemrc, after your usual setup, add this line to opt in:
# source /path/to/integrations/xschem/xschem.tcl
# Select "Zams batch" in Simulation and Waves when you want to use it.
proc zams_register_simulator {} {
    global sim
    set_sim_defaults
    # Xschem substitutes the netlist name at simulation time.
    set cmd {[list zams-ngspice -b $N]}
    for {set i 0} {$i < $sim(spice,n)} {incr i} {
        if {$sim(spice,$i,cmd) eq $cmd} { return }
    }
    set sim(spice,$i,name) {Zams batch}
    set sim(spice,$i,cmd) $cmd
    set sim(spice,$i,fg) 0
    set sim(spice,$i,st) 1
    incr sim(spice,n)
}

# Some startup sequences read xschemrc before defining set_sim_defaults.
if {[llength [info commands set_sim_defaults]]} {
    zams_register_simulator
} else {
    after idle zams_register_simulator
}
