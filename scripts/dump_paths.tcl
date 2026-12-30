# Source inside standalone OpenSTA 3.1.0. All timing values use the native
# SI-valued SWIG API. report_checks -format json truncates even at -digits 14.
namespace eval m43 {
    variable script [file normalize [info script]]
    proc quote {s} {
        return "\"[string map [list \\ \\\\ \" \\\" \n \\n \r \\r \t \\t] $s]\""
    }
    proc readtext {path} {
        set f [open $path]
        set text [read $f]
        close $f
        return $text
    }
    proc sha {path} {lindex [exec sha256sum -- $path] 0}
    proc load_liberty {path} {
        set lib [readtext $path]
        set line_comments [string first // $lib]
        # Preserve quoted values while replacing comments with whitespace.
        regsub -all {("(?:[^"\\]|\\.)*")|//[^\n]*|/\*(?:[^*]|\*+[^*/])*\*+/} $lib {\1 } lib
        if {$line_comments < 0} {
            read_liberty $path
        } else {
            # OpenSTA 3.1.0 rejects // comments. Freeze and replay from the
            # same cleaned text, keeping the original file for hashing.
            set channel [file tempfile tmp]
            try {
                puts -nonewline $channel $lib
                close $channel
                read_liberty $tmp
            } finally {
                file delete $tmp
            }
        }
        return $lib
    }
    # Arrival bounds are relative to the data source's launch clock. Inspect
    # all contributing clocks, even those hidden by the min/max envelopes.
    # Only use the clock names from this report, never the printed times.
    proc data_clock {pin scene} {
        sta::redirect_string_begin
        sta::report_arrival_wrt_clks $pin $scene 0 6
        set report [sta::redirect_string_end]
        set clock ""
        foreach line [split [string trim $report] \n] {
            if {![regexp {^\((.+) [\^v]\) } $line _ name]} {return ""}
            if {$clock ne "" && $clock ne $name} {return ""}
            set clock $name
        }
        return $clock
    }

    # same_clk_group only reports common membership. Another command may
    # separate the same pair, even when -allow_paths keeps timing enabled.
    # Read OpenSTA's resolved groups without evaluating the generated SDC.
    proc clock_groups {} {
        set channel [file tempfile tmp]
        close $channel
        try {
            write_sdc -no_timestamp $tmp
            set sdc [string map [list "\\\n" " "] [readtext $tmp]]
        } finally {
            file delete $tmp
        }
        set commands {}
        foreach line [split $sdc \n] {
            if {![string match "set_clock_groups *" $line]} {continue}
            # OpenSTA 3.1.0 writes either [get_clocks {name}] or a list
            # of these queries. Keep braced names intact, including buses.
            regsub {\s-comment \{.*$} $line {} line
            regsub -all {\[get_clocks (\{[^{}]+\})\]} $line {\1} line
            set pattern {\s-group (?:({[^{}]+})|\[list ((?:{[^{}]+}\s*)+)\])}
            set count 0
            set membership {}
            foreach {match single multiple} [regexp -all -inline $pattern $line] {
                incr count
                foreach name "$single$multiple" {
                    dict lappend membership $name $count
                }
            }
            if {!$count || $count != [regexp -all {\s-group\s} $line]} {
                error "unrecognized OpenSTA clock groups: $line"
            }
            lappend commands [list $count $membership]
        }
        return $commands
    }

    proc related_clocks {commands a b} {
        if {$a eq $b} {return 1}
        foreach command $commands {
            lassign $command count membership
            # A single group separates its members from all other clocks.
            # With multiple groups, clocks omitted entirely are unconstrained.
            set in_a [dict exists $membership $a]
            set in_b [dict exists $membership $b]
            if {$count == 1 && $in_a != $in_b} {return 0}
            if {$in_a && $in_b} {
                set indices [dict get $membership $a]
                if {[llength $indices] != 1 || $indices ne [dict get $membership $b]} {return 0}
            }
        }
        return 1
    }

    proc window {vertex rf bounded} {
        # A fast aggressor injects more coupling current even on a setup
        # path. Only the path points themselves use the path's slew mode.
        set slew [$vertex slew $rf min]
        if {!$bounded} {return "\[$slew\]"}
        set times {}
        foreach mm {min max} {
            set p [sta::vertex_worst_arrival_path_rf $vertex $rf $mm]
            if {$p eq "NULL" || abs([$p arrival]) > 1e10} {set times {}; break}
            lappend times [$p arrival]
        }
        return "\[[join [linsert $times 0 $slew] ,]\]"
    }

    # OpenSTA omits the launch clock pin from "points" for a register.
    # Ask it for the expanded report of this same PathEnd, including the
    # clock network and ideal-clock slew. Never infer the clock from Q.
    proc launch_clock {end q} {
        set opts {-format full_clock_expanded -fields {slew input_pin} -digits 16 -no_line_splits}
        sta::parse_report_path_options report_checks opts full 0
        sta::redirect_string_begin
        sta::report_path_end $end
        set report [sta::redirect_string_end]
        foreach line [split $report \n] {
            if {![regexp {^\s*([-+.0-9eE]+)\s+[-+.0-9eE]+\s+([-+.0-9eE]+)\s+([\^v])\s+(\S+)} $line _ slew time edge pin]} {continue}
            if {$pin eq $q && [info exists previous]} {return $previous}
            set previous [list $pin [expr {$edge eq "^" ? "rise" : "fall"}] [sta::time_ui_sta $slew] [sta::time_ui_sta $time]]
        }
        error "no launch clock for $q"
    }

    # files is a dict of inputs, including the SPICE model library and
    # standard-cell subcircuits. launch_data maps sequential cells to D pins.
    proc dump {out top files section mode count {launch_data {}}} {
        variable script
        if {[sta::version] ne "3.1.0"} {error "requires OpenSTA 3.1.0"}
        if {$mode ni {min max}} {error "expected min or max"}
        dict set files sta [info nameofexecutable]
        dict set files dump $script
        set inputs {}
        set hashes {}
        dict for {key path} $files {
            lappend inputs "[quote $key]:[quote [file normalize $path]]"
            lappend hashes "[quote $key]:[quote [sha $path]]"
        }
        set lib [load_liberty [dict get $files liberty]]
        set attrs {nom_voltage nom_temperature slew_derate_from_library}
        foreach rf {rise fall} {
            foreach kind {input output slew_lower slew_upper} {lappend attrs ${kind}_threshold_pct_$rf}
        }
        set corner {}
        foreach key $attrs {
            if {![regexp [format {\m%s\s*:\s*"?([-+.0-9eE]+)} $key] $lib _ value]} {
                error "missing Liberty attribute $key"
            }
            lappend corner "[quote $key]:[expr {double($value)}]"
        }
        set seq {}
        dict for {cell data} $launch_data {lappend seq "[quote $cell]:[quote $data]"}
        read_verilog [dict get $files verilog]
        link_design $top
        read_sdc [dict get $files sdc]
        set groups [clock_groups]
        read_spef [dict get $files spef]
        report_parasitic_annotation -report_unannotated > $out.annotation
        set annotation [readtext $out.annotation]
        if {![regexp {Found ([0-9]+) unannotated drivers\.\n(.*?)Found ([0-9]+) partially unannotated} $annotation _ missing names partial]} {
            error "unknown parasitic annotation report"
        }
        # Discount only specific fully unannotated outputs proven to have
        # no receiver. Never subtract from the partially annotated count.
        foreach line [split $names \n] {
            set unannotated([string trim $line]) 1
        }

        set paths {}
        set launches {}
        set pins {}
        set scene [sta::cmd_scene]
        # The net iterator omits open pins, but OpenSTA counts them in
        # the annotation report. Keep their direction for SPICE binding.
        if {$missing} {
            foreach pin [get_pins *] {
                if {[$pin net] ne "NULL" || ![$pin is_driver]} {continue}
                set name [get_full_name $pin]
                if {![info exists unannotated($name)]} {continue}
                incr missing -1
                set cell [get_property [$pin instance] ref_name]
                lappend pins "{\"pin\":[quote $name],\"cell\":[quote $cell],\"net\":\"\",\"driver\":1,\"cap\":0,\"rise\":\[0\],\"fall\":\[0\]}"
            }
        }
        foreach n [get_nets *] {
            set net [get_full_name $n]
            set it [$n connected_pin_iterator]
            set terminals 0
            while {[$it has_next]} {
                incr terminals
                set pin [$it next]
                set name [get_full_name $pin]
                set cell ""
                if {[$pin is_top_level_port]} {
                    set cap [expr {[sta::port_ext_pin_cap [$pin port] $mode]+[sta::port_ext_wire_cap [$pin port] $mode]}]
                } else {
                    set cell [get_property [$pin instance] ref_name]
                    set cap [[$pin liberty_port] capacitance $scene $mode]
                }
                set id($name) "\"pin\":[quote $name],\"cell\":[quote $cell],\"net\":[quote $net]"
                set network($name) $n
                set vertex($name) [lindex [$pin vertices] 0]
                set terminal($name) $pin
                set driver($name) [$pin is_driver]
                set register($name) [dict exists $launch_data $cell]
                set capacitance($name) $cap
            }
            $it finish
            # A named stub can also terminate at its driver alone.
            if {$terminals == 1 && $cell ne "" && $driver($name) && [info exists unannotated($name)]} {
                incr missing -1
            }
        }
        foreach end [find_timing_paths -path_delay $mode -group_path_count $count -endpoint_path_count 1 -sort_by_slack] {
            set points {}
            foreach point [get_property $end points] {
                if {![llength $points]} {set origin [$point arrival]}
                set name [get_full_name [$point pin]]
                if {![llength $points] && $register($name) && $driver($name)} {
                    lassign [launch_clock $end $name] ck rf tr origin
                    set load [$network($ck) capacitance $scene $mode]
                    lappend points "{$id($ck),\"edge\":\"$rf\",\"arrival\":$origin,\"slew\":$tr,\"load\":$load}"
                }
                set edge [expr {[$point edge] eq "^" ? "rise" : "fall"}]
                set slew [$vertex($name) slew $edge $mode]
                set load [$network($name) capacitance $scene $mode]
                lappend points "{$id($name),\"edge\":\"$edge\",\"arrival\":[$point arrival],\"slew\":$slew,\"load\":$load}"
            }
            if {[info exists seen($name)]} {continue}
            set seen($name) 1
            set launch ""
            set period 0
            set clk [get_property $end startpoint_clock]
            if {$clk ni {NULL ""}} {
                set launch [get_name $clk]
                set period [$clk period]
                dict set launches $launch 1
            }
            lappend paths "{\"endpoint\":[quote $name],\"launch_clock\":[quote $launch],\"launch_period\":$period,\"window_origin\":$origin,\"required\":[$end data_required_time],\"points\":\[[join $points ,]\]}"
            if {[llength $paths] >= $count} {break}
        }
        foreach name [lsort [array names id]] {
            set windows ""
            if {$driver($name)} {
                # Only a clock pin guarantees both transitions every cycle.
                # A faster data source may switch again, but its arrival
                # window alone does not specify the switching pattern.
                set period null
                set related {}
                set bounded 1
                if {[sta::is_clock $terminal($name)]} {
                    set clocks [get_property $terminal($name) clocks]
                    set period 0
                    if {[llength $clocks] == 1} {
                        set clk [lindex $clocks 0]
                        set period [$clk period]
                        foreach launch [dict keys $launches] {
                            if {[related_clocks $groups $launch [get_name $clk]]} {
                                lappend related [quote $launch]
                            }
                        }
                    }
                } else {
                    set data [data_clock $terminal($name) $scene]
                    set bounded [dict exists $launches $data]
                    if {$bounded} {lappend related [quote $data]}
                }
                append windows ",\"related_launch_clocks\":\[[join $related ,]\]"
                append windows ",\"clock_period\":$period"
                set value [sta::pin_sim_logic_value $terminal($name)]
                if {$value in {0 1}} {append windows ",\"constant\":$value"}
                foreach rf {rise fall} {
                    append windows ",\"$rf\":[window $vertex($name) $rf $bounded]"
                }
            }
            lappend pins "{$id($name),\"driver\":$driver($name),\"cap\":$capacitance($name)$windows}"
        }
        set f [open $out w]
        puts $f "{\"schema\":\"opensta.paths/1\",\"window_version\":2,\"sta_version\":[quote [sta::version]],\"top\":[quote $top],\"mode\":\"$mode\","
        puts $f "\"files\":{[join $inputs ,]},\"hashes\":{[join $hashes ,]},\"section\":[quote $section],"
        puts $f "\"corner\":{[join $corner ,]},\"launch_data\":{[join $seq ,]},\"unannotated\":[expr {$missing+$partial}],"
        puts $f "\"pins\":\[[join $pins ,\n]\],\"paths\":\[[join $paths ,\n]\]}"
        close $f
    }
}
