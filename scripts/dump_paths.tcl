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
    proc window {vertex rf} {
        # A fast aggressor injects more coupling current even on a setup
        # path. Only the path points themselves use the path's slew mode.
        set slew [$vertex slew $rf min]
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
        read_spef [dict get $files spef]
        report_parasitic_annotation > $out.annotation
        set annotation [readtext $out.annotation]
        if {![regexp {Found ([0-9]+) unannotated} $annotation _ missing] ||
            ![regexp {Found ([0-9]+) partially unannotated} $annotation _ partial]} {
            error "unknown parasitic annotation report"
        }

        set paths {}
        set pins {}
        set scene [sta::cmd_scene]
        foreach n [get_nets *] {
            set net [get_full_name $n]
            set it [$n connected_pin_iterator]
            while {[$it has_next]} {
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
                set driver($name) [$pin is_driver]
                set register($name) [dict exists $launch_data $cell]
                set capacitance($name) $cap
            }
            $it finish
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
            lappend paths "{\"endpoint\":[quote $name],\"window_origin\":$origin,\"required\":[$end data_required_time],\"points\":\[[join $points ,]\]}"
            if {[llength $paths] >= $count} {break}
        }
        foreach name [lsort [array names id]] {
            set windows ""
            if {$driver($name)} {
                foreach rf {rise fall} {
                    append windows ",\"$rf\":[window $vertex($name) $rf]"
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
