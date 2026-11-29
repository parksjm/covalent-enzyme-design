proc lseq {a b} {set out {}; for {set i $a} {$i <= $b} {incr i} {lappend out $i}; return $out}
proc try {args} {error {Tcl8.6 try forbidden}}

namespace eval ::mock {variable frame -1; variable frames 1890; variable labels {}; variable fail_dcd 0; variable bounds_seen 0; variable display_updates 0; variable hidden 0; variable deleted 0; variable shown 0}
proc mol {command args} {
    if {$command eq "new"} {return 7}
    if {$command eq "off"} {set ::mock::hidden 1; return}
    if {$command eq "delete"} {incr ::mock::deleted; return}
    if {$command eq "on"} {incr ::mock::shown; return}
    if {$command eq "addfile"} {
        if {$::mock::fail_dcd && [string match *path.dcd [lindex $args 0]]} {error "DCD load failed"}
        return
    }
    if {$command eq "representation" && [lindex $args 0] eq "VDW" && [llength $args] != 3} {error "invalid VDW arity"}
    return
}
proc molinfo {molid {command ""} args} {
    if {$molid eq "list"} {return 7}
    if {$command eq "get"} {
        if {[lindex $args 0] eq "numframes"} {return $::mock::frames}
        if {[lindex $args 0] eq "frame"} {return $::mock::frame}
        return 19967
    }
    if {$command eq "set" && [lindex $args 0] eq "frame"} {set ::mock::frame [lindex $args 1]}
    return
}
set ::solid_colors {blue red gray orange yellow tan silver green white pink cyan purple lime mauve ochre iceblue black yellow2 yellow3 green2 green3 cyan2 cyan3 blue2 blue3 violet violet2 magenta magenta2 red2 red3 orange2 orange3}
array set ::registered {}
proc colorinfo {kind {name ""}} {
    if {$kind eq "colors"} {return $::solid_colors}
    if {$kind eq "category" && $name eq "Type"} {return [array names ::registered]}
    error "unsupported colorinfo query"
}
proc color {args} {
    if {[lrange $args 0 2] eq {add item Type}} {set ::registered([lindex $args 3]) 1}
    return
}
proc ::label {command args} {
    if {$command eq "add" && $::mock::frame != 0} {error "label requested without active coordinates"}
    if {$command eq "add"} {lappend ::mock::labels $args; return}
    if {$command eq "list"} {return $::mock::labels}
    return
}
proc atomselect {molid selection args} {
    if {$selection eq "all"} {set indices [lseq 0 19966]}
    if {[string match "protein and name CA CB*" $selection]} {set indices {}}
    if {[regexp {index ([0-9 ]+)} $selection -> chosen]} {set indices $chosen}
    if {[regexp {^protein and chain ([A-H])$} $selection]} {set indices [lseq 0 19966]}
    set token ::mock::sel[incr ::mock::next_sel]
    interp alias {} $token {} ::mock::selected $indices
    return $token
}
proc ::mock::selected {indices command args} {
    if {$command eq "get"} {
        set field [lindex $args 0]
        if {$field eq "index"} {return $indices}
        if {$field eq "element"} {return [lrepeat [llength $indices] C]}
        if {$field eq "name"} {return [lrepeat [llength $indices] CA]}
        if {$field eq "residue"} {return [lrepeat [llength $indices] 0]}
        if {$field eq "type"} {return [lrepeat [llength $indices] CT]}
        if {$field eq "bonds"} {return [lrepeat 19967 {}]}
    }
    if {$command eq "num"} {return [llength $indices]}
    if {$command eq "setbonds" || $command eq "set" || $command eq "delete"} {return}
    if {$command eq "getbonds"} {return [lrepeat 19967 {}]}
    return
}
namespace eval ::mock {variable next_sel 0}
proc measure {command selection} {
    if {$command ne "minmax"} {error "unexpected measure command"}
    if {$::mock::frame != 0} {error "bounds requested at frame $::mock::frame"}
    set ::mock::bounds_seen 1
    return {{0 0 0} {4 5 6}}
}
proc vecadd {first second} {lmap a $first b $second {expr {$a + $b}}}
proc vecsub {first second} {lmap a $first b $second {expr {$a - $b}}}
proc vecscale {scale vector} {lmap value $vector {expr {$scale * $value}}}
proc display {args} {incr ::mock::display_updates}

set ::mock::frames 2704
if {[catch {source {/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/all_history_movie_sordered_20261129/publication_pending/view_path.vmd}} message]} {puts stderr $message; exit 1}
puts FULL_VIEWER_TCL_OK
