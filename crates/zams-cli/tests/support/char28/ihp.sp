* ihp
pre_osdi @bundle@/osdi/psp103.osdi
.lib @bundle@/ihp_sg13g2/models/cornerMOSlv.lib mos_tt
Xp x a vdd vdd sg13_lv_pmos w=1u l=0.13u
Xn x a 0 0 sg13_lv_nmos w=0.5u l=0.13u
cx x 0 20f
r1 vdd y 1k
r2 vdd 0 10meg
.end
