* XOR phase detector (reference selects VCO or its complement), loop filter,
* and three-stage current-starved ring. A pulsed load perturbs the shared rail.
.include oracle/models/ihp_sg13g2_lv_flat_tt.mod
.option temp=27 tnom=27 method=trap trtol=7 reltol=1e-4 abstol=1e-12 vntol=1e-6
Vsource supply 0 1.2
Rrail supply vdd 10
Crail vdd 0 5e-11
Iload vdd 0 PULSE(0 2m 1n 20p 20p 300p 4n)
Vref ref 0 PULSE(0 1.2 30p 10p 10p 315p 650p)
.subckt inv out in vp vn
Np out in vp vp sg13g2_lv_pmos_psp w=1e-6 l=1.3e-7
Nn out in vn 0 sg13g2_lv_nmos_psp w=5e-7 l=1.3e-7
.ends
Xr1 a osc vdd foot inv
Xr2 b a vdd foot inv
Xr3 osc b vdd foot inv
Ca a 0 5e-15
Cb b 0 5e-15
Co osc 0 5e-15
Nstarve foot ctrl 0 0 sg13g2_lv_nmos_psp w=1e-6 l=1.3e-7
Rstart foot 0 8k
Xfb fbbar osc vdd 0 inv
Xref refbar ref vdd 0 inv
Npass0 pd refbar osc 0 sg13g2_lv_nmos_psp w=5e-7 l=1.3e-7
Nppass0 pd ref osc vdd sg13g2_lv_pmos_psp w=1e-6 l=1.3e-7
Npass1 pd ref fbbar 0 sg13g2_lv_nmos_psp w=5e-7 l=1.3e-7
Nppass1 pd refbar fbbar vdd sg13g2_lv_pmos_psp w=1e-6 l=1.3e-7
Rf pd ctrl 20k
Cf ctrl 0 1e-13
* Slow bias distribution bank. Each unit is a 1:1 PMOS current mirror
* driving its own resistive and capacitive load. Both sources and wells
* draw from the PLL rail. A slow trim ramp moves the reference legs.
Vtrim trim 0 PULSE(0 0.4 500p 5n 5n 2n 20n)
.subckt mirror vp trim params: cl=20f
Nref gate gate vp vp sg13g2_lv_pmos_psp w=1e-6 l=5e-7
Nout out gate vp vp sg13g2_lv_pmos_psp w=1e-6 l=5e-7
Rset gate trim 600k
Rload out 0 400k
Cload out 0 {cl}
.ends
.subckt slice vp trim params: cl=20f
Xm0 vp trim mirror cl={cl}
Xm1 vp trim mirror cl={cl}
Xm2 vp trim mirror cl={cl}
Xm3 vp trim mirror cl={cl}
Xm4 vp trim mirror cl={cl}
Xm5 vp trim mirror cl={cl}
Xm6 vp trim mirror cl={cl}
Xm7 vp trim mirror cl={cl}
Xm8 vp trim mirror cl={cl}
Xm9 vp trim mirror cl={cl}
Xm10 vp trim mirror cl={cl}
Xm11 vp trim mirror cl={cl}
Xm12 vp trim mirror cl={cl}
Xm13 vp trim mirror cl={cl}
Xm14 vp trim mirror cl={cl}
Xm15 vp trim mirror cl={cl}
.ends
Xbank0 vdd trim slice cl=20f
Xbank1 vdd trim slice cl=21f
Xbank2 vdd trim slice cl=22f
Xbank3 vdd trim slice cl=23f
Xbank4 vdd trim slice cl=24f
Xbank5 vdd trim slice cl=25f
Xbank6 vdd trim slice cl=26f
Xbank7 vdd trim slice cl=27f
Xbank8 vdd trim slice cl=28f
Xbank9 vdd trim slice cl=29f
Xbank10 vdd trim slice cl=30f
Xbank11 vdd trim slice cl=31f
Xbank12 vdd trim slice cl=32f
Xbank13 vdd trim slice cl=33f
Xbank14 vdd trim slice cl=34f
Xbank15 vdd trim slice cl=35f
.ic v(osc)=0 v(a)=1.2 v(ctrl)=0.7
.tran 10p 12n
.control
pre_osdi osdi/psp103.osdi
.endc
.end
