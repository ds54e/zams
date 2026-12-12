SG13G2 clocked StrongARM in a continuous-time first-order delta-sigma loop
.include "models.inc"
.include "devices.inc"
.option temp=27 tnom=27 reltol=1e-5 vntol=1e-8 abstol=1e-14 method=trap
Vdd src 0 1.2
Rsupply src vdd 10
Cdec vdd 0 2p
Icm 0 cm 0.8
Rcm cm 0 1
* Three coherent cycles per 32 decimated codes (4 x 1024 ps per code).
Iin cm vin sin(0.126 0.085 22.88818359375Meg)
Rin vin cm 1
Iclk 0 clk pulse(0 1.2 20p 10p 10p 840p 1024p)
Rclk clk 0 1
Isample 0 sample pulse(0 1.2 790p 5p 5p 20p 1024p)
Rcap sample 0 1
* dac has no DC path except the mapped Norton pair to cm.
Cdac dac cm 2f
* The typed law drives integ relative to cm. Keep both gate loads matched.
Xtail tail clk 0 0 nf
Xinl dl integ tail 0 nf
Xinr dr cm tail 0 nf
Xnl ql qr dl 0 nf
Xnr qr ql dr 0 nf
Xpl ql qr vdd vdd pf
Xpr qr ql vdd vdd pf
Xresetl ql clk vdd vdd pf
Xresetr qr clk vdd vdd pf
Xprel dl clk vdd vdd pf
Xprer dr clk vdd vdd pf
Xbufl ql cmp vdd inv
Xbufr qr cmpb vdd inv
Cl cmp 0 2f
Cr cmpb 0 2f
.tran 4p 136000p 0 4p
.meas tran aperture_work integ p(vdd,Vdd) from=3865p to=134937p
.end
