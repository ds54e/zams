* X5 load-step experiment on the KT-5 61-MOS PSP103 SAR front end
.include @OSDI_DIR@/oracle/kt5/kt5_psp103_afe_lib.sp
.option temp=27 tnom=27 reltol=1e-4 abstol=1e-12 vntol=1e-6 method=trap

* LDO output impedance and decoupling (KT-2 small-signal model).
Vref ref 0 PWL(0 0.5 1n 1.2)
Rldo ref rail 10
Cldo rail 0 100p
* The separately powered SAR monitors the divided LDO output.
Vdda vdda 0 1.2
Rtop rail vin 88
Rbot vin 0 112
Vsamp sample 0 PWL(0 1.2 11.5n 1.2 11.55n 0)
Vmsb msb 0 PWL(0 0 12n 0 12.05n 1.2)
Vclk clk 0 PWL(0 0 14n 0 14.05n 1.2)
* Apply the midscale trial code (bit 9 high, bits 0..8 grounded).
Xafe vin sample clk 0 0 0 0 0 0 0 0 0 msb cmp_out cmp_outn v_sh vdac vdda 0 ihp_sar10_afe
.control
pre_osdi @OSDI_DIR@/osdi/psp103.osdi
tran 10p 17n
.endc
.end
