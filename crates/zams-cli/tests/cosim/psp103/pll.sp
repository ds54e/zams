Charge-pump PLL with a supply-tuned three-stage CMOS ring VCO
.include "@MODELS@"
.include "@DEVICES@"
.option temp=27 tnom=27 reltol=1e-5 vntol=1e-8 abstol=1e-14 method=trap
Idd 0 vdd 12
Rdd vdd 0 0.1
* Resistor-limited PMOS source and NMOS sink, PFD outputs idle low.
Xinv up up_b vdd inv
Xpump src up_b vdd vdd pf
Xdrain sink down 0 0 nf
Rup src ctrl 4k
Rdown sink ctrl 4k
Rbias vdd ctrl 2k
Rleak ctrl 0 20k
Rzero ctrl filt 800
Cfilt filt 0 150f
Chf ctrl 0 10f
* Unity-gain tuning buffer isolates the pump/filter from the ring supply.
Gtune 0 rail ctrl 0 1
Rrail rail 0 1
* A NAND enable starts the ring from a defined DC logic state.
Xpa x z rail rail pf
Xpb x en rail rail pf
Xna x z mid 0 nf
Xnb mid en 0 0 nf
Xy x y rail inv
Xz y z rail inv
Cx x 0 4f
Cy y 0 4f
Cz z 0 4f
Ven en 0 PWL(0 0 15p 0 20p 1.2)
.tran 1p 7000p
.end
