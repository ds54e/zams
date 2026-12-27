* Conducting MOS channel
.model nm sqmos
VDD vdd 0 1.2
VG g 0 1.2
N1 vdd g 0 0 nm
.tran 0.1n 10n
.end
