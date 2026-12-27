One nonfinite dB diagnostic
.param amp=agauss(1,0.1,1)
V1 a 0 DC 0 AC {amp}
R1 a b 1k
R2 b 0 1k
R3 c 0 1k
.ac lin 2 1k 2k
.meas ac pk FIND vm(b) AT=1k
.meas ac null_db FIND vdb(c) AT=1k
.end
