Loaded voltage divider
Vin in 0 DC 1 AC 1
Rtop in out 1k
Rbot out 0 1k
.tf V(out) Vin
.xf V(out) lin 1 1k 1k
.sens V(out)
.noise V(out) Vin lin 1 1k 1k
.end
