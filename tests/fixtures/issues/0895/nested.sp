* nested DC sweep, v(x) = (V1+V2)/2
V1 a 0 1
V2 b 0 2
R1 a x 1k
R2 b x 1k
.control
dc V1 0 1 1 V2 0 10 10
meas dc crossing when v(x)=3
meas dc area integ v(x)
.endc
.end
