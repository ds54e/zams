report an operating point
V1 in 0 5
R1 in out 1k
R2 out 0 1k
.control
op
echo "vout = $&v(out) V"
.endc
.end
