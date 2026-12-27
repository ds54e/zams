reset
V1 in 0 2
R1 in out 1k
R2 out 0 1k tc1=0.01
.control
op
print v(out)
set temp=127
op
print v(out)
reset
op
print v(out)
.endc
.end
