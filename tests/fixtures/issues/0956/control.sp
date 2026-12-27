alter keeps the model
V1 a 0 dc 2 ac 1
R1 a b 1k
R2 b 0 rm
.model rm r r=1k tc1=0.01
R3 a c 1k
C3 c 0 cm
.model cm c cap=1n tc1=0.01
.options temp=127
.control
op
print v(b)
alter r2 = 3k
op
print v(b)
alter c3 = 2n
ac lin 1 100k 100k
print mag(v(c))
.endc
.end
