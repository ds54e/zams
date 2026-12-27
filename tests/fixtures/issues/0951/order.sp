divider, last alter must win
V1 a 0 dc 1
R1 a b 1k
R2 b 0 1k
.control
op
print v(b)
alter @v1[dc] = 3
op
print v(b)
alter v1 = 5
op
print v(b)
alter @r2[resistance] = 3k
op
print v(b)
alter r2 = 1k
op
print v(b)
.endc
.end
