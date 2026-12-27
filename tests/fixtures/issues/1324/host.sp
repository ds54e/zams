* unstable loop: gain -20 and three equal, buffered RC poles
E1 a 0 0 d 20
R1 a b 1k
C1 b 0 1p
E2 b2 0 b 0 1
R2 b2 c 1k
C2 c 0 1p
E3 c2 0 c 0 1
R3 c2 d 1k
C3 d 0 1p
.ac dec 50 1meg 10g
.end
