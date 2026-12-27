* Three high-pass sections, four low-pass
E1 x 0 0 fb 1000
R1 x a 1k
C1 a 0 159.155n
E2 y 0 a 0 1
R2 y b 1k
C2 b 0 159.155n
E3 z 0 b 0 1
R3 z c 1k
C3 c 0 159.155n
E4 x4 0 c 0 1
R4 x4 d 1k
C4 d 0 159.155n
E5 x5 0 d 0 1
C5 x5 e 159.155n
R5 e 0 1k
E6 x6 0 e 0 1
C6 x6 f 159.155n
R6 f 0 1k
E7 x7 0 f 0 1
C7 x7 fb 159.155n
R7 fb 0 1k
.ac dec 100 1 10meg
.end
