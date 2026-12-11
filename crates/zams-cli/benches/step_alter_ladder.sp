256-section RC ladder, 240 deck points, 145 frequencies per point
.step param scale 1 120 1
.subckt section a b
R1 a b {100+scale}
C1 b 0 1n
.ends
.subckt four a b
X1 a n1 section
X2 n1 n2 section
X3 n2 n3 section
X4 n3 b section
.ends
.subckt sixteen a b
X1 a n1 four
X2 n1 n2 four
X3 n2 n3 four
X4 n3 b four
.ends
.subckt sixtyfour a b
X1 a n1 sixteen
X2 n1 n2 sixteen
X3 n2 n3 sixteen
X4 n3 b sixteen
.ends
Vdrive in 0 DC 1 AC 1
X1 in n1 sixtyfour
X2 n1 n2 sixtyfour
X3 n2 n3 sixtyfour
X4 n3 out sixtyfour
Rload out 0 10k
.ac dec 24 1 1meg
.alter second load
Rload out 0 1k
.end
