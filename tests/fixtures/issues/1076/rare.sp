* headroom bias, undefined when the offset exceeds 0.6 V
.param offset={agauss(0.5,0.031,1)}
V1 a 0 DC {sqrt(0.6-offset)}
R1 a 0 1k
.end
