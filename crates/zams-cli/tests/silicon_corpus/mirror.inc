* Swept reference current converted to an output voltage by the load.
.subckt n_sink in out vp
Rref in gate 8k
Xref gate gate 0 0 nf
Xcopy out gate 0 0 nf
Rload vp out 5k
.ends
.subckt p_source in out vp
Rref gate in 8k
Xref gate gate vp vp pf
Xcopy out gate vp vp pf
Rload out 0 5k
.ends
.subckt scaled_sink in out vp
Rref in gate 8k
Xref gate gate 0 0 nf
Xcopy1 out gate 0 0 nf
Xcopy2 out gate 0 0 nf
Rload vp out 5k
.ends
.subckt widlar in out vp
Rref in gate 8k
Xref gate gate 0 0 nf
Xcopy out gate src 0 nf
Rs src 0 1k
Rload vp out 5k
.ends
.subckt cascoded_sink in out vp
Rbias vp upper 15k
Rref in upper 3k
Xref2 upper upper lower 0 nf
Xref1 lower lower 0 0 nf
Xcopy2 out upper mid 0 nf
Xcopy1 mid lower 0 0 nf
Rload vp out 10k
.ends
