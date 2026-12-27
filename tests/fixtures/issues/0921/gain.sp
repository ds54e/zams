AC gain to RAW
V1 in 0 AC 1
R1 in out 1k
C1 out 0 1n
.control
ac dec 2 100k 1meg
wrdata gain.txt vdb(out)
write gain.raw vdb(out) vp(out)
.endc
.end
