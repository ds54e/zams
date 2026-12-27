save everything with a let vector
V1 a 0 PWL(0 0 1u 1)
R1 a 0 1k
.control
set filetype=ascii
tran 0.5u 1u
let p=v(a)*2
let gone=p
unlet gone
write o1.raw
write o2.raw all
write o3.raw v(a) p
write o5.raw all p
set wr_singlescale wr_vecnames
wrdata o4.txt all
print all
.endc
.end
