nested dc
V1 in 0 2
R1 in out 1k
R2 out 0 1k
.control
dc V1 1 2 1 R2 3k 1k -1k
print length(v(out))
print maximum(v(out))
set filetype=ascii
write nested.raw
wrdata nested.dat outer_value v(out)
.endc
.end
