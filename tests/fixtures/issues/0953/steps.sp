divider sweep
.param rv=1k
V1 a 0 1
R1 a b 1k
R2 b 0 {rv}
.step param rv list 1k 2k 3k
.control
op
let p=v(b)*2
print p
echo p is $&p
wrdata o.txt p
.endc
.end
