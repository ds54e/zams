narrow pulse, coarse print step
V1 in 0 PULSE(0 1 2.5u 1n 1n 100n 100u)
R1 in 0 1k
V2 ref 0 PULSE(0 1 2.53u 1n 1n 100n 100u)
R2 ref 0 1k
.control
tran 1u 10u
let t1=2u
meas tran peak_lit max v(in) from=2u to=4u
meas tran peak_let max v(in) from=t1 to=4u
meas tran area_lit integ v(in) from=2u to=4u
meas tran area_let integ v(in) from=t1 to=4u
let h=0.5
meas tran tr when v(in)=h rise=1
meas tran diff when v(in)=v(ref)+h rise=1
meas tran delay trig v(in) val=h rise=1 targ v(ref) val=h rise=1
meas tran low min i(v1) from=t1 to=4u
let a=tr-0.1u
let b=tr+0.2u
meas tran pk max v(in) from=a to=b
foreach x 2u 3u
meas tran loop{$x} max v(in) from=$x to=4u
end
print length(v(in))
.endc
.end
