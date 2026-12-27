complex hyperbolic functions
V1 in 0 DC 0 AC 1
R1 in o 1k
C1 o 0 1n
.control
ac lin 1 159154.943091895 159154.943091895
let z=v(o)
let s1=sinh(z)
let s2=(exp(z)-exp(-z))/2
let c1=cosh(z)
let c2=(exp(z)+exp(-z))/2
let t1=tanh(z)
let t2=s2/c2
print z
print s1 s2
print c1 c2
print t1 t2
print tanh(1000+j)
.endc
.end
