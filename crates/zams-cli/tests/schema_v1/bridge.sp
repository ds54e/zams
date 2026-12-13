Matched nominal dividers for common mode rejection
.param r=agauss(1000,10,1)
Vp p 0 DC 0 AC 3
Vn n 0 DC 0 AC 2
Ra p a {r}
Rb a 0 1k
Rc n b 1k
Rd b 0 1k
.ac lin 1 1000 1000
.end
