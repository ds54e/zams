One volt driving a nested load
Vsrc in 0 1
Xbank in cell
.subckt cell entry
Xlane entry load
.ends
.subckt load din
Rterm din 0 1k
.ends
.op
.end
