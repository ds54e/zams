cjo offset
.param dcj=0
.model dm d is=1e-14 cjo={20f+dcj}
V1 in 0 0 ac 1
R5 in c 1k
D1 c 0 dm
.ac lin 1 1g 1g
.end
