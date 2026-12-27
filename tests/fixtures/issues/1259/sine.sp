Verilog-A sine source into a matched load
N1 a 0 mm
R1 a 0 50
.model mm sinsrc
.save all @n1[vs] @n1[pw]
.tran 50n 250n 0 2n
.end
