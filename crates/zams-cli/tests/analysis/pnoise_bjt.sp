Biased collector with a resistive load and a three-unit emitter area
Vcc supply 0 5
Vb base 0 0.65
Rc supply out 1k
Q1 out base 0 gain 3
.model gain npn(is=1e-15 bf=100)
Cload out 0 1u
.tran 0.001953125 1
.end
