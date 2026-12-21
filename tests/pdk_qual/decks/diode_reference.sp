Bandgap-style sum of a diode drop and ten times delta Vf
.model junction d(is=1e-16 n=1)
Ibias 0 hi PWL(0 5u 1u 10u 2u 10u)
Icopy 0 lo PWL(0 5u 1u 10u 2u 10u)
Dunit hi 0 junction
Darray lo 0 junction 8
Esum ref hi hi lo 10
Rfilter ref out 10k
Cfilter out 0 20p
.temp 0 27 70
.tran 100n 2u 0 10n
.end
